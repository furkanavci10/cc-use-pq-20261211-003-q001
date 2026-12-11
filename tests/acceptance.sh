#!/bin/sh
set -eu
build=$1
secret_free_dir=$(mktemp -d /tmp/drainage-check.XXXXXX)
trap 'rm -f "$secret_free_dir/one" "$secret_free_dir/two" "$secret_free_dir/plan" "$secret_free_dir/compare" "$secret_free_dir/reverse" "$secret_free_dir/rplan" "$secret_free_dir/back"; rmdir "$secret_free_dir"' EXIT HUP INT TERM
"$build/drainage" --check examples/commission.drain
"$build/drainage" --plan examples/commission.drain > "$secret_free_dir/plan"
"$build/drainage" examples/commission.drain > "$secret_free_dir/one"
"$build/drainage" examples/commission.drain > "$secret_free_dir/two"
cmp "$secret_free_dir/one" "$secret_free_dir/two"
"$build/drainage" --compare examples/commission.drain examples/commission.drain > "$secret_free_dir/compare"
awk -F, '
$1=="balance" { if ($3 < 12.499999 || $3 > 12.500001 || $6 < -1e-9 || $6 > 1e-9) exit 1; print; b=1 }
$1=="phase" { print; p+=1 }
$1=="site" { if ($8 == "unobserved") exit 1; print; s+=1 }
END { if (!(b && p==3 && s==3)) exit 1 }' "$secret_free_dir/one"
awk -F, '$1=="path" { print; p+=1 } END { if (p!=6) exit 1 }' "$secret_free_dir/plan"
awk -F, '$1=="outlet" { if ($5!=0 || $6!=0) exit 1; print; n+=1 } END { if (n!=2) exit 1 }' "$secret_free_dir/compare"
# Stage reversal keeps one set of physical probes.  The record exposes the
# direction change and both ends keep their own supply and receipt columns.
"$build/drainage" --check examples/reversal.drain
"$build/drainage" --plan examples/reversal.drain > "$secret_free_dir/rplan"
"$build/drainage" examples/reversal.drain > "$secret_free_dir/reverse"
awk -F, '
$1=="reversal" { if ($5==0) { if ($6!="forward" || $7!="inlet" || $8!="outlet") exit 1; r+=1; next }
                 if ($5>0 && $6!="forward") exit 1
                 if ($5<0 && $6!="reverse") exit 1
                 if ($6=="forward") {
                     if ($3!=0 || $4!=3 || $7!="inlet" || $8!="outlet") exit 1;
                     f+=1 }
                 if ($6=="reverse") { if ($5!=-1 || $3!=3 || $4!=6 || $7!="outlet" || $8!="inlet") exit 1;
                                      b+=1 }
                 r+=1 }
$1=="receipt" && $2=="basin" && $3==0 { if ($4!=3 || $5!=0 || $6!=0) exit 1; c1=1 }
$1=="receipt" && $2=="basin" && $3==3 { if ($4!=6 || $5<=0) exit 1; c2=1 }
$1=="receipt" && $2=="intake" && $3==3 { if ($4!=6 || $6<=0) exit 1; c3=1 }
$1=="site" { n+=1 }
$1=="balance" { if ($6 < -1e-9 || $6 > 1e-9) exit 1; z=1 }
END { if (!(z && f==1 && b==1 && c1 && c2 && c3 && r==3 && n==2)) exit 1 }' "$secret_free_dir/reverse"
awk -F, '$1=="path" { print; p+=1 } END { if (p!=3) exit 1 }' "$secret_free_dir/rplan"
# The backward run pushes a known pulse back toward its known return point.
"$build/drainage" examples/reversal.drain > "$secret_free_dir/back"
cmp "$secret_free_dir/reverse" "$secret_free_dir/back"
python3 - "$build/drainage" <<'PY'
import resource
import subprocess
import sys

child = subprocess.run([sys.argv[1], "examples/budget.drain"], check=True, capture_output=True, text=True)
observations = dict((row.split(",", 1)[0], row) for row in child.stdout.splitlines())
assert observations["run"].split(",")[-1] == "160000", observations["run"]
row = observations["balance"].split(",")
assert abs(float(row[2]) - 1.4) < 1e-10 and abs(float(row[5])) < 1e-9, row
memory = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
assert 1 <= memory < 96 * 1024, memory
print(f"Release peak RSS: {memory} KiB / 160000 cells")
PY

