#include "testkit.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace {

// A straight, dispersion-free reach.  Water first runs from the left inlet to
// the right outlet, then a stage of clean supply at the right end carries the
// remaining tracer back toward the left.  Positions are anchored to the
// physical grid, so a short pulse has an independent analytic return point.
drain::Scenario straight(drain::Index cells, double first, double second,
                         double supply, double start, double stop) {
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text << std::setprecision(17);
    text << "drainage 1\nrun 0.5 0.4 1000000\n"
         << "node left inlet\nnode right outlet\n"
         << "reach lane left right " << cells << " 10 1 0\n"
         << "site near lane 2 0.0001\nsite far lane 8 0.0001\n"
         << "initial lane patch 1 " << start << ' ' << stop << "\n"
         << "phase " << first << "\nflow lane 1\nsupply left 0\nend\n"
         << "phase " << first + second << "\nflow lane -1\nsupply right " << supply << "\nend\n";
    std::istringstream stream(text.str());
    return drain::read_scenario(stream);
}

double inventory(const drain::Result& result) {
    double total = 0;
    for (const double reach : result.inventory) {
        total += reach;
    }
    return total;
}

// Advective centre of mass on the fixed physical grid.
double centroid(const drain::Field& state, double length) {
    const double dx = length / static_cast<double>(state.size());
    double mass = 0;
    double moment = 0;
    for (drain::Index i = 0; i < state.size(); ++i) {
        mass += state[i] * dx;
        moment += state[i] * dx * (static_cast<double>(i) + 0.5) * dx;
    }
    return mass > 0 ? moment / mass : 0;
}

void return_pulse() {
    // The pulse is laid from 4 m to 5 m.  After 4.5 m forward and 4.5 m back
    // its centroid is exactly at 4.5 m again; 0.5 m more of return puts it at
    // 4.0 m.
    for (const auto cells : {100u, 200u}) {
        auto s = straight(cells, 4.5, 4.5, 0, 4, 5);
        const auto result = drain::rehearse(s);
        const double length = s.reaches[0].length;
        const double back = centroid(result.final_state, length);
        std::cout << "reversal n=" << cells << " return centroid=" << back
                  << " abs error=" << std::abs(back - 4.5) << '\n';
        check::truth(std::abs(back - 4.5) < 0.005 * length,
                     "returned pulse centre tracks the known characteristic");
        check::truth(result.bidirectional, "reversing stage is flagged in the result");
        check::close(result.balance.received, 0, 1e-18, "no mass leaves during the return");
        check::close(result.balance.stored, 1, 1e-12, "the pulse stays inside the reach");
        check::close(result.balance.error, 0, 1e-15, "reversal closes mass");

        // A short clean push after the exact return leaves the centroid at
        // 4.0 m; the analytic reference is independent of the grid.
        auto t = straight(cells, 4.5, 5.0, 0, 4, 5);
        const auto shifted = drain::rehearse(t);
        const double expect = 4.5 - (5.0 - 4.5);
        const double moved = centroid(shifted.final_state, length);
        std::cout << "reversal n=" << cells << " short-return centroid=" << moved
                  << " abs error=" << std::abs(moved - expect) << '\n';
        check::truth(std::abs(moved - expect) < 0.005 * length,
                     "short return matches the known retreat distance");
    }
}

void grid_refinement() {
    // Absolute centroid error must shrink when the grid is refined from 100 to
    // 200 cells, and the refined grid must stay below half a percent of the
    // reach length.
    double coarse_error = 0;
    double fine_error = 0;
    for (int pass = 0; pass < 2; ++pass) {
        const auto cells = pass == 0 ? 100u : 200u;
        auto s = straight(cells, 4.37, 4.61, 0, 4, 5);
        const auto result = drain::rehearse(s);
        // Recover the exact return point from the initial pulse and the two
        // advective distances: start at 4.5 m, advance 4.37 m, retreat 4.61 m
        // (second = 4.61 - 4.37).
        const double expect = 4.5 + s.phases[0].end - (s.phases[1].end - s.phases[0].end);
        const double error = std::abs(centroid(result.final_state, 10) - expect);
        (pass == 0 ? coarse_error : fine_error) = error;
        check::truth(error < 0.005 * 10, "refined return centre within half a percent");
        // Both ends' stage ledgers plus the stored tracer must close the
        // injected mass to better than one part per billion.
        const double injected = result.balance.initial + result.balance.supplied;
        const double residual = injected - result.totals[0].received
            - result.totals[1].received - inventory(result);
        std::cout << "ledger residual n=" << cells << " " << residual << '\n';
        check::truth(std::abs(residual) < 1e-9 * injected,
                     "segment ledgers and inventory close to a part per billion");
    }
    std::cout << "refinement errors n=100 " << coarse_error << " n=200 " << fine_error << '\n';
    check::truth(fine_error <= coarse_error + 1e-12, "refining the grid does not worsen the return");
}

void boundary_ledger() {
    // Both ends see mass in both directions.  The receiving end later feeds
    // clean water, so its earlier receipt stays, and the original inlet gains
    // a receipt of its own when the tracer comes back.
    auto s = straight(50, 8.0, 17.0, 1.5, 8, 9);
    const auto result = drain::rehearse(s);
    check::truth(result.totals[0].supplied == 0,
                 "left end supplies nothing while it is only an inlet");
    check::close(result.totals[1].supplied, 1.5 * (s.phases[1].end - s.phases[0].end), 1e-12,
                 "right end feeds the declared clean water");
    check::truth(result.totals[1].received > 0.4, "right end keeps its earlier receipt");
    check::truth(result.totals[0].received > 0, "left end registers the returning tracer");
    check::truth(result.totals[0].received < result.totals[1].supplied,
                 "the receipt at the original inlet cannot exceed the clean supply");
    const double injected = result.balance.initial + result.balance.supplied;
    const double residual = injected - result.totals[0].received
        - result.totals[1].received - inventory(result);
    check::truth(std::abs(residual) < 1e-9 * injected,
                 "the two segment ledgers plus inventory close the injection");
    const auto report = check::report(s, result);
    check::truth(report.find("reversal,lane,0,8,1,forward,inlet,outlet") != std::string::npos,
                 "report records the forward stage");
    check::truth(report.find("reversal,lane,8,25,-1,reverse,outlet,inlet") != std::string::npos,
                 "report records the returning stage");
    check::truth(report.find("receipt,right,0,8,0,") != std::string::npos,
                 "former outlet receipt is printed for the first stage");
    check::truth(report.find("receipt,left,8,25,0,") != std::string::npos,
                 "original inlet receipt is printed for the returning stage");
    check::truth(report.find("RUN,end,steps,cells") != std::string::npos,
                 "the standard header is still present");
}

void staged_stop_keeps_profile() {
    // A zero-flow gap between the two directions must neither translate nor
    // reset the concentration field, and the plan must show the idle stage
    // without pretending the reach reversed.
    auto with_gap = [](bool gap) -> drain::Scenario {
        std::ostringstream text;
        text.imbue(std::locale::classic());
        text << std::setprecision(17);
        text << "drainage 1\nrun 0.25 0.4 200000\n"
             << "node left inlet\nnode right outlet\n"
             << "reach lane left right 120 10 1 0\n"
             << "site mid lane 5 0.01\n"
             << "initial lane patch 1 3 4\n"
             << "phase 1\nflow lane 1\nsupply left 0\nend\n";
        if (gap) {
            text << "phase 1.5\nflow lane 0\nsupply left 0\nsupply right 0\nend\n";
        }
        text << "phase 3\nflow lane -1\nsupply right 0\nsupply left 0\nend\n";
        if (gap) {
            text << "phase 3.5\nflow lane 0\nsupply left 0\nsupply right 0\nend\n";
        }
        std::istringstream stream(text.str());
        return drain::read_scenario(stream);
    };
    const auto s = with_gap(true);
    const auto result = drain::rehearse(s);
    // Orientation is per stage: stopping the pump must not rotate the reach.
    const auto plan = drain::forecast(s);
    check::truth(plan.size() == 4, "idle stages appear in the plan");
    check::close(plan[3].water_in, 0, 0, "an idle stage moves no water");
    check::close(result.phases[3].balance.supplied, result.phases[2].balance.supplied, 1e-15,
                 "the trailing idle stage adds no supply");
    check::close(result.phases[3].balance.stored, result.phases[2].balance.stored, 1e-15,
                 "the trailing idle stage leaves the store untouched");
    check::truth(result.bidirectional, "stops around a reversal stay reversible");
    check::close(result.balance.error, 0, 1e-14, "stop stages conserve mass");
    check::close(inventory(result), result.balance.stored, 1e-13, "inventory survives the stops");
    check::close(result.balance.received, 0, 1e-18, "no clean water leaves the reach");
    check::truth(result.phases[1].steps > 0, "idle stages still advance the clock");
    // Held constant at zero discharge, the field cannot move between the two
    // observations that bracket an idle stage.
    const auto& before_gap = result.series[0].readings;
    double same = 0;
    for (drain::Index i = 1; i < before_gap.size(); ++i) {
        if (before_gap[i].time <= 1.0 || before_gap[i - 1].time >= 1.5) {
            continue;
        }
        same = std::max(same, std::abs(before_gap[i].value - before_gap[i - 1].value));
    }
    check::truth(same < 1e-13, "the idle stage does not move the observed profile");
    const auto report = check::report(s, result);
    check::truth(report.find("reversal,lane,1,1.5,0,forward,inlet,outlet") != std::string::npos,
                 "a stop stage is reported without inventing a direction");
}

void bifurcation() {
    // The T junction reverses: the trunk first feeds the fork, then the fork
    // runs water back into the trunk while the former outlets supply it.
    const auto s = check::parse(R"(drainage 1
run 0.25 0.4 400000
node tank inlet
node fork junction
node north outlet
node west outlet
reach trunk tank fork 40 1 1 0
reach high fork north 60 1 0.7 0
reach low fork west 60 1 0.9 0
site meet trunk 0.5 0.05
initial high patch 2 0.2 0.4
initial low patch 3 0.6 0.8
phase 1
flow trunk 1
flow high 0.5
flow low 0.5
supply tank 0.75
supply north 0
supply west 0
end
phase 4
flow trunk -1
flow high -0.5
flow low -0.5
supply north 1
supply west 1
supply tank 0
end
)");
    const auto result = drain::rehearse(s);
    check::truth(result.bidirectional, "T-junction reversal is recognised");
    check::close(result.balance.error, 0, 1e-12, "mass closes across the reversing fork");
    check::close(inventory(result), result.balance.stored, 1e-12, "per-reach stores reconcile");
    check::truth(result.totals[0].received > 0.2, "trunk receives the returning cloud");
    check::close(result.totals[2].supplied, 0.5 * 3, 1e-12, "north end supplies its share");
    check::close(result.totals[3].supplied, 0.5 * 3, 1e-12, "west end supplies its share");
    check::close(result.totals[0].supplied, 0.75, 1e-12, "trunk supply stays on the trunk end");
    check::truth(result.totals[2].received > 0.1 && result.totals[3].received > 0.1,
                 "both former outlets keep their first-stage receipt");
    const auto report = check::report(s, result);
    check::truth(report.find("reversal,trunk,1,4,-1,reverse,outlet,junction") != std::string::npos,
                 "trunk orientation is exposed");
    check::truth(report.find("reversal,high,1,4,-0.5,reverse,junction,inlet") != std::string::npos,
                 "north reach reverses into the fork");
    check::truth(report.find("reversal,low,1,4,-0.5,reverse,junction,inlet") != std::string::npos,
                 "west reach reverses into the fork");
}

} // namespace

int main() {
    return check::main_of([] {
        return_pulse();
        grid_refinement();
        boundary_ledger();
        staged_stop_keeps_profile();
        bifurcation();
        std::cout << "PASS staged reversal, return centroid, boundary ledger and fork\n";
    });
}
