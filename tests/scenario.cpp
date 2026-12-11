#include "testkit.hpp"

#include <algorithm>
#include <string>

namespace {

const char* branch = R"( # additional whitespace is allowed
drainage 1
run 0.5 0.35 300000
node entry inlet
node split junction
node left outlet
node right outlet
reach feed entry split 20 2 1.2 0.02
reach a split left 24 3 1 0
reach b split right 32 4 1 0
site bottom b 4 0.4
initial a patch 2 0.1 0.33
phase 2
flow feed 5
flow a 2
flow b 3
supply entry 1.5
end
phase 6
flow feed 4
flow a 0
flow b 4
supply entry 0
end
)";

std::string replacing(std::string input, const std::string& from, const std::string& to) {
    const auto index = input.find(from);
    check::truth(index != std::string::npos, "test fixture must contain " + from);
    return input.replace(index, from.size(), to);
}

void parsed() {
    const auto s = check::parse(branch);
    check::truth(s.reaches.size() == 3 && s.nodes.size() == 4, "network topology parsed");
    check::truth(s.cells == 76, "grid cells counted");
    check::truth(s.reaches[0].offset == 0 && s.reaches[1].offset == 20 &&
        s.reaches[2].offset == 44, "offsets assign disjoint field slices");
    check::truth(s.nodes[1].incoming == std::vector<drain::Index>{0}, "incoming location");
    check::truth(s.nodes[1].outgoing == std::vector<drain::Index>({1, 2}), "fanout order");
    check::close(s.sites[0].position, 4, 0, "endpoint site preserved");
    check::truth(s.initial.front().shape == drain::Shape::patch, "patch shape");
    check::close(s.phases[1].flow[1], 0, 0, "stationary branch is explicit");
    auto copy = s;
    drain::seal_network(copy);
    check::truth(copy.nodes[1].outgoing == s.nodes[1].outgoing, "regenerating indexes is idempotent");
    const auto field = drain::initial_field(s);
    const auto inventory = drain::Account(s, field).reach_inventory(field);
    check::close(inventory[0], 0, 0, "unseeded reach initialized to zero");
    check::close(inventory[1], 0.46, 2e-15, "overlap integrates fractional cell boundaries");
    check::close(inventory[2], 0, 0, "different branch has no seed");
    check::close(field[s.reaches[1].offset], 0.4, 1e-14, "partial first cell weighted");
}

void invalid_text() {
    const std::vector<std::pair<std::string, std::string>> edits{
        {"drainage 1", "drainage 2"},
        {"run 0.5", "run nan"},
        {"300000", "-300000"},
        {"node left", "node 1/2"},
        {"node left", "node split"},
        {"3 1 0\nreach", "3 1 0junk\nreach"},
        {"20 2 1.2", "3 2 1.2"},
        {"feed entry split", "feed unknown split"},
        {"site bottom b 4", "site bottom b 4.01"},
        {"initial a patch", "initial a triangle"},
        {"initial a patch 2 0.1 0.33", "initial a patch 2 0.6 0.2"},
        {"phase 6", "phase 1"},
        {"flow a 2", "flow a 2\nflow a 2"},
        {"flow a 2", "flow a 1"},
        {"flow a 2", ""},
        {"supply entry 1.5", ""},
        {"supply entry 1.5", "supply split 1.5"},
        {"supply entry 1.5", "supply entry -1.5"},
        {"supply entry 1.5", "supply entry 1.5\nsupply entry 1"},
        {"flow b 4", "flow b 4\nsite during a 1 1"},
    };
    for (const auto& edit : edits) {
        const auto bad = replacing(branch, edit.first, edit.second);
        check::raises<drain::ConfigError>([&] { check::parse(bad); }, "");
    }
    const auto unclosed = std::string(branch).substr(0, std::string(branch).rfind("end"));
    check::raises<drain::ConfigError>([&] { check::parse(unclosed); }, "closed phase");
    check::raises<drain::ConfigError>([] { check::parse(""); }, "header");
    const auto oversized = std::string(branch) + "# " + std::string(4097, 'x');
    check::raises<drain::ConfigError>([&] { check::parse(oversized); }, "bounds");
}

const char* reversing = R"(drainage 1
run 0.5 0.35 300000
node entry inlet
node far outlet
reach lane entry far 40 4 1 0
initial lane patch 1 1 2
phase 1
flow lane 1
supply entry 0
end
phase 2
flow lane -1
supply far 0.5
end
)";

void reversing_grammar() {
    // Signed flows select the physical direction per stage; a former outlet
    // may feed clean water back and keeps its earlier receipts.
    auto s = check::parse(reversing);
    check::truth(s.bidirectional, "a negative stage marks the scenario as reversing");
    check::close(s.phases[1].flow[0], -1, 0, "signed flow is preserved");
    check::truth(s.phases[1].stated[1] == 1, "the former outlet declares its supply");
    const auto phases = drain::forecast(s);
    check::close(phases[0].outlet_times[0].outlet, 1, 0, "first stage reaches the far outlet");
    check::close(phases[1].outlet_times[0].outlet, 0, 0, "second stage reaches the original inlet");
    check::close(phases[1].outlet_times[0].seconds, 4.0 / 1.0, 1e-15,
                 "return transit time follows the reversed discharge");
    check::close(phases[1].water_in, 1, 1e-15, "returned clean water enters at the far end");
    std::ostringstream plan;
    drain::write_forecast(plan, s, phases);
    check::truth(plan.str().find("path,entry,1,2,4,1") != std::string::npos,
                 "the plan exposes the reversed path");

    // A one-way stage may not declare a concentration at its receiving end.
    auto one_way = std::string(reversing);
    const auto reversed_stage = one_way.find("flow lane -1");
    check::truth(reversed_stage != std::string::npos, "fixture contains the reversed stage");
    one_way.replace(reversed_stage, std::string("flow lane -1").size(), "flow lane 1");
    one_way.replace(one_way.find("supply far 0.5"), std::string("supply far 0.5").size(), "supply entry 0");
    one_way.replace(one_way.find("flow lane 1\nsupply entry 0\nend\nphase 2"),
                    std::string("flow lane 1\nsupply entry 0\nend\nphase 2").size(),
                    "flow lane 1\nsupply entry 0\nsupply far 1\nend\nphase 2");
    check::raises<drain::ConfigError>([&] { check::parse(one_way); }, "supplying end");

    // A reversing stage still needs its water balance at every junction.
    check::raises<drain::ConfigError>([] {
        check::parse(R"(drainage 1
run 0.5 0.35 300000
node tank inlet
node fork junction
node north outlet
node west outlet
reach trunk tank fork 20 1 1 0
reach high fork north 20 1 0.7 0
reach low fork west 20 1 0.9 0
phase 1
flow trunk 1
flow high -1
flow low 1
supply tank 1
supply north 0
end
)");
    }, "unbalanced water");

    // Two supplies at one end in the same stage are ambiguous.
    auto twice = std::string(reversing);
    twice.insert(twice.rfind("end"), "supply far 0.25\n");
    check::raises<drain::ConfigError>([&] { check::parse(twice); }, "duplicate supply");
}

void invalid_limits() {
    auto config = check::parse(branch);
    config.reaches[0].cells = drain::cell_limit;
    check::raises<drain::ConfigError>([&] { drain::seal_network(config); }, "cell budget");
    config = check::parse(branch);
    config.sample_period = 0.000005;
    check::raises<drain::ConfigError>([&] { drain::seal_network(config); }, "row budget");
    config = check::parse(branch);
    config.phases[0].source[1] = 1;
    check::raises<drain::ConfigError>([&] { drain::seal_network(config); }, "source concentration");
    config = check::parse(branch);
    config.phases[0].flow.pop_back();
    check::raises<drain::ConfigError>([&] { drain::seal_network(config); }, "vectors");
    config = check::parse(branch);
    config.max_steps = 1;
    check::raises<std::runtime_error>([&] { drain::rehearse(config); }, "step budget");
}

void hydraulics() {
    const auto s = check::parse(branch);
    const auto phases = drain::forecast(s);
    check::truth(phases.size() == 2, "both plans recorded");
    check::close(phases[0].water_in, 10, 1e-15, "before diversion total volume");
    check::close(phases[0].water_out, 10, 1e-15, "before diversion outward volume");
    check::close(phases[1].water_in, 16, 1e-15, "new phase duration times discharge");
    check::close(phases[1].water_out, 16, 1e-15, "branch closure redistributes water");
    check::close(phases[0].outlet_times[0].seconds, 0.48 + 1.5, 2e-15, "first path transit");
    check::close(phases[0].outlet_times[1].seconds, 0.48 + 4.0 / 3.0, 2e-15,
                 "second path transit");
    check::truth(phases[1].stagnant == std::vector<drain::Index>{1}, "left branch stagnant");
    check::truth(std::isinf(phases[1].outlet_times[0].seconds) &&
        phases[1].outlet_times[0].sources == 0, "closed branch has no advective route");
    check::close(phases[1].outlet_times[1].seconds, 0.6 + 1, 1e-15, "remaining route transit");
    check::truth(phases[1].minimum_steps > 1, "plan accounts for the grid");
    std::ostringstream output;
    drain::write_forecast(output, s, phases);
    check::truth(output.str().find("path,left,2,6,unreachable,0") != std::string::npos,
                 "plan exposes cutoff by phase");
}

} // namespace

int main() {
    return check::main_of([] {
        parsed();
        invalid_text();
        reversing_grammar();
        invalid_limits();
        hydraulics();
        std::cout << "PASS scenario grammar, geometry, route handover, reversal and limits\n";
    });
}
