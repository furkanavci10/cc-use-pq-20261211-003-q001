#include "drain/model.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>

namespace drain {
namespace {

bool valid(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

void need(bool condition, const std::string& why) {
    if (!condition) {
        throw ConfigError(why);
    }
}

void validate_controls(const Scenario& s) {
    need(!s.nodes.empty() && s.nodes.size() <= 128, "scenario requires 1 to 128 nodes");
    need(!s.reaches.empty() && s.reaches.size() <= 128, "scenario requires 1 to 128 reaches");
    need(!s.phases.empty() && s.phases.size() <= 128, "scenario requires 1 to 128 phases");
    need(s.sites.size() <= 128, "too many monitoring sites");
    need(valid(s.sample_period, 1e-6, 1e6), "sampling period is out of range");
    need(valid(s.cfl, 0.02, 0.45), "CFL must be between 0.02 and 0.45");
    need(s.max_steps > 0 && s.max_steps <= 2000000, "step limit is out of range");
}

void connect(Scenario& s) {
    std::set<std::string> node_names;
    for (auto& node : s.nodes) {
        need(!node.id.empty() && node_names.insert(node.id).second, "duplicate node id");
        node.incoming.clear();
        node.outgoing.clear();
    }
    s.cells = 0;
    std::set<std::string> reach_names;
    for (Index index = 0; index < s.reaches.size(); ++index) {
        auto& edge = s.reaches[index];
        need(!edge.id.empty() && reach_names.insert(edge.id).second, "duplicate reach id");
        need(edge.from < s.nodes.size() && edge.to < s.nodes.size(), "invalid reach endpoint");
        need(edge.cells >= 4 && edge.cells <= cell_limit - s.cells, "invalid reach cell budget");
        need(valid(edge.length, 0.01, 100000) && valid(edge.area, 0.001, 10000)
             && valid(edge.dispersion, 0, 1000), "invalid geometry for reach " + edge.id);
        if (edge.from == edge.to) {
            need(s.nodes[edge.from].role == Role::junction &&
                 s.reaches.size() == 1 && s.nodes.size() == 1,
                 "closed-loop fixture must be an isolated single-reach junction");
        }
        edge.offset = s.cells;
        s.cells += edge.cells;
        s.nodes[edge.from].outgoing.push_back(index);
        s.nodes[edge.to].incoming.push_back(index);
    }
    for (const auto& node : s.nodes) {
        need(!node.incoming.empty() || !node.outgoing.empty(), "disconnected node " + node.id);
        if (node.role == Role::inlet) {
            need(node.incoming.empty() && !node.outgoing.empty(), "invalid inlet topology " + node.id);
        } else if (node.role == Role::outlet) {
            need(!node.incoming.empty() && node.outgoing.empty(), "invalid outlet topology " + node.id);
        } else {
            need(!node.incoming.empty() && !node.outgoing.empty(),
                 "junction needs both directions " + node.id);
        }
    }
}

// Physical upstream and downstream node of a reach in the current stage.
std::pair<Index, Index> ends(const Scenario& s, const Layout& layout, Index r) {
    const auto& reach = s.reaches[r];
    return layout.forward(r) ? std::pair<Index, Index>{reach.from, reach.to}
                             : std::pair<Index, Index>{reach.to, reach.from};
}

bool inlets_flow(const Scenario& s, const Layout& layout, Index node) {
    for (Index r = 0; r < s.reaches.size(); ++r) {
        const double q = layout.reach(r).discharge;
        if (q > 0 && ends(s, layout, r).first == node) {
            return true;
        }
    }
    return false;
}

void validate_phases(Scenario& s) {
    double previous = 0;
    bool reversed = false;
    // Orientation is a property of the whole scenario, so a stage is read
    // under the same rules even when the reversal happens later.
    for (const auto& phase : s.phases) {
        for (const double q : phase.flow) {
            reversed = reversed || q < 0;
        }
    }
    for (auto& phase : s.phases) {
        need(valid(phase.end, previous + 1e-7, 1e6), "phase end must strictly increase");
        need(phase.flow.size() == s.reaches.size() && phase.source.size() == s.nodes.size()
             && phase.stated.size() == s.nodes.size(), "phase vectors do not match topology");
        for (double q : phase.flow) {
            need(valid(q, -1e5, 1e5), "phase flow must be finite");
        }
        const Layout layout(s, phase);
        const bool two_way = reversed;
        for (Index i = 0; i < s.nodes.size(); ++i) {
            const auto& node = s.nodes[i];
            const auto boundary = layout.boundary(i);
            const auto c = phase.source[i];
            need(valid(c, 0, 1e5), "invalid source concentration at " + node.id);
            if (!two_way) {
                // One-way networks keep the original contract: only a declared
                // inlet may supply.  The text reader additionally requires an
                // explicit record for every inlet of a one-way scenario.
                need(node.role == Role::inlet || (phase.stated[i] == 0 && c == 0),
                     "source concentration is only allowed at a supplying end: " + node.id);
            } else if (boundary == Boundary::inlet) {
                // A zero-flow end creates no mass and may omit its supply;
                // every flowing feeding end names its concentration, including
                // a former outlet that now runs clean water back.
                need(phase.stated[i] == 1 || !inlets_flow(s, layout, i),
                     "inlet " + node.id + " requires an explicit supply concentration");
            } else {
                need(phase.stated[i] == 0 || c == 0,
                     "only a supplying end may declare a concentration at " + node.id);
            }
            if (node.role == Role::junction) {
                // Junction totals split by the stage direction, so a
                // reversed branch is accounted on the side it physically uses.
                double in = 0;
                double out = 0;
                for (Index r = 0; r < s.reaches.size(); ++r) {
                    const double q = layout.reach(r).discharge;
                    const auto [upstream, downstream] = ends(s, layout, r);
                    if (downstream == i) {
                        in += q;
                    }
                    if (upstream == i) {
                        out += q;
                    }
                }
                need(std::abs(in - out) <= 5e-13 * std::max(in, out),
                     "unbalanced water at junction " + node.id);
            }
        }
        previous = phase.end;
    }
    s.bidirectional = reversed;
    const double observation_points = std::ceil(previous / s.sample_period)
        + static_cast<double>(s.phases.size()) + 1;
    need(observation_points <= 2000000, "too many observation times");
    if (!s.sites.empty()) {
        need(observation_points * static_cast<double>(s.sites.size()) <= sample_row_limit,
             "sample schedule exceeds row budget");
    }
}

void validate_series(const Scenario& s) {
    std::set<std::string> site_names;
    for (const auto& site : s.sites) {
        need(!site.id.empty() && site_names.insert(site.id).second,
             "duplicate monitoring site id");
        need(site.reach < s.reaches.size(), "invalid site reach");
        need(valid(site.position, 0, s.reaches[site.reach].length)
            && valid(site.threshold, 0, 1e5), "invalid location or threshold for site " + site.id);
    }
    std::set<Index> seeded;
    for (const auto& init : s.initial) {
        need(init.reach < s.reaches.size() && seeded.insert(init.reach).second,
             "invalid or duplicate initial reach");
        const auto& reach = s.reaches[init.reach];
        if (init.shape == Shape::uniform) {
            need(valid(init.first, 0, 1e5), "invalid uniform concentration");
        } else if (init.shape == Shape::patch) {
            need(valid(init.first, 0, 1e5) && valid(init.second, 0, reach.length)
                && valid(init.third, init.second, reach.length) && init.second < init.third,
                 "invalid initial patch boundaries");
        } else if (init.shape == Shape::cosine) {
            need(valid(init.first, 0, 1e5) && valid(init.second, -init.first, init.first)
                && valid(init.third, 1, 32) && std::floor(init.third) == init.third,
                 "invalid initial cosine profile");
        } else {
            throw ConfigError("invalid initial profile");
        }
    }
}

double local_value(const Reach& e, const Initial& entry, Index i, bool periodic) {
    if (entry.shape == Shape::uniform) {
        return entry.first;
    }
    const double dx = e.width();
    const double left = static_cast<double>(i) * dx;
    const double right = left + dx;
    if (entry.shape == Shape::patch) {
        const double overlap = std::max(0.0, std::min(right, entry.third) - std::max(left, entry.second));
        return entry.first * std::min(1.0, overlap / dx);
    }
    const double pi = std::acos(-1.0);
    const double k = (periodic ? 2 : 1) * pi * entry.third / e.length;
    return entry.first + entry.second * (std::sin(k * right) - std::sin(k * left)) / (k * dx);
}

} // namespace

Layout::Layout(const Scenario& scenario, const Phase& phase)
    : reaches_(scenario.reaches.size()), nodes_(scenario.nodes.size()),
      source_(scenario.nodes.size()) {
    if (phase.flow.size() != scenario.reaches.size() || phase.source.size() != scenario.nodes.size()) {
        throw ConfigError("phase does not describe this hydraulic network");
    }
    std::vector<Index> delivered(scenario.nodes.size(), 0);
    std::vector<Index> drawn(scenario.nodes.size(), 0);
    for (Index r = 0; r < scenario.reaches.size(); ++r) {
        const auto& edge = scenario.reaches[r];
        const double q = phase.flow[r];
        if (!std::isfinite(q) || std::abs(q) > 1e5) {
            throw ConfigError("reach flow is outside the supported range");
        }
        // The sign selects the physical direction; the magnitude is the
        // discharge in m3/s.
        const bool forward = q >= 0;
        reaches_[r] = {std::abs(q), forward};
        const Index upstream = forward ? edge.from : edge.to;
        const Index downstream = forward ? edge.to : edge.from;
        if (q != 0) {
            ++delivered[downstream];
            ++drawn[upstream];
        }
    }
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        const auto& node = scenario.nodes[i];
        const bool leaves = delivered[i] == 0 && drawn[i] > 0;
        const bool arrives = drawn[i] == 0 && delivered[i] > 0;
        if (node.role == Role::inlet) {
            if (arrives) {
                // The former supply end now receives the returning water.  Its
                // earlier supply and this receipt stay in separate columns.
                nodes_[i] = Boundary::outlet;
            } else {
                nodes_[i] = Boundary::inlet;
                source_[i] = phase.source[i];
            }
        } else if (node.role == Role::outlet) {
            if (leaves) {
                // The former receiving end is now the inlet that sends clean
                // water back; the earlier received credit is not erased.
                nodes_[i] = Boundary::inlet;
                source_[i] = phase.source[i];
            } else {
                nodes_[i] = Boundary::outlet;
            }
        } else {
            // A junction always mixes; the stage water balance below rejects a
            // junction that would otherwise act as an external end.
            nodes_[i] = Boundary::junction;
        }
    }
}

const char* role_name(Role r) {
    switch (r) {
        case Role::inlet: return "inlet";
        case Role::junction: return "junction";
        case Role::outlet: return "outlet";
    }
    throw ConfigError("unknown node role");
}

void seal_network(Scenario& scenario) {
    validate_controls(scenario);
    connect(scenario);
    validate_phases(scenario);
    validate_series(scenario);
}

std::vector<double> initial_field(const Scenario& scenario) {
    std::vector<double> field(scenario.cells, 0);
    // Positions stay fixed to the physical grid.  A patch and cosine are laid
    // out along the declared from-to axis and never slide when a later stage
    // runs the other way.  A reversing stage simply carries whatever sits in
    // the cells at the moment of the switch.
    for (const auto& init : scenario.initial) {
        const auto& reach = scenario.reaches[init.reach];
        for (Index i = 0; i < reach.cells; ++i) {
            field[reach.offset + i] = local_value(reach, init, i, reach.from == reach.to);
        }
    }
    return field;
}

} // namespace drain
