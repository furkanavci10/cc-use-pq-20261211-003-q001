#include "drain/commission.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <ostream>
#include <queue>
#include <utility>

namespace drain {
namespace {

constexpr double unreachable = std::numeric_limits<double>::infinity();

Field travel_times(const Scenario& scenario, const Layout& layout, Index source) {
    using Choice = std::pair<double, Index>;
    std::priority_queue<Choice, std::vector<Choice>, std::greater<Choice>> pending;
    Field times(scenario.nodes.size(), unreachable);
    times[source] = 0;
    pending.emplace(0, source);
    while (!pending.empty()) {
        const auto item = pending.top();
        pending.pop();
        const Index node = item.second;
        if (item.first != times[node]) {
            continue;
        }
        // Only reaches whose current direction leaves this node carry a route.
        for (Index r = 0; r < scenario.reaches.size(); ++r) {
            const auto& reach = scenario.reaches[r];
            const bool forward = layout.forward(r);
            const Index head = forward ? reach.from : reach.to;
            const Index tail = forward ? reach.to : reach.from;
            const double flow = layout.reach(r).discharge;
            if (head != node || flow <= 0) {
                continue;
            }
            const double delay = reach.area * reach.length / flow;
            const double candidate = item.first + delay;
            if (candidate < times[tail]) {
                times[tail] = candidate;
                pending.emplace(candidate, tail);
            }
        }
    }
    return times;
}

void fill_external(const Scenario& scenario, const Layout& layout, HydraulicForecast& summary) {
    Field fastest(scenario.nodes.size(), unreachable);
    std::vector<Index> candidates(scenario.nodes.size(), 0);
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (layout.boundary(i) != Boundary::inlet) {
            continue;
        }
        const auto times = travel_times(scenario, layout, i);
        for (Index n = 0; n < times.size(); ++n) {
            if (std::isfinite(times[n])) {
                fastest[n] = std::min(fastest[n], times[n]);
                ++candidates[n];
            }
        }
    }
    for (Index i = 0; i < scenario.nodes.size(); ++i) {
        if (layout.boundary(i) == Boundary::outlet) {
            summary.outlet_times.push_back({i, fastest[i], candidates[i]});
        }
    }
}

void water_totals(const Scenario& scenario, const Layout& layout, HydraulicForecast& summary) {
    const auto duration = summary.end - summary.start;
    for (Index r = 0; r < scenario.reaches.size(); ++r) {
        const auto& edge = scenario.reaches[r];
        const bool forward = layout.forward(r);
        const auto q = layout.reach(r).discharge;
        const Index upstream = forward ? edge.from : edge.to;
        const Index downstream = forward ? edge.to : edge.from;
        if (q == 0) {
            summary.stagnant.push_back(r);
        }
        if (layout.boundary(upstream) == Boundary::inlet) {
            summary.water_in += q * duration;
        }
        if (layout.boundary(downstream) == Boundary::outlet) {
            summary.water_out += q * duration;
        }
    }
}

Index minimum_steps(double duration, double step) {
    if (std::isinf(step)) {
        return 1;
    }
    const auto count = std::ceil(duration / step);
    const auto limit = static_cast<double>(std::numeric_limits<Index>::max() / 2);
    return count > limit ? std::numeric_limits<Index>::max() : std::max(static_cast<Index>(count), Index{1});
}

} // namespace

std::vector<HydraulicForecast> forecast(const Scenario& scenario) {
    std::vector<HydraulicForecast> phases;
    const Operator transport(scenario);
    double start = 0;
    for (const auto& phase : scenario.phases) {
        HydraulicForecast summary{};
        summary.start = start;
        summary.end = phase.end;
        const Layout layout(scenario, phase);
        summary.stable_step = transport.step_limit(layout);
        summary.minimum_steps = minimum_steps(phase.end - start, summary.stable_step);
        water_totals(scenario, layout, summary);
        fill_external(scenario, layout, summary);
        phases.push_back(std::move(summary));
        start = phase.end;
    }
    return phases;
}

void write_forecast(std::ostream& out, const Scenario& scenario,
                    const std::vector<HydraulicForecast>& phases) {
    out.imbue(std::locale::classic());
    out << std::setprecision(15) << "hydraulic-plan,1\n";
    out << "PHASES,start,end,water_in,water_out,step_limit,minimum_steps,stagnant_reaches\n";
    for (const auto& phase : phases) {
        out << "phase," << phase.start << ',' << phase.end << ',' << phase.water_in
            << ',' << phase.water_out << ',';
        if (std::isfinite(phase.stable_step)) {
            out << phase.stable_step;
        } else {
            out << "unbounded";
        }
        out << ',' << phase.minimum_steps << ',' << phase.stagnant.size() << '\n';
        for (auto edge : phase.stagnant) {
            out << "stagnant," << phase.start << ',' << scenario.reaches[edge].id << '\n';
        }
    }
    out << "PATHS,outlet,start,end,minimum_steady_transit,reachable_inlets\n";
    for (const auto& phase : phases) {
        for (const auto& outlet : phase.outlet_times) {
            out << "path," << scenario.nodes[outlet.outlet].id << ',' << phase.start
                << ',' << phase.end << ',';
            if (std::isfinite(outlet.seconds)) {
                out << outlet.seconds;
            } else {
                out << "unreachable";
            }
            out << ',' << outlet.sources << '\n';
        }
    }
}

} // namespace drain
