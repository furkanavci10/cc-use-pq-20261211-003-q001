#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace drain {
namespace {

double limited(double left, double center, double right) {
    const double a = center - left;
    const double b = right - center;
    if (a * b <= 0) {
        return 0;
    }
    const double s = std::min({2 * std::abs(a), 2 * std::abs(b), std::abs(a + b) / 2});
    return std::copysign(s, a);
}

double bounded_face(double left, double cell, double right) {
    return cell + 0.5 * limited(left, cell, right);
}

// Outflow face value at the physical downstream end.  The storage index of
// that end depends on the hydraulic orientation of the stage.
double tail_value(const Reach& reach, const Field& state, bool forward) {
    const Index start = reach.offset;
    const Index index = forward ? start + reach.cells - 1 : start;
    const double tail = state[index];
    const Index neighbour = forward ? index - 1 : index + 1;
    // An open downstream boundary extrapolates the last cell and a closed
    // loop wraps around to the other end.
    const double extension = reach.from == reach.to ? state[forward ? start : start + reach.cells - 1]
        : 2 * tail - state[neighbour];
    return std::clamp(bounded_face(state[neighbour], tail, extension), 0.0, 2 * std::max(0.0, tail));
}

Index flow_index(const Reach& reach, Index order_index, bool forward) {
    return forward ? reach.offset + order_index : reach.offset + reach.cells - 1 - order_index;
}

} // namespace

Rates::Rates(Index nodes) : inlet(nodes), outlet(nodes) {}

void Rates::reset() {
    std::fill(inlet.begin(), inlet.end(), 0);
    std::fill(outlet.begin(), outlet.end(), 0);
}

Operator::Operator(const Scenario& s) : scenario_(s), node_mass_(s.nodes.size()),
    node_water_(s.nodes.size()), outgoing_face_(s.reaches.size()) {
    Index widest = 0;
    for (const auto& edge : scenario_.reaches) {
        widest = std::max(widest, edge.cells);
    }
    faces_.resize(widest + 1);
}

double Operator::step_limit(const Layout& layout) const {
    double limit = std::numeric_limits<double>::infinity();
    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const double dx = reach.width();
        const double adv = std::abs(layout.reach(r).discharge) / reach.volume();
        const double diff = 2 * reach.dispersion / (dx * dx);
        if (adv + diff > 0) {
            limit = std::min(limit, scenario_.cfl / (adv + diff));
        }
    }
    return limit;
}

void Operator::evaluate(const Field& state, const Layout& layout, Field& derivative, Rates& rates) {
    if (state.size() != scenario_.cells || derivative.size() != state.size()) {
        throw std::logic_error("transport state dimensions disagree");
    }
    rates.reset();
    std::fill(node_mass_.begin(), node_mass_.end(), 0);
    std::fill(node_water_.begin(), node_water_.end(), 0);
    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const bool forward = layout.forward(r);
        const double q = layout.reach(r).discharge;
        const Index upstream = forward ? reach.from : reach.to;
        const Index downstream = forward ? reach.to : reach.from;
        const double flux = q * tail_value(reach, state, forward);
        outgoing_face_[r] = flux;
        node_mass_[downstream] += flux;
        node_water_[upstream] += q;
    }

    for (Index r = 0; r < scenario_.reaches.size(); ++r) {
        const auto& reach = scenario_.reaches[r];
        const bool forward = layout.forward(r);
        const Index upstream = forward ? reach.from : reach.to;
        const Index downstream = forward ? reach.to : reach.from;
        const double q = layout.reach(r).discharge;
        const double div = reach.area * reach.dispersion / reach.width();
        const Index start = reach.offset;
        const Index last = start + reach.cells - 1;
        const bool loop = reach.from == reach.to;

        const double start_concentration = layout.boundary(upstream) == Boundary::inlet
            ? layout.source(upstream)
            : node_water_[upstream] > 0 ? node_mass_[upstream] / node_water_[upstream] : 0;
        faces_[0] = q * start_concentration;
        if (loop) {
            faces_[0] = outgoing_face_[r] - div * (state[start] - state[last]);
        }
        if (layout.boundary(upstream) == Boundary::inlet) {
            rates.inlet[upstream] += faces_[0];
        }

        const double ghost = loop ? state[last] : start_concentration;
        for (Index f = 1; f < reach.cells; ++f) {
            const Index center_cell = flow_index(reach, f - 1, forward);
            const Index downstream_cell = flow_index(reach, f, forward);
            const double left = f == 1 ? ghost : state[flow_index(reach, f - 2, forward)];
            const double center = state[center_cell];
            const double right = state[downstream_cell];
            faces_[f] = q * bounded_face(left, center, right) - div * (right - center);
        }
        faces_[reach.cells] = loop ? faces_[0] : outgoing_face_[r];
        if (layout.boundary(downstream) == Boundary::outlet) {
            rates.outlet[downstream] += faces_[reach.cells];
        }
        const double inverse_volume = 1 / reach.volume();
        for (Index i = 0; i < reach.cells; ++i) {
            const Index cell = flow_index(reach, i, forward);
            derivative[cell] = (faces_[i] - faces_[i + 1]) * inverse_volume;
        }
    }
}

} // namespace drain
