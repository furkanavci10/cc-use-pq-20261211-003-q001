#include "drain/engine.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace drain {
namespace {

class Sum {
public:
    void add(double value) {
        const double adjusted = value - remainder_;
        const double next = sum_ + adjusted;
        remainder_ = (next - sum_) - adjusted;
        sum_ = next;
    }
    double value() const { return sum_; }
private:
    double sum_{};
    double remainder_{};
};

double total_inventory(const Scenario& scenario, const Field& state) {
    if (state.size() != scenario.cells) {
        throw std::logic_error("account cannot read a field of a different geometry");
    }
    Sum total;
    for (const auto& reach : scenario.reaches) {
        const double volume = reach.volume();
        for (Index i = 0; i < reach.cells; ++i) {
            total.add(state[reach.offset + i] * volume);
        }
    }
    return total.value();
}

} // namespace

Account::Account(const Scenario& scenario, const Field& first)
    : scenario_(scenario), nodes_(scenario.nodes.size()), initial_(total_inventory(scenario, first)) {}

void Account::advance(const Exchange& exchange, const Layout& layout) {
    if (exchange.inlet.size() != nodes_.size() || exchange.outlet.size() != nodes_.size()) {
        throw std::logic_error("boundary summary does not match node count");
    }
    for (Index i = 0; i < nodes_.size(); ++i) {
        const auto boundary = layout.boundary(i);
        const double incoming = exchange.inlet[i];
        const double outgoing = exchange.outlet[i];
        // Totals stay indexed by physical node.  Every unit of mass keeps the
        // sign of the stage direction in which it crossed: an end that was
        // fed earlier but now supplies water adds its outflow to "supplied"
        // and keeps the earlier "received" credit untouched.
        if (!std::isfinite(incoming) || !std::isfinite(outgoing) || incoming < -1e-9 || outgoing < -1e-9 ||
            (boundary != Boundary::inlet && incoming != 0) ||
            (boundary != Boundary::outlet && outgoing != 0)) {
            throw std::runtime_error("invalid boundary exchange at " + scenario_.nodes[i].id);
        }
        nodes_[i].supplied += std::max(0.0, incoming);
        nodes_[i].received += std::max(0.0, outgoing);
    }
}

Closure Account::close(const Field& state) const {
    Sum supplied;
    Sum received;
    for (const auto& node : nodes_) {
        supplied.add(node.supplied);
        received.add(node.received);
    }
    const double stored = total_inventory(scenario_, state);
    const double residual = initial_ + supplied.value() - received.value() - stored;
    return {initial_, supplied.value(), received.value(), stored, residual};
}

std::vector<double> Account::reach_inventory(const Field& state) const {
    if (state.size() != scenario_.cells) {
        throw std::logic_error("inventory field does not match the scenario");
    }
    std::vector<double> inventory;
    inventory.reserve(scenario_.reaches.size());
    for (const auto& reach : scenario_.reaches) {
        Sum local;
        for (Index i = 0; i < reach.cells; ++i) {
            local.add(state[reach.offset + i]);
        }
        inventory.push_back(local.value() * reach.volume());
    }
    return inventory;
}

} // namespace drain
