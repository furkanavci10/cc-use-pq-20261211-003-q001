#pragma once
#include <cstddef>
#include <iosfwd>
#include <stdexcept>
#include <string>
#include <vector>

namespace drain {

using Index = std::size_t;

enum class Role { inlet, junction, outlet };
enum class Shape { uniform, patch, cosine };

struct Node {
    std::string id;
    Role role;
    std::vector<Index> incoming;
    std::vector<Index> outgoing;
};

struct Reach {
    std::string id;
    Index from{};
    Index to{};
    Index cells{};
    double length{};
    double area{};
    double dispersion{};
    Index offset{};
    double width() const { return length / static_cast<double>(cells); }
    double volume() const { return area * width(); }
};

struct Initial {
    Index reach;
    Shape shape;
    double first;
    double second;
    double third;
};

struct Phase {
    double end;
    std::vector<double> flow;      // signed: negative runs against from->to
    std::vector<double> source;    // concentration declared at each boundary end
    std::vector<char> stated;      // whether a supply record named the node
};

struct Site {
    std::string id;
    Index reach;
    double position;
    double threshold;
};

struct Scenario {
    std::vector<Node> nodes;
    std::vector<Reach> reaches;
    std::vector<Phase> phases;
    std::vector<Initial> initial;
    std::vector<Site> sites;
    Index cells{};
    double sample_period{};
    double cfl{};
    Index max_steps{};
    // True when at least one stage runs water against the declared reach
    // direction, so reports expose stage orientation.
    bool bidirectional{};
};

constexpr Index cell_limit = 240000;
constexpr Index sample_row_limit = 120000;

Scenario read_scenario(std::istream& source);
void seal_network(Scenario& scenario);
std::vector<double> initial_field(const Scenario& scenario);
const char* role_name(Role role);

// Hydraulic orientation of one reach inside one phase.  The discharge is
// nonnegative and "forward" says whether it runs along the declared from-to
// axis; a reversed stage walks the cells in the opposite order.
struct Orientation {
    double discharge;
    bool forward;
};

// Boundary roles follow the instantaneous water direction.  A declared inlet
// that now receives becomes an outlet for the stage, and a declared outlet that
// now feeds clean water becomes an inlet.  Junctions always mix; the stage
// water balance rejects one that would act as an external end.  In one-way
// networks every role matches the declared topology, so existing scenarios are
// unaffected.
enum class Boundary { inlet, junction, outlet };

class Layout {
public:
    Layout(const Scenario& scenario, const Phase& phase);
    const Orientation& reach(Index r) const { return reaches_[r]; }
    // True when the reach is traversed from its declared from-end.  The
    // transport operator always walks cells in the physical flow direction.
    bool forward(Index r) const { return reaches_[r].forward; }
    Boundary boundary(Index node) const { return nodes_[node]; }
    double source(Index node) const { return source_[node]; }
private:
    std::vector<Orientation> reaches_;
    std::vector<Boundary> nodes_;
    std::vector<double> source_;
};

class ConfigError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

} // namespace drain
