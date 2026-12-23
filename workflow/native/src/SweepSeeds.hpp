#pragma once
// Where the solver starts for the attractors of one sweep point: the archived orbits around it, one for each attractor.
//
// A diagram shows the orbits of every pass of its sweep: each pass follows each of its starts along the parameter, which gives
// one line of the diagram, and it shows every sweep of the problem, whatever their starts and run lengths. The nearest orbit of every line on both sides of the parameter is looked at (and nothing further),
// so an attractor that the diagram shows there is among them however many orbits its neighbours have. These orbits are then
// grouped by the attractor they lie on, by comparing their archived section samples: nothing is integrated to find out that
// thirty of them are the same one. docs/architecture/TORUS_SECTIONS.md.
#include "SweepPointJob.hpp"

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

struct SweepSeed {
    std::vector<double> state;   // the last recorded section state
    std::string orbit;           // its key in the point store
    double distance{};           // from the parameter
    double gap{};                // of its samples from the picked value, in the plotted angle
    bool recurring{true};        // its samples (nearly) repeat: not chaotic
    std::size_t lines{1};        // lines of the diagram in its group
    bool near{true};             // its column is at the parameter, as the diagram shows it
    bool below{}, above{};       // the sides on which the diagram shows it
    std::vector<double> samples; // the last recorded section states, one after another
};

// One orbit's last section samples, as the grouping compares them.
struct SectionCloud {
    std::size_t dimension{}, count{}, period{};   // period: 0 when the samples do not repeat
    const double* states{};
    double extent{};
};
[[nodiscard]] SectionCloud sectionCloud(const double* states, std::size_t count, std::size_t dimension, std::size_t angle, double wrap);
// Whether two orbits lie on one attractor. `drift` is how far a point of it may move between their two parameters.
[[nodiscard]] bool sameCloud(const SectionCloud& a, const SectionCloud& b, std::size_t angle, double wrap, double drift);

// One seed for each attractor near the point, by parameter distance (then by key: the order does not depend on the store's).
[[nodiscard]] std::vector<SweepSeed> sweepSeeds(const std::filesystem::path& root, const SweepPointJob& point, double parameter,
                                                double picked, const json::Value& slice, std::size_t dimension);

}  // namespace dynsyslab::workflow::detail
