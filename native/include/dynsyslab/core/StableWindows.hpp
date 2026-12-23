#pragma once
// The parameter windows in which a driven system has an attracting cycle, found without a run that settles on it: an attractor
// is found however small its basin (docs/PARAMETER_SWEEPS.md, "Search for coexisting attractors").
//
// An attracting period-p cycle is a fixed point of P^p, and Newton's method converges to it from its own neighbourhood, whose size
// has nothing to do with the basin of attraction. Away from the range's ends it is moreover born in a saddle-node or period-doubling
// bifurcation, so it lies on a curve of cycles that also holds unstable ones, and those exist over far wider ranges. Hence
//   1. the cycles of period <= maxPeriod, of any stability, are collected at a few parameter values (PeriodicOrbitCensus.hpp);
//   2. each is followed along the parameter, round its folds (OrbitBranches.hpp, Keller 1977), over the whole range;
//   3. every stretch of these curves with all multipliers inside the unit circle is a window.
// Close to a homoclinic tangency there can be infinitely many attracting cycles (Newhouse 1974, Topology 13:9): the list holds those
// up to maxPeriod that the census reaches, a lower bound. Numerical evidence, no certificate.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct StableWindow {
    std::size_t period{};
    double birth{}, end{};           // where the cycle appears and where it stops attracting; either order
    bool fold{};                     // born in a saddle-node at `birth`
    bool birthInside{}, endInside{}; // false: the range cuts the window there
    double startParameter{};         // just inside `birth`
    std::vector<std::vector<double>> start;   // the cycle there, all its points

    // Where the attractor born here is expected to vanish. In a window of the period-p map the cycle's own doublings and chaos follow
    // its loss of stability, to a crisis at about 9/4 of the distance from birth to the first doubling (Yorke, Grebogi, Ott &
    // Tedeschini-Lalli 1985, Phys. Rev. Lett. 54:1095). `end` for a window that is no such one or is cut.
    [[nodiscard]] double lastExpected() const { return fold && endInside ? birth + 2.25 * (end - birth) : end; }
};

struct StableWindowOptions {
    std::size_t maxPeriod{6};
    std::size_t values{5};                 // parameter values at which cycles are collected
    std::size_t seeds{24};                 // per axis of the box
    std::vector<double> low, high;         // the box of states
    std::size_t maxPeriods{60000};         // applications of P for each curve
    std::size_t threads{1};
    double narrowest{1e-6};                // windows below this fraction of the range are left out: no sweep value would fall into them
    double wrap{6.283185307179586};
};

struct StableWindows {
    std::vector<StableWindow> windows;     // widest first
    std::size_t cycles{}, curves{};        // collected, and distinct curves they lie on
};

// Empty for a system that TaylorPeriodMap does not support.
[[nodiscard]] StableWindows stableWindows(const DrivenFamily& family, const StroboscopicSettings& settings, double first, double last,
                                          const StableWindowOptions& options);

}  // namespace dynsyslab::core
