#pragma once
// Section samples of one long, periodically forced orbit: the points of a bifurcation diagram at one
// parameter value. After a transient of whole forcing cycles the orbit is sampled either
//   stroboscopically, once per forcing period T at t0 + kT (the time-T map), or
//   on a Poincare section x[c] = value crossed in a given direction, each crossing located to the
//   integrator's accuracy: a cubic Hermite guess on the output grid (the dense-output idea of Hairer,
//   Norsett & Wanner, Solving ODEs I, 2nd ed. 1993, sec. II.6) refined by Newton steps along the
//   integrated flow (event location: Shampine & Thompson, Comput. Math. Appl. 39 (2000) 43-54).
// The integration advances in blocks of whole cycles, so memory is bounded by one block however long
// the run, and the step budget (IntegrationOptions::maximumInternalSteps) applies to each block.
// Bifurcation diagrams from stroboscopic and section samples: Strogatz, Nonlinear Dynamics and Chaos,
// 2nd ed. (2015), sec. 10.2 and 12.5; Taylor, Classical Mechanics (2005), sec. 12.5-12.7 (the driven
// damped pendulum's period-doubling cascade).

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/System.hpp>

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

enum class SectionMode { stroboscopic, poincare };

// Adaptive transient: the transient ends at the first whole cycle k >= minimumCycles at which the
// stroboscopic state x_k = x(t0 + kT) repeats with some period p <= maximumPeriod, that is
//   |x_j[i] - x_{j-p}[i]| <= tolerance * (1 + |x_j[i]|)  for every component i and every j in (k - w, k],
// w = max(p, confirmCycles). Components with wrapPeriods[i] > 0 are compared on the circle. An orbit that
// never settles (chaos, a quasi-periodic torus, a period above the bound) runs the full transientCycles.
// Steady-state detection of a sampled periodic orbit: Parker & Chua, Practical Numerical Algorithms
// for Chaotic Systems (Springer 1989), sec. 2.5 and 6.1.
struct TransientConvergence {
    bool enabled{false};
    double tolerance{1e-8};
    std::size_t minimumCycles{50};
    std::size_t maximumPeriod{16};
    std::size_t confirmCycles{8};
    std::size_t checkBlockCycles{16};  // transient blocks while checking: at most this many cycles wasted
    std::vector<double> wrapPeriods;   // per component, 0: not wrapped (may be shorter than the state)
};

struct SectionSampling {
    SectionMode mode{SectionMode::stroboscopic};
    double period{};                    // forcing period T (model time)
    std::size_t transientCycles{};      // discarded cycles
    std::size_t retainedCycles{1};      // sampled cycles
    std::size_t samplesPerCycle{1};     // output grid per cycle (fixed-step methods: one step each)
    std::size_t cyclesPerBlock{256};    // integration block; bounds memory and the step budget
    // Poincare section x[component] = value; direction +1 (increasing), -1 (decreasing), 0 (either).
    std::size_t component{};
    double value{};
    int direction{1};
    // Optional: end the transient once the stroboscopic state has converged (transientCycles is then
    // the maximum). Absent (disabled), every orbit runs exactly transientCycles, as before.
    TransientConvergence convergence;
};

struct SectionSamples {
    std::vector<double> times;          // section times
    std::vector<double> states;         // row-major, times.size() x dimension
    std::vector<double> finalState;     // at finalTime (the end of the last cycle reached)
    double finalTime{};
    std::size_t cyclesCompleted{};
    std::size_t transientCycles{};      // transient actually integrated (adaptive: where it converged)
    std::size_t convergedPeriod{};      // adaptive: the period p found, 0 when it ran the full transient
    std::string termination;            // empty when every cycle was integrated
    IntegrationStatistics statistics;
};

// `progress` receives the fraction of cycles completed after each block. Cancellation propagates as
// ExecutionCancelled; any other integration failure ends the run early with `termination` set.
[[nodiscard]] SectionSamples sampleSection(ODESystem& system, const std::vector<double>& initialState,
                                           double initialTime, const IntegrationOptions& options,
                                           const SectionSampling& sampling,
                                           const ExecutionContext* execution = nullptr,
                                           const std::function<void(double)>& progress = {});

// x reduced to [-period/2, period/2) (an angle on the circle); period <= 0 returns x.
[[nodiscard]] double wrapToPeriod(double x, double period);

}  // namespace dynsyslab::core
