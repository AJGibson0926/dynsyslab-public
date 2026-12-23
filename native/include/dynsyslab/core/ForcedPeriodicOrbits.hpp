#pragma once
// Periodic orbits and period-doubling (flip) bifurcations of a periodically driven system x' = f(t, x) + B(x) u(t), with
// u(t) = A cos(2 pi f t + phi) the system's SinusoidalDriver. Everything is a statement about the stroboscopic map P, the flow
// over one forcing period T = 1/f started at t = 0 (Guckenheimer & Holmes, Nonlinear Oscillations, Dynamical Systems, and
// Bifurcations of Vector Fields, 1983, sec. 1.5 and 3.5).
//
//  - P and DP come from one integration of the state with its variational equation Phi' = (Df + u DB) Phi, by the fixed-step
//    8th-order Dormand-Prince formula (Hairer, Norsett & Wanner, Solving ODEs I, 2nd ed., 1993, sec. II.5).
//  - A period-p orbit solves P^p(x) = x (angle components compared modulo 2 pi) by Newton's method with the monodromy
//    DP^p(x). Its Floquet multipliers are the eigenvalues of DP^p; their product is the Jacobian determinant of P^p.
//  - A flip bifurcation is an amplitude A_k where a multiplier of the period-2^k orbit, followed in A, crosses -1. Successive
//    A_k give Feigenbaum's ratios (A_k - A_{k-1}) / (A_{k+1} - A_k) -> delta = 4.6692... (Feigenbaum 1978, J. Stat. Phys.
//    19:25; Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1, for dissipative maps of the plane).
// Numerical evidence only: no interval enclosure, no certificate of an infinite cascade.
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core {

struct StroboscopicSettings {
    std::size_t stepsPerPeriod{256};       // fixed steps over one forcing period (DOP853, or Taylor steps)
    std::vector<std::size_t> angles;       // state components compared modulo 2 pi
    // "dop853" (default) or "taylor": the Taylor-series period map of TaylorPeriodMap.hpp (Moore 1966; Jorba & Zou 2005), for
    // catalogue systems with elementary expressions; about 40 steps of order 16 per period match 256 DOP853 steps to 1e-14.
    // Sampling inside a period (sampleStroboscopicPeriod) always uses DOP853.
    std::string integrator{"dop853"};
    std::size_t taylorOrder{16};
};

// P over one forcing period; fills the row-major monodromy DP when asked. The driver's frequency must be positive.
[[nodiscard]] std::vector<double> stroboscopicMap(const ODESystem& system, const SinusoidalDriver& driver,
                                                  const StroboscopicSettings& settings, const std::vector<double>& state,
                                                  std::vector<double>* monodromy = nullptr);

// P^N at many points in one call (N >= 1 forcing periods), with DP^N = DP(x_{N-1}) ... DP(x_0) from the variational
// equation when monodromies are asked. Angle components are wrapped into [-pi, pi] after every period, so a long orbit
// keeps its absolute precision, and each image's angle is returned on the branch nearest its start's angle. The points are
// dealt round-robin to the given systems, one thread per system (an ODESystem is not assumed thread-safe); the results do
// not depend on the number of threads.
struct StroboscopicImages {
    std::vector<std::vector<double>> images;       // P^N(x), one per point
    std::vector<std::vector<double>> monodromies;  // row-major DP^N(x), one per point; empty unless asked
};
[[nodiscard]] StroboscopicImages stroboscopicPowers(const std::vector<const ODESystem*>& workers,
                                                    const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                                                    const std::vector<std::vector<double>>& points, std::size_t periods,
                                                    bool monodromy);

// Sample one forcing period at equally spaced phases, including phase zero and excluding
// the next period's phase zero. The returned state is the endpoint at the next period.
[[nodiscard]] std::vector<double> sampleStroboscopicPeriod(const ODESystem& system,
    const SinusoidalDriver& driver, const StroboscopicSettings& settings, const std::vector<double>& state,
    std::size_t phaseCount, std::vector<double>& phaseStates);

struct ForcedOrbit {
    std::size_t period{};                              // in forcing periods
    std::vector<std::vector<double>> points;           // x, P(x), ..., P^{p-1}(x)
    std::vector<double> monodromy;                     // D P^p at points[0], row-major
    std::vector<std::complex<double>> multipliers;
    double residual{};                                 // |P^p(x) - x| at the solution (angles wrapped)
    std::size_t iterations{};
};

// Newton's method on P^p(x) = x from a guess; throws when it does not converge to the tolerance.
[[nodiscard]] ForcedOrbit forcedPeriodicOrbit(const ODESystem& system, const SinusoidalDriver& driver,
                                              const StroboscopicSettings& settings, std::vector<double> guess,
                                              std::size_t period, double tolerance = 1e-11, std::size_t maxIterations = 40);

struct FlipCascadeOptions {
    double amplitudeStart{}, amplitudeEnd{};  // the search interval of the driver amplitude A (of the family's parameter mu when
                                              // a DrivenFamily is given); the cascade is followed from amplitudeStart toward
                                              // amplitudeEnd, so amplitudeEnd < amplitudeStart searches downward
    double initialStep{};                     // first marching step in |A| (later steps follow the observed ratios)
    std::size_t levels{8};                    // flips to locate: periods p, 2p, ..., 2^(levels-1) p losing stability
    std::size_t startPeriod{1};               // p: the period of the attracting orbit followed first (a window's period, say)
    std::size_t settlePeriods{2000};          // iterations of P that settle the start state onto the attractor
    double parameterTolerance{1e-13};         // on A_k, relative to |A_k|
    double orbitTolerance{1e-11};
    std::size_t maxNewtonIterations{40};
    bool multipleShooting{false};             // Newton on the multiple-shooting system (ForcedOrbitShooting.hpp): deep levels
    // Bracket each flip on the sign of chi = det(DP^p + I) (default), which changes sign at a multiplier -1 whether the
    // multipliers were a complex pair or real before it; false brackets on the real multiplier nearest -1 (the earlier rule,
    // which steps over the short real window before each flip when the damping per orbit period is small).
    bool determinantBracket{true};
    double newtonStepCap{0.02};               // single shooting: largest Newton step |dx| (damped Newton), so a cycle close to
                                              // a lower-period orbit is not lost; 0 = undamped
};

struct FlipBifurcation {
    std::size_t period{};          // the orbit that loses stability: its multiplier crosses -1
    double amplitude{};            // A_k (mu_k, the family's parameter, when a DrivenFamily is given)
    ForcedOrbit orbit;             // the orbit at A_k
    std::vector<double> flipVector;  // eigenvector of the -1 multiplier at points[0]
    // ln |det DP^p| accumulated along the orbit, sum of ln |det DP(x_i)| over its p points (each det from the variational
    // equation over one period, so no product of p matrices underflows); s = -logDet is the area shrink per orbit period.
    double logDet{};
};

struct FlipCascadeResult {
    std::vector<FlipBifurcation> flips;  // every level located, kept when a deeper level fails
    std::string stopReason;               // why the search stopped ("levels reached" when it found them all)
    double stoppedAt{};                   // the amplitude where it stopped
    std::size_t stoppedPeriod{};          // the period being followed or sought when it stopped
};

// Follows the attracting period-p orbit (p = startPeriod; the start state is settled for settlePeriods first) from
// amplitudeStart toward amplitudeEnd, and each flip in turn: brackets the amplitude where a multiplier crosses -1, refines it
// by the Illinois method, and switches to the doubled orbit. A failed Newton solve, a lost branch, the end of the interval or
// a gap below the tolerances ends the search; the levels already found are returned with the reason.
[[nodiscard]] FlipCascadeResult flipCascadeReport(const ODESystem& system, const SinusoidalDriver& driver,
                                                  const StroboscopicSettings& settings, const std::vector<double>& start,
                                                  const FlipCascadeOptions& options);
// A one-parameter family of driven systems: the system and its driver at the parameter value mu. The driver amplitude is one
// family (the overload above); a system parameter, such as the pendulum's bias torque, is another: rebuild the system at mu.
using DrivenFamily = std::function<std::pair<std::shared_ptr<const ODESystem>, SinusoidalDriver>(double mu)>;
// The same search with the family's parameter as the bifurcation parameter (options.amplitudeStart/End bound mu).
[[nodiscard]] FlipCascadeResult flipCascadeReport(const DrivenFamily& family, const StroboscopicSettings& settings,
                                                  const std::vector<double>& start, const FlipCascadeOptions& options);
// The flips of flipCascadeReport alone.
[[nodiscard]] std::vector<FlipBifurcation> flipCascade(const ODESystem& system, const SinusoidalDriver& driver,
                                                       const StroboscopicSettings& settings, const std::vector<double>& start,
                                                       const FlipCascadeOptions& options);

// Basin fields of an attracting planar period-p cycle with real multipliers, evaluated at each start state x:
//  - index: the cycle point whose domain x lies in, as n in 0..p-1 with P^k(x) -> x0 for k = -n mod p (so n(P(x)) = n(x)+1);
//    -1 when x is not within captureRadius of x0 after maxPeriods periods (another attractor, or too slow);
//  - principal: the slow eigenfunction psi of P^p on the domain of x0, transported to x: psi(x) = l.(P^k(x) - x0) / mu^{k div p}
//    at the first k with |P^k(x) - x0| < captureRadius (the error is quadratic in captureRadius).
// For a negative slow multiplier, sgn(psi) is an exact eigenfunction of P^p with eigenvalue -1, discontinuous on the strong
// stable manifold {psi = 0}; after a flip it becomes the half-cycle index of the period-2p cycle (docs: FORCED_PERIODIC_ORBITS.md).
struct CycleField {
    std::size_t period{};
    double slow{}, fast{};                 // multipliers of D P^p, |slow| >= |fast|
    std::vector<double> left;              // unit left eigenvector of the slow multiplier at points[0]
    std::vector<int> index;
    std::vector<double> principal, steps;  // steps: periods to capture
};
[[nodiscard]] CycleField forcedCycleField(const ODESystem& system, const SinusoidalDriver& driver,
                                          const StroboscopicSettings& settings, const ForcedOrbit& orbit,
                                          const std::vector<std::vector<double>>& starts, std::size_t maxPeriods,
                                          double captureRadius);

}  // namespace dynsyslab::core
