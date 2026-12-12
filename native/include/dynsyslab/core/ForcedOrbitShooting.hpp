#pragma once
// Periodic orbits of any stability (sinks, saddles, sources) of a periodically driven system, by multiple shooting on the
// stroboscopic map P (ForcedPeriodicOrbits.hpp), with their Floquet multipliers, a search over seeds and natural-parameter
// continuation in the driver amplitude.
//
//  - Multiple shooting: the unknowns are the cycle points x_0, ..., x_{p-1} and the equations F_i = P(x_i) - x_{i+1} (indices
//    mod p, angle components wrapped). Newton's method uses the block-cyclic Jacobian with blocks DP(x_i) and -I, solved by
//    dense LU with partial pivoting. Each residual spans one period, so the method stays accurate for strongly unstable
//    orbits where single shooting on P^p loses every digit (Keller 1968, Numerical Methods for Two-Point Boundary-Value
//    Problems; Lust 2001, Int. J. Bifurcation Chaos 11:2389; Doedel's AUTO, Doedel et al. 2007, for the boundary-value form).
//  - Multipliers: the eigenvalues of the monodromy M = DP(x_{p-1}) ... DP(x_0). For planar systems the small multiplier of a
//    saddle is recovered as det M / (large multiplier), with det M the product of the per-period determinants, so it keeps
//    its relative accuracy even when it lies far below machine epsilon times the large one.
//  - Crisis exponent: for a planar saddle with multipliers |a_u| > 1 > |a_s| that mediates a tangency crisis, the mean time
//    between bursts of crisis-induced intermittency scales as (p - p_c)^(-chi) with chi = 1/2 + ln|a_u| / |ln|a_s||
//    (Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365; docs/architecture/FORCED_PERIODIC_ORBITS.md).
// Numerical evidence only; CertifiedSaddle.hpp proves orbits and encloses multipliers for the driven pendulum.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Newton's method on the multiple-shooting system from p guessed points (or one point, iterated by P to make p). Returns the
// orbit (points wrapped into (-pi, pi] in the angle components), its monodromy and multipliers; throws when it does not converge.
[[nodiscard]] ForcedOrbit forcedOrbitShooting(const ODESystem& system, const SinusoidalDriver& driver,
                                              const StroboscopicSettings& settings, std::vector<std::vector<double>> guess,
                                              std::size_t period, double tolerance = 1e-11, std::size_t maxIterations = 40);

// The multipliers of a product of n x n blocks (row-major, applied in order), with the planar determinant correction above.
[[nodiscard]] std::vector<std::complex<double>> productMultipliers(const std::vector<std::vector<double>>& blocks, std::size_t n);

struct OrbitStability {
    std::string type;                          // "sink", "saddle", "source" or "nonhyperbolic"
    std::size_t unstable{};                    // multipliers with modulus > 1
    double crisisExponent{};                   // planar saddle with real multipliers: 1/2 + ln|a_u| / |ln|a_s||; else NaN
};
[[nodiscard]] OrbitStability orbitStability(const ForcedOrbit& orbit, double margin = 1e-9);

// The smallest p' dividing p with P^{p'}(x_0) = x_0 to within tolerance (the minimal period of a computed cycle).
[[nodiscard]] std::size_t minimalPeriod(const ForcedOrbit& orbit, const StroboscopicSettings& settings, double tolerance = 1e-7);

struct OrbitSearchOptions {
    double tolerance{1e-11};
    std::size_t maxIterations{40};
    double distinctRadius{1e-6};               // orbits whose point sets agree to this are the same cycle
    bool minimalOnly{true};                    // drop cycles whose minimal period is a proper divisor of p
};
// Multiple-shooting Newton from each seed state; returns the distinct period-p cycles found, in order of discovery.
[[nodiscard]] std::vector<ForcedOrbit> findForcedOrbits(const ODESystem& system, const SinusoidalDriver& driver,
                                                        const StroboscopicSettings& settings,
                                                        const std::vector<std::vector<double>>& seeds, std::size_t period,
                                                        const OrbitSearchOptions& options = {});

struct OrbitContinuation {
    ForcedOrbit orbit;                         // the orbit at `reached`
    double reached{};                          // amplitude reached (the target when complete)
    std::size_t steps{};
    bool complete{};
    std::string stopReason;                    // empty when complete
};
// Natural-parameter continuation of a cycle in the driver amplitude from `from` to `to`, with a secant predictor and step
// halving. A fold (a multiplier at +1) stops it; flips (-1) do not, since the shooting matrix stays invertible.
[[nodiscard]] OrbitContinuation continueForcedOrbit(const ODESystem& system, const SinusoidalDriver& driver,
                                                    const StroboscopicSettings& settings, const ForcedOrbit& start,
                                                    double from, double to, double maxStep, double tolerance = 1e-11);

}  // namespace dynsyslab::core
