#pragma once
// Internal helpers of the flip-cascade search (FlipCascade.cpp): the flip test function chi = det(DP^p + I), a damped
// (step-capped) Newton solve of P^p(x) = x that also accumulates ln |det DP^p| along the orbit, and the stability window used
// to pick the newborn doubled orbit. Not a public API.
//
// chi = det(M + I) is the characteristic polynomial of M = DP^p at -1, up to sign: it vanishes exactly when -1 is a
// multiplier and changes sign there, whether the two multipliers nearest -1 were real or a complex pair before the flip
// (for a planar map chi = 1 + tr M + det M). Bracketing on its sign is the rule of the double-double map cascades
// (MapCascade.cpp; Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1).
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core::detail {

// det of a row-major n x n matrix (partial pivoting).
[[nodiscard]] double squareDeterminant(std::vector<double> a, std::size_t n);

// chi = det(M + I) of a row-major monodromy.
[[nodiscard]] double flipDeterminant(const std::vector<double>& monodromy, std::size_t n);

// Newton's method on P^p(x) = x with every step shortened to at most `cap` in norm (cap = 0: plain Newton), and halved while
// the residual grows. Fills the orbit's points, monodromy and multipliers; *logDet (when given) receives
// sum_i ln |det DP(x_i)| over the orbit at the solution. Throws when the residual does not reach the tolerance.
[[nodiscard]] ForcedOrbit cappedPeriodicOrbit(const ODESystem& system, const SinusoidalDriver& driver,
                                              const StroboscopicSettings& settings, std::vector<double> x, std::size_t period,
                                              double tolerance, std::size_t maxIterations, double cap, double* logDet);

// sum_i ln |det DP(x_i)| over the points of a solved orbit (one variational integration per point).
[[nodiscard]] double orbitLogDeterminant(const ODESystem& system, const SinusoidalDriver& driver,
                                         const StroboscopicSettings& settings, const ForcedOrbit& orbit);

// The real multiplier nearest -1 (+inf when none is real) and, when asked, its unit eigenvector at points[0].
[[nodiscard]] double nearestFlipMultiplier(const ForcedOrbit& orbit, std::vector<double>* vector);

// The newborn orbit's test: chi > 0 and every multiplier in the closed unit disc (to 1e-7). For a planar orbit with
// det in (0, 1] this is the window 0 < chi <= 2 (1 + det).
[[nodiscard]] bool inStabilityWindow(const ForcedOrbit& orbit);

}  // namespace dynsyslab::core::detail
