#pragma once
// Spectral entry of a driven or mapped period-doubling family from its flip lattice (the inner data of the two-Koopman
// description): the flip parameters mu_k (a multiplier of the period-2^k cycle, an eigenvalue of the linearized Koopman
// operator of the period map at the cycle, equals -1), the slope d m_k / d mu of that multiplier, and the area contraction
// det DP^{2^k} of the cycle. With the outer data (the unstable eigenvalue delta of the renormalization operator at the
// Feigenbaum fixed point and one calibration of the chart coordinate u of the unstable eigenfunction at a flip) they give:
//
//   mu_k - mu_inf ~ (u_E / L_0) delta^{-k}     the lattice (Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch
//                                              1981, J. Stat. Phys. 25:1; Lyubich 1999, Ann. Math. 149:319 for the
//                                              transversality of an analytic family to the hybrid class);
//   a_flip = lim delta^k |mu_k - mu_inf|        the one inner number of the entry; u_E = L_k |mu_k - mu_inf| is the same at
//                                              every level k, where L_k = |du/dmu| of the level-k map in the chart;
//   Theta_k = |m_k'| |mu_inf - mu_k|            tends to a universal number (the first-order slope of the multiplier along
//                                              the unstable manifold of the fixed point, times u_E).
//
// Everything here is first order in the eigenfunction expansion of the outer Koopman operator: the corrections are
// O(rho^k) for the stable eigenvalues rho of DR at the fixed point and the nonlinear remainder is not computed (it is the
// box constant of the upper bound, docs/architecture/SPECTRAL_ENTRY.md). Numerical evidence, not a certificate.
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace dynsyslab::core {

inline constexpr double kFeigenbaumDelta = 4.669201609102990671853;

struct FlipLatticeEntry {
    std::size_t level{};  // k: the flip of the cycle of period 2^k times the start period (k = 0 for the first flip)
    double mu{};          // flip parameter mu_k
    double slope{std::numeric_limits<double>::quiet_NaN()};           // d m_k / d mu at mu_k (the multiplier through -1)
    double slopeTolerance{std::numeric_limits<double>::quiet_NaN()};  // |difference of two step sizes|
    double logDet{std::numeric_limits<double>::quiet_NaN()};          // ln |det DP^p| of the cycle (p = its period in maps)
    double period{std::numeric_limits<double>::quiet_NaN()};          // p in maps
};

struct FlipLatticeOptions {
    double delta{kFeigenbaumDelta};
    std::size_t windowFirst{0}, windowLast{std::numeric_limits<std::size_t>::max()};  // levels used for the limits
    double lnB{std::numeric_limits<double>::quiet_NaN()};  // ln of the per-period Jacobian when it is constant (optional)
    // Calibration of the chart coordinate at a flip: u_E = L_ref |mu_ref - mu_inf_ref| from a system whose level-k chart
    // slope L_ref is known (the pendulum's family certificate). NaN: no chart numbers are predicted.
    double referenceSlope{std::numeric_limits<double>::quiet_NaN()};
    double referenceMu{std::numeric_limits<double>::quiet_NaN()};
    double referenceMuInf{std::numeric_limits<double>::quiet_NaN()};
    double boxRadius{3.8e-3};    // r_1 of the certified box
    double thinBound{5.44e-12};  // b_0, the transverse bound e(F) <= b_0
};

struct FlipLatticeRow {
    std::size_t level{};
    double mu{};
    double ratio{std::numeric_limits<double>::quiet_NaN()};           // (mu_k - mu_{k-1}) / (mu_{k+1} - mu_k)
    double muInfFromDelta{std::numeric_limits<double>::quiet_NaN()};  // mu_{k+1} + (mu_{k+1} - mu_k) / (delta - 1)
    double muInfFromRatio{std::numeric_limits<double>::quiet_NaN()};  // the same with the measured ratio
    double aFlip{std::numeric_limits<double>::quiet_NaN()};           // delta^k |mu_k - mu_inf|
    double slope{std::numeric_limits<double>::quiet_NaN()};
    double slopeRatio{std::numeric_limits<double>::quiet_NaN()};      // |m'_{k+1}| / |m'_k|, tends to delta
    double theta{std::numeric_limits<double>::quiet_NaN()};           // |m'_k| |mu_inf - mu_k|
    double logDetPerMap{std::numeric_limits<double>::quiet_NaN()};    // logDet / p
    double predictedSlopeU{std::numeric_limits<double>::quiet_NaN()}; // L_k = u_E / |mu_k - mu_inf|
    double predictedThin{std::numeric_limits<double>::quiet_NaN()};   // |det DP^p| = exp(logDet): the transverse size e(F)
    double predictedBoxHalfWidth{std::numeric_limits<double>::quiet_NaN()};  // r_1 / L_k: the parameter distance from mu_inf
                                                                          // inside which the level-k map has |u| <= r_1
};

struct FlipLatticeAnalysis {
    std::vector<FlipLatticeRow> rows;
    double muInf{std::numeric_limits<double>::quiet_NaN()}, muInfSpread{std::numeric_limits<double>::quiet_NaN()};
    double aFlip{std::numeric_limits<double>::quiet_NaN()}, aFlipSpread{std::numeric_limits<double>::quiet_NaN()};
    double theta{std::numeric_limits<double>::quiet_NaN()}, thetaSpread{std::numeric_limits<double>::quiet_NaN()};
    double uE{std::numeric_limits<double>::quiet_NaN()};       // from the calibration
    double uEOverBox{std::numeric_limits<double>::quiet_NaN()}; // u_E / r_1: the flip lies in the box in u when below 1
    double boxDepthOffset{std::numeric_limits<double>::quiet_NaN()};  // ln(u_E / r_1) / ln delta: the box edge in u lies where
                                                                      // the flip lattice would have index k + this
    double jacobianPerMap{std::numeric_limits<double>::quiet_NaN()}, jacobianSpread{std::numeric_limits<double>::quiet_NaN()};
    std::size_t firstThinLevel{std::numeric_limits<std::size_t>::max()};  // first level with |det| <= b_0
};

// The lattice analysis of entries sorted by level; throws when fewer than three entries lie in the window.
[[nodiscard]] FlipLatticeAnalysis analyzeFlipLattice(const std::vector<FlipLatticeEntry>& entries,
                                                     const FlipLatticeOptions& options = {});

}  // namespace dynsyslab::core
