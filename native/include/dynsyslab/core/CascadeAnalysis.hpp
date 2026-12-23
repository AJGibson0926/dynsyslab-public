#pragma once
// Analysis of period-doubling cascades: the dissipative crossover curve D(s) of the gap ratios, the corrections to it, the
// decomposition of the flip parameters over scaling exponents, Aitken limits, and log-periodic exponent fits.
//
//  - Crossover. In a planar map (or a period map of a forced planar flow) the ratio delta_m of the flip gaps around the flip
//    of period 2^m depends, beyond the first levels, on one number: the area shrink s_m = -ln det D F^(2^m) of the flipping
//    orbit. It falls from the area-preserving value 8.7211 (s -> 0; Benettin, Cercignani, Galgani & Giorgilli 1980, Lett.
//    Nuovo Cimento 28:1; Greene, MacKay, Vivaldi & Feigenbaum 1981, Physica D 3:468) to Feigenbaum's 4.6692 (s -> infinity;
//    Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1), dipping just below it near
//    s = 8 (Zisook 1981, Phys. Rev. A 24:1640; van der Weele, Capel, Calkoen & Post 1986, Physica A 135; Quispel 1985, Phys.
//    Lett. A 107). D(s) is read off Henon cascades (Henon 1976, Commun. Math. Phys. 50:69) at constant log-Jacobian c,
//    b = -e^(-c), whose s_m = 2^m c, from the levels m >= minLevel where the family's own transients have decayed.
//  - Corrections. e_m = delta_m - D(s_m); the product A_m = e_m prod_{k<=m} D(s_k) is flat when the leading correction decays
//    at the local unstable rate of renormalization (the delta^(-1) lattice term). The Henon reference at the same (s_m, m),
//    c = s_m / 2^m, leaves only the two systems' non-universal parts in r_m = delta_m - delta_m(Henon).
//  - Decomposition. a_k = a_inf + sum_j c_j mu_j^k over products of 1/delta and the contracting renormalization eigenvalues,
//    solved in double-double from the deepest levels (Feigenbaum 1979, J. Stat. Phys. 21:669; Collet & Eckmann 1980).
//  - Log-periodic fit. ln y = c0 + chi ln x + sum_h (a_h cos + b_h sin)(2 pi h ln x / P): a scaling exponent chi with a
//    periodic modulation of period P in ln x (e.g. P = ln delta).
// Numerical evidence only: nothing here is a certificate.
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace dynsyslab::core {

inline constexpr double kAreaPreservingDelta = 8.721097200;      // Greene, MacKay, Vivaldi & Feigenbaum 1981
inline constexpr double kDissipativeDelta = 4.669201609102990;   // Feigenbaum 1978

struct CrossoverPoint {
    double m{};       // level: the ratio around the flip of period 2^m (relative to the first period)
    double s{};       // area shrink of that flip's orbit, -ln det
    double delta{};   // (a_m - a_{m-1}) / (a_{m+1} - a_m)
};

struct CascadeRatios {
    std::string label;
    std::vector<CrossoverPoint> points;
};

// The Henon cascade (1 - a x^2 + y, b x), b = -e^(-c), from a = 0 for `levels` flips; s from the measured ln det (= 2^m c).
[[nodiscard]] CascadeRatios henonCrossoverCascade(double c, std::size_t levels);

struct CrossoverCurve {
    std::vector<double> log2s, D;        // bin centres in log2 s and the mean ratio in each bin
    std::vector<std::size_t> counts;
    double spread{};                     // largest |delta - delta'| of points from different cascades within 0.02 in log2 s
    double log2sMid{std::numeric_limits<double>::quiet_NaN()};   // where D crosses (8.7211 + 4.6692) / 2
    double minimum{std::numeric_limits<double>::quiet_NaN()}, log2sAtMinimum{std::numeric_limits<double>::quiet_NaN()};
    // D at s (even in s): linear in log2 |s| between bins; 8.7211 below the first bin, 4.6692 beyond the last.
    [[nodiscard]] double evaluate(double s) const;
};

// D(s) from the points with minLevel <= m <= maxLevel, binned in log2 s (bins of binWidth).
[[nodiscard]] CrossoverCurve crossoverCurve(const std::vector<CascadeRatios>& cascades, double minLevel, double maxLevel,
                                            double binWidth);
// A curve from a stored table (log2 s, D), e.g. a crossover_curve result.
[[nodiscard]] CrossoverCurve crossoverCurveFromTable(const std::vector<double>& log2s, const std::vector<double>& D);

struct CorrectionRow {
    double m{}, s{}, delta{}, D{}, e{}, A{};
    double henon{std::numeric_limits<double>::quiet_NaN()};      // Henon ratio at the same (s_m, m)
    double residual{std::numeric_limits<double>::quiet_NaN()};   // delta - henon
};

// e_m and A_m of each point; with henonMaxLevel > 0 also the Henon reference for m <= henonMaxLevel (one Henon cascade
// per distinct c = s_m / 2^m).
[[nodiscard]] std::vector<CorrectionRow> crossoverCorrections(const CascadeRatios& run, const CrossoverCurve& curve,
                                                              std::size_t henonMaxLevel);

// Two laws for the leading correction, each fitted as one constant by least squares over the rows with m >= minLevel:
//   A law: e_m = A / prod_{k<=m} D(s_k);   K law: e_m = K D(s_m) (1 + D(s_m)) / prod_{k<=m} D(s_k).
// The K law follows from writing the flip gaps through the flip curve Xi of the renormalization path (w(s) =
// Xi(s) - Xi(2 s)/delta_c, D = delta_c w(s/2)/w(s)): the first-order shift of mu_{m-1} - mu_{m+1} carries the factor
// D (1 + D) (research note PROOFS-2026-12-19, Theorem X). Per row, A_m and K_m = A_m / (D (1 + D)) are reported as well.
struct CorrectionLawFit {
    double A{std::numeric_limits<double>::quiet_NaN()}, rmsA{std::numeric_limits<double>::quiet_NaN()};
    double K{std::numeric_limits<double>::quiet_NaN()}, rmsK{std::numeric_limits<double>::quiet_NaN()};
    std::size_t rows{};
};
[[nodiscard]] CorrectionLawFit fitCorrectionLaws(const std::vector<CorrectionRow>& rows, double minLevel);

// The area-preserving end of D: delta_c - D(s) = kappa s^2 - kappa4 s^4 fitted to the raw points with s <= sMax (D is even in
// s by time reversal: F and F^-1 flip together and s(F^-1) = -s(F)), and for comparison a fit with terms s and s^2, whose
// linear coefficient should vanish.
struct EvenFit {
    double kappa{}, kappa4{}, rms{};                 // even fit
    double linear{}, quadratic{}, rmsLinear{};       // fit with s and s^2
    std::size_t points{};
};
[[nodiscard]] EvenFit evenCrossoverFit(const std::vector<CascadeRatios>& cascades, double minLevel, double maxLevel, double sMax);

// D from a sampled flip curve Xi(sigma) (linear interpolation, sigma ascending): w(s) = Xi(s) - Xi(2 s)/delta_c and
// D(s) = delta_c w(s/2) / w(s), at the given s whose s/2 and 2 s lie in the table and where w(s) != 0 (others NaN).
[[nodiscard]] std::vector<double> crossoverFromFlipCurve(const std::vector<double>& sigma, const std::vector<double>& xi,
                                                         const std::vector<double>& s, double deltaC = kAreaPreservingDelta);

// Aitken's extrapolation of each triple of successive values: x2 - (x2 - x1)^2 / ((x2 - x1) - (x1 - x0)).
[[nodiscard]] std::vector<numerics::DoubleDouble> aitkenLimits(const std::vector<numerics::DoubleDouble>& values);

// The default exponent basis, 1/delta times: 1, 1/delta, l2, 1/delta^2, l2/delta, l2^2, l3, 1/delta^3, l2/delta^2, l3/delta,
// l2^2/delta; l2 and l3 are the leading nontrivial contracting eigenvalues of the period-doubling renormalization of even
// unimodal maps (operation renormalization_modes; Feigenbaum 1979, J. Stat. Phys. 21:669).
[[nodiscard]] std::vector<numerics::DoubleDouble> defaultScalingExponents(double l2 = -0.123652712, double l3 = -0.057307021);

struct ScalingDecomposition {
    numerics::DoubleDouble limit;                       // a_inf (the given one when fixed)
    std::vector<numerics::DoubleDouble> coefficients;   // c_j of mu_j^k
    std::vector<std::size_t> levels;                    // the k used (1-based)
};
// Solves a_k = a_inf + sum_{j < unknowns'} c_j mu_j^k at the `terms` deepest levels up to `top` (1-based, <= values.size());
// with a fixed limit all `terms` unknowns are coefficients.
[[nodiscard]] ScalingDecomposition scalingDecomposition(const std::vector<numerics::DoubleDouble>& values,
                                                        const std::vector<numerics::DoubleDouble>& exponents, std::size_t terms,
                                                        std::size_t top, const numerics::DoubleDouble* fixedLimit = nullptr);

struct LogPeriodicFit {
    double exponent{}, standardError{}, rms{}, intercept{};
    std::vector<double> harmonics;   // a_1, b_1, a_2, b_2, ...
    std::size_t points{};
};
// Least squares on the points with 0 < x <= xMax and y > 0; harmonics = 0 gives the plain power-law slope.
[[nodiscard]] LogPeriodicFit logPeriodicFit(const std::vector<double>& x, const std::vector<double>& y, double period,
                                            std::size_t harmonics, double xMax = std::numeric_limits<double>::infinity());

}  // namespace dynsyslab::core
