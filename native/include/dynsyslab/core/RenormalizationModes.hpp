#pragma once
// The period-doubling renormalization operator on even unimodal maps normalized by g(0) = 1,
//   (R g)(x) = alpha g(g(x / alpha)),  alpha = 1 / g(1),
// its fixed point g* (the Cvitanovic-Feigenbaum function) and the spectrum of its linearization DR at g*.
//  - g = 1 + sum_j c_j phi_j with phi_j(x) = T_j(2x^2 - 1) - T_j(-1), j = 1..N-1 (Chebyshev polynomials in x^2; every
//    phi_j vanishes at 0, so the normalization is built in). The fixed-point equation is collocated at the N-1 Chebyshev
//    nodes of t = 2x^2 - 1 and solved by Newton's method (Feigenbaum 1979, J. Stat. Phys. 21:669; Lanford 1982,
//    Bull. AMS 6:427, used a polynomial expansion in x^2 the same way).
//  - DR h(x) = alpha h(g(y)) + alpha g'(g(y)) h(y) + alpha^2 h(1) [g'(g(y)) g'(y) y - g(g(y))], y = x / alpha, on functions
//    with h(0) = 0 (the variation of alpha = 1/g(1) is the last term). Its eigenvalues are delta = 4.6692... (the one
//    unstable direction; Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Lanford 1980, Commun. Math. Phys.
//    76:211), the "coordinate change" eigenvalues alpha^(-2m), m >= 1, whose eigenvectors are the infinitesimal
//    conjugacies u_m = g' x^(2m+1) - g^(2m+1) - (x g' - g) (they move no conjugacy invariant: no flip or merge), and the
//    nontrivial irrelevant eigenvalues, which set the rate at which conjugacy invariants of a family converge
//    (Christiansen, Cvitanovic & Rugh 1990, J. Phys. A 23:L713, computed this spectrum from cycles).
#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct EvenFixedPoint {
    std::vector<double> coefficients;   // c_1 .. c_{N-1}
    double alpha{};                     // 1 / g*(1), about -2.5029
    double residual{};                  // max collocation residual
    std::size_t iterations{};
    [[nodiscard]] double value(double x) const;
    [[nodiscard]] double derivative(double x) const;
};

// Newton's method from Feigenbaum's polynomial approximation; terms = N (coefficients N-1), 8..120.
[[nodiscard]] EvenFixedPoint evenFixedPoint(std::size_t terms = 40);

struct RenormalizationMode {
    double eigenvalue{};
    std::string kind;                   // "unstable", "coordinate_change" or "nontrivial"
    int coordinateOrder{};              // m when kind is coordinate_change (eigenvalue alpha^(-2m))
    double coordinateResidual{};        // relative distance of the eigenvector from span{u_1 .. u_8}
    std::vector<double> right, left;    // in the basis phi_j; right sampled max-norm 1 with h(1) >= 0, left . right = 1
};

struct RenormalizationModes {
    EvenFixedPoint fixedPoint;
    std::vector<std::complex<double>> eigenvalues;   // all, by decreasing modulus
    std::vector<RenormalizationMode> modes;          // the leading real eigenvalues
    std::vector<double> nodes;                       // collocation nodes x_i in (0, 1)
    std::vector<double> basis;                       // phi_j(x_i), row-major (node, j)
};

// High-degree binary64 collocation is sensitive for the smaller eigenvalues.
inline constexpr std::size_t kDefaultRenormalizationModeTerms = 16;
[[nodiscard]] RenormalizationModes renormalizationModes(std::size_t terms = kDefaultRenormalizationModeTerms,
                                                       std::size_t modes = 8);

// Coordinates of g - g* along the modes (w_j . coefficients of g - g*), from samples g(x_i) at spectrum.nodes.
[[nodiscard]] std::vector<double> modeCoordinates(const RenormalizationModes& spectrum, const std::vector<double>& samples);

}  // namespace dynsyslab::core
