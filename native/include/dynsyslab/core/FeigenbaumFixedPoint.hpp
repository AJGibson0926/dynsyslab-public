#pragma once
// The period-doubling renormalization fixed point g* of unimodal maps and the spectrum of the renormalization operator
// there (non-rigorous double-precision numerics).
//
//  - Operator: T g(x) = g(g(l x)) / l with l = g(1). A fixed point is the Feigenbaum-Cvitanovic function, normalized
//    g(0) = 1, with alpha = -1/g(1) = 2.5029... (Feigenbaum 1979, J. Stat. Phys. 21:669; Collet, Eckmann & Lanford 1980,
//    Commun. Math. Phys. 76:211; Lanford 1982, Bull. AMS 6:427, computer-assisted proof of existence and hyperbolicity).
//  - Discretization: g is an even Chebyshev series in t = 2x^2 - 1 on [-1, 1]; T is applied by collocation at Chebyshev
//    nodes (Briggs 1991, Math. Comp. 57:435, and Breden, Gonzalez & Mireles James 2024, arXiv 2409.20457, use the same
//    fixed-point equation). Newton's method on a - T(a) = 0 gives g*; the finite-difference Jacobian of T gives DT(g*).
//  - Spectrum: on even maps with g(0) = 1, DT(g*) has one expanding eigenvalue, delta = 4.6692..., the rest contracting
//    (Lanford 1982). Conjugating by x -> x + e x^k contributes the eigenvalue l^{k-1} = (-1/alpha)^{k-1}: on even maps the
//    odd k >= 3 give alpha^{-2}, alpha^{-4}, ...; without symmetry every k does, among them -alpha (moving the critical
//    point) and -1/alpha (the quadratic coordinate change). Without the normalization g(0) = 1 the scale adds alpha^2.
//    These modes change coordinates, not dynamics. Varin (2012, arXiv 1202.4672) reports a three-dimensional unstable
//    space for maps without symmetry.
// Everything here is evidence for the bridge to a renormalization proof, not a proof.
#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct FeigenbaumFixedPoint {
    std::vector<double> coefficients;   // a_k: g*(x) = sum_k a_k T_k(2x^2 - 1), k = 0..N
    double alpha{};                     // -1 / g*(1)
    double delta{};                     // the expanding eigenvalue of DT(g*) on even maps
    std::vector<std::complex<double>> spectrum;   // eigenvalues of DT(g*) on even maps with g(0) = 1, by decreasing modulus
    std::vector<double> rightUnstable;  // right eigenvector of delta (Chebyshev coefficients), unit length
    std::vector<double> leftUnstable;   // left eigenvector of delta, scaled so that left . right = 1
    double fixedPoint{};                // x* in (0, 1) with g*(x*) = x*
    double multiplier{};                // g*'(x*): the limit of the unstable multipliers of period-2^k orbits at the accumulation
    double residual{};                  // max |a - T(a)| at the solution
    std::size_t iterations{};
};

// Chebyshev order N (N + 1 coefficients); N = 24 resolves g* to about 1e-14.
[[nodiscard]] FeigenbaumFixedPoint feigenbaumFixedPoint(std::size_t order = 24);

// g*(x) and g*'(x) from the even Chebyshev coefficients.
[[nodiscard]] double evaluateEvenChebyshev(const std::vector<double>& coefficients, double x);
[[nodiscard]] double derivativeEvenChebyshev(const std::vector<double>& coefficients, double x);

// Even Chebyshev coefficients (order N) of a function given by its values at the N + 1 nodes evenChebyshevNodes(N).
[[nodiscard]] std::vector<double> evenChebyshevNodes(std::size_t order);   // x_j in (0, 1)
[[nodiscard]] std::vector<double> evenChebyshevCoefficients(const std::vector<double>& valuesAtNodes);

// Eigenvalues of DT(g*) on maps without symmetry (no normalization): g a Chebyshev series in x of the given order, by
// decreasing modulus. Expect alpha^2 (scale of g(0)), delta, -alpha, -1/alpha, alpha^{-2}, ... besides the even spectrum.
[[nodiscard]] std::vector<std::complex<double>> renormalizationSpectrumWithoutSymmetry(const FeigenbaumFixedPoint& fixed,
                                                                                       std::size_t order = 40);

}  // namespace dynsyslab::core
