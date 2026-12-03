#pragma once
// Principal Koopman eigenfunctions of a vector field at an equilibrium, as power series. psi is the
// solution of grad(psi) . f = lambda psi with psi = w . (x - x*) + higher order, w a left eigenvector
// of the Jacobian (w A = lambda w). Order by order in x - x* the equation is linear in the
// coefficients and has one solution unless a sum of the eigenvalues equals lambda (a resonance).
//
// The series is exact but local: it is the Taylor series of psi at x* and converges only up to the
// nearest (complex) singularity of psi, in general a small part of the basin of attraction. The flow
// extends it to the basin: psi(x) = exp(-lambda t) psi(phi_t(x)) (PrincipalEigenfunctions.hpp).
//
// Poincare 1879 (the linearizing series); Mezic 2020, J. Nonlinear Sci. 30:2091-2145 (principal
// eigenfunctions); Kvalheim and Revzen 2021, Physica D 425:132959 (existence and uniqueness of smooth
// ones on an attracting equilibrium's basin).
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/FunctionExpansion.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::core {

// Newton's method for f(x) = 0 from `guess` with the symbolic Jacobian.
[[nodiscard]] std::vector<double> equilibriumNear(const std::vector<AnalyticExpression>& field, std::vector<double> guess);

// The eigenvalues of the Jacobian at an equilibrium with their left eigenvectors.
struct LinearModes {
    std::vector<std::complex<double>> eigenvalues;  // by decreasing real part, a conjugate pair's upper member first
    std::vector<std::complex<double>> gradients;    // mode x state: w, its last nonzero component equal to 1
};
[[nodiscard]] LinearModes linearModes(const std::vector<AnalyticExpression>& field, const std::vector<double>& equilibrium);

// One series per mode, to total degree `order` (monomials of x - x*, exact gradients), on the physical
// state. Any scale and choice of modes: `modes.gradients` must be left eigenvectors. Throws when the
// point is not an equilibrium, a gradient is not a left eigenvector, a mode is resonant at an order up
// to `order`, or the field has a function without a power series there.
[[nodiscard]] FunctionExpansion principalSeries(const std::vector<AnalyticExpression>& field,
                                                const std::vector<double>& equilibrium, const LinearModes& modes,
                                                std::size_t order);

// The same eigenfunctions of a planar oscillation (the modes of one complex pair), resummed (not continued past the series'
// disc): exp(h(E)) P(q) with P a
// polynomial of degree `order` in coordinates q(x) (zero at x* up to a constant), E = q_1^2 + q_2^2 and h(E) a
// polynomial, both from the power series. h is the average over the angle of ln(psi / linear part): it carries how
// the phase and size of psi wind with amplitude when frequency and damping depend on it. That winding makes the terms of
// psi's own series large, not psi singular; taking it out, the same number of terms reaches much further (the averaged
// equations: Sanders, Verhulst and Murdock, Averaging Methods in Nonlinear Dynamical Systems, Springer 2007). Best when E is
// (near) the energy above the equilibrium. Exact gradients; the twist exp(h) is on the domain (twist_re, twist_im).
[[nodiscard]] FunctionExpansion principalContinuation(const std::vector<AnalyticExpression>& field,
                                                      const std::vector<double>& equilibrium, const LinearModes& modes,
                                                      const std::vector<AnalyticExpression>& coordinates, std::size_t order);

// How well a series stands for its function at x: the size of its two highest-degree parts relative to
// its value. Small well inside the region of convergence, large outside it.
[[nodiscard]] double seriesTail(const FunctionExpansion& series, std::size_t output, const double* x);

}  // namespace dynsyslab::core
