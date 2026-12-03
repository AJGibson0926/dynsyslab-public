#pragma once

// Shape modes of a stationary, encapsulated (coated) bubble: the Liu model.
//
// Physics: Liu, Sugiyama, Takagi & Matsumoto (2012), J. Fluid Mech. 691:315-340 (sec. 2-3); Liu & Wang (2016),
// Phys. Fluids 28:062102 (eqs. 2.8-2.13); Liu, Calvisi & Wang (2018), J. Acoust. Soc. Am. 144:2189 (without
// translation). Viscous shape modes: Prosperetti (1977), Q. Appl. Math. 34:339-352. Neo-Hookean membrane with
// membrane viscosity and Love bending. Re-derived in research/bubble-shape-derivation (DERIVATION.md): the normal and
// tangential balances carry two prestress terms the papers drop, k(k+1) tau0 a / R^2 and (k+1) tau0 a / R^2 with
// tau0 = Gs (1 - R0^6/R^6) + 2 mu_s Rdot / R (both zero at rest).
//
// Reduction to a finite ODE: no slip gives R^(k-1) I = V exactly, V = bdot - Rdot b/R + (adot + 2 a Rdot/R)/(k+1),
// where I is the vorticity moment int_R^inf s^-k T ds; the moment J is dropped (Liu et al. 2012 eq. 3.2). The surface
// vorticity is closed by the boundary-layer response T(R) = R (c1 V + c2 dV/dt), the linearization at s = i omega_k
// of the exact at-rest response g(s) = q k_k(qR)/k_{k-1}(qR) ~ sqrt(s/nu) + k/R, q = sqrt(s/nu) (k_n the modified
// spherical Bessel function): c1 = sqrt(omega_k / 2nu) + k/R, c2 = 1/sqrt(2 nu omega_k), omega_k the exact at-rest
// frequency of mode k. Liu et al.'s real layer thickness chi corresponds to c1 = 1/chi, c2 = 0; the c2 term (an added
// mass on the tangential motion) is what makes the at-rest frequencies and damping agree with the full vorticity
// equation to a few percent (DERIVATION.md sec. 5-7).
//
// Units: SI throughout this header; SystemsLiu.cpp scales to the dimensionless state.

#include <array>
#include <complex>
#include <vector>

namespace dynsyslab::core::detail::liu {

struct Parameters {
    double density{1000.0}, viscosity{1.0e-3}, surfaceTension{0.0}, vaporPressure{0.0}, kappa{1.4};
    double radius0{10.0e-6}, ambientPressure{101325.0};
    double shearModulus{0.5}, bendingModulus{1.0e-13}, shellViscosity{1.0e-8}, bendingRatio{0.5};
};

// Gas pressure at equilibrium (balanced at R0: the membrane is unstressed there).
double gasPressure0(const Parameters& p);

// Rdd from the coated Rayleigh-Plesset equation (Liu & Wang 2016 eq. 2.9), far-field pressure p0 + control.
double radialAcceleration(const Parameters& p, double radius, double velocity, double controlPressure);

// Radial linearization at R0: Rdd = -omega0^2 (R - R0) - damping Rdot.
struct RadialLinear { double omega0Squared{}, damping{}; };
RadialLinear radialLinearization(const Parameters& p);

// Boundary-layer closure coefficients for mode k (see the header comment).
struct Closure { double c1{}, c2{}; };
Closure closure(const Parameters& p, int k, double modeFrequency, double radius);

// Shape-mode accelerations (add, bdd) of mode k from the corrected balances and the closure.
struct ShapeState { double a{}, ad{}, b{}, bd{}; };
std::array<double, 2> shapeAcceleration(const Parameters& p, int k, double modeFrequency,
    double radius, double velocity, double acceleration, const ShapeState& s);

// Exact at-rest eigenvalue of mode k (full vorticity equation, no boundary layer): the root near `guess` of the
// determinant of the normal / tangential / no-slip system with T = B q r k_k(qr), I = B R^(1-k) k_{k-1}(qR).
std::complex<double> exactShapeEigenvalue(const Parameters& p, int k, std::complex<double> guess);

// Undamped shape frequency (inviscid membrane limit): Liu et al. 2012 eq. 3.18 / Liu & Wang 2016 eq. 2.27b.
double undampedShapeFrequency(const Parameters& p, int k);

// The four eigenvalues of mode k in the model, linearized at the equilibrium (R = R0, all shapes zero): roots of
// the quartic det [N(s) T(s)] of the at-rest normal and tangential balances with the closure.
std::vector<std::complex<double>> modelShapeEigenvalues(const Parameters& p, int k, double modeFrequency);

}  // namespace dynsyslab::core::detail::liu
