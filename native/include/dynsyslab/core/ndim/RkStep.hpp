#pragma once
// One step R_n of the period-doubling renormalization of 3-D Henon-like maps F(x, y, z) = (f1(x, y, z), x, f3(x, y, z)) in
// rigorous ball arithmetic (core/ndim/PolyBall.hpp): NDIM section 3.1 (Nam 2015, arXiv:1506.02223, with the critical-point
// normalization of de Carvalho, Lyubich & Martens 2005, J. Stat. Phys. 121:611, eq. (3.3); Lanford 1982, Bull. Amer. Math.
// Soc. 6:427, in the degenerate case f3 = 0, f1 = f(x)). The step is
//   1. the branch xi(u, y, z) of f1(xi, y, z) = u, validated by the Newton-Kantorovich (radii polynomial) test of van den Berg
//      & Lessard (2015, Notices Amer. Math. Soc. 62:1057), in the weighted l1 norm (a Banach algebra);
//   2. G = H F^2 H^-1:  d0 = f3(xi, y, z), a = f1(u, xi, d0), G3 = f3(u, xi, d0), G1 = f1(a, u, G3);
//   3. the base point (t, c) with c = G3(t, t, c), t the critical point of x -> G1(x, t, c); phi(x) = G3(x, t, c);
//   4. straightening z -> z - phi(y) and rescaling (X, Y, Z) -> (t + s X, t + s Y, s Z), s = G1(t, t, c) - t.
// The normalization (t, c, s) is found in floating point and then taken as the exact definition of the conjugacy: the output
// is an exact (enclosed) affine-and-shear conjugate of G, whose normalization defects f(0) - 1 and f'(0) are reported by
// `normalizationDefect` (about 1e-15). Nothing here assumes they vanish.
#include <dynsyslab/core/ndim/PolyBall.hpp>

namespace dynsyslab::core::ndim {

struct TriMap {
    PolyBall f1, f3;   // F = (f1, x, f3), both on one polydisc
};

struct StepNormalization { double t{}, c{}, sigma{}; };

struct StepReport {
    StepNormalization n;
    double branchY{}, branchZ{}, branchRadius{};   // Newton-Kantorovich data of the main branch
    double compositionErr{};                        // err of the two new components
};

struct StepResult { TriMap map; StepReport report; };

// The coefficients of F(x, y, z) = (1 - a x^2 + b1 y + c z + q x z, x, k z + d y + s x^2): the "coupled" family of NDIM 5.2.
struct FamilyCoefficients {
    Interval a, b1{0.2}, c{0.3}, q{0.2}, k{0.05}, d{0.5}, s{0.1};
};
TriMap familyMap(const FamilyCoefficients& p, const PolyDomain& d);

// Float evaluation of the polynomial parts (no rigour): value, or the derivative in variable dvar (0, 1 or 2), at a real point.
double evaluateFloat(const PolyBall& f, double x, double y, double z, int dvar = -1);
// t, c, sigma of the map F, in floating point (secant on the exact derivative of G1; fixed point of c -> G3(t, t, c)).
StepNormalization normalizationOf(const TriMap& F, double xiStart = 0.8);
// R F on the polydisc `out` (the inner maps must stay inside F's polydisc; otherwise std::domain_error).
StepResult renormalize(const TriMap& F, const PolyDomain& out, double xiStart = 0.8);
// f(0) - 1 and f'(0) of the new one-dimensional part at the normalization point (X, Y, Z) = (0, 0, 0): enclosures.
std::array<Interval, 2> normalizationDefect(const TriMap& F);

}  // namespace dynsyslab::core::ndim
