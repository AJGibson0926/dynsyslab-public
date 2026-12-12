// Private: the augmented flip system over a damping box, in first-order affine form in the damping offset (CertifiedFlipCurves).
//
// On a box beta = beta0 + s, s in S = [-w, w], with unknowns U = U0 + T s + y (y in Y), every quantity is carried as
// c + b s + r: c and b are (nearly thin) intervals, r an interval remainder. Products keep the s-dependence symbolic, so
// I - C(beta) DG(U, beta) cancels to first order in s when the preconditioner C(beta) = C0 + C1 s follows the curve. This is the
// first-order case of affine arithmetic (Comba & Stolfi 1993; de Figueiredo & Stolfi 2004) and of the parameter-dependent
// preconditioning used for validated continuation (van den Berg, Lessard & Mischaikow 2010; Kapela & Simo 2017).
#pragma once

#include <dynsyslab/core/CertifiedFlipCurves.hpp>

#include <array>
#include <vector>

namespace dynsyslab::core::flipaffine {

using numerics::Interval;

struct Aff {
    Interval c{0}, b{0}, r{0};
};

inline Aff constant(Interval c) { return {c, Interval(0), Interval(0)}; }
inline Aff operator+(const Aff& x, const Aff& y) { return {x.c + y.c, x.b + y.b, x.r + y.r}; }
inline Aff operator-(const Aff& x, const Aff& y) { return {x.c - y.c, x.b - y.b, x.r - y.r}; }
inline Aff operator*(Interval k, const Aff& x) { return {k * x.c, k * x.b, k * x.r}; }
inline Aff& operator+=(Aff& x, const Aff& y) { return x = x + y; }
inline Aff& operator-=(Aff& x, const Aff& y) { return x = x - y; }
// (c1 + b1 s + r1)(c2 + b2 s + r2), s in S, s^2 in [0, w^2].
inline Aff mul(const Aff& x, const Aff& y, Interval S) {
    const Interval S2 = Interval(0, (S.hi * S.hi) * (1 + 1e-15) + 1e-300);
    const Interval xs = x.c + x.b * S, ys = y.c + y.b * S;
    return {x.c * y.c, x.c * y.b + x.b * y.c, x.b * y.b * S2 + xs * y.r + x.r * ys + x.r * y.r};
}
inline Interval eval(const Aff& x, Interval S) { return x.c + x.b * S + x.r; }

using AMat2 = std::array<Aff, 4>;   // row-major

// The system over the box: value G (n) and derivative DG (n x n, unknowns only), each affine in s; the curve is U0 + T s.
struct AffineSystem {
    std::size_t n{};
    std::vector<Aff> value, derivative;
};

// Points u0 (the orbit at beta0), amplitude a0, tangent T (n), remainder box Y (n), S = [-w, w]. The derivative is enclosed
// for every (U, beta) with U in U0 + T s + Y; the value only on the curve U0 + T s (the Krawczyk predictor).
[[nodiscard]] AffineSystem encloseAffine(const FlipCurveSettings& settings, const FlipPoint& centre, double beta0, Interval S,
                                         const std::vector<double>& T, const std::vector<Interval>& Y);

}  // namespace dynsyslab::core::flipaffine
