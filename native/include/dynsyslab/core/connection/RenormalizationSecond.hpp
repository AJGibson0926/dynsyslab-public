#pragma once
// The second derivative of planar renormalization along a fixed vector: D^2 R(phi)[v, h], the derivative of
// phi -> DR(phi) v in the direction h, in rigorous ball arithmetic over a ball of maps (core/connection/
// PlanarRenormalization.hpp; docs/architecture/GLOBAL_CONNECTION.md, "The centred enclosure of DR").
//
// Why. Over a ball B(phi0, r) the column enclosure of DR has errors of about 2.5e5 r: first-order ball arithmetic adds
// the widths of t, sigma, the inner maps and the normalization solve as if their worst cases aligned. The true change of
// DR v is D^2 R[v, phi - phi0], of size 250 r. With the mean value theorem in the weighted l1 space,
//
//     || DR(phi*) v - DR(phi0) v || <= ||phi* - phi0|| sup_{phi in B, ||h|| <= 1} || D^2 R(phi)[v, h] ||,
//
// and the supremum over the unit ball of l1 is a maximum over the scaled monomials (its extreme points) and the tail
// (all h without terms of degree <= N). DR(phi0) v is computed at the thin centre, where only rounding enters. This is the
// centred (mean value) form of interval analysis (Moore, Kearfott & Cloud, Introduction to Interval Analysis, SIAM 2009,
// sec. 6.4) lifted to the operator, the second-derivative bound "Z2" of the radii polynomial approach (van den Berg &
// Lessard 2015, Notices Amer. Math. Soc. 62:1057), and the way Koch, Schenkel & Wittwer bound derivatives of
// renormalization over balls (1996, SIAM Rev. 38:565, sec. 3).
//
// The formula. Write a1, a2 = phi_x, phi_y at (xi, y), b1, b2 at (u, xi), c1, c2 at (x1, u), inv = 1 / a1 and
// is = 1 / sigma. DR(phi) v = P + t' A + s' B with
//   A = is (c1 (b1 + b2 xiA) + c2 - 1),  xiA = inv (1 - a2),
//   B = is (c1 (b1 X + b2 xiB) + c2 X - R phi),  xiB = inv (X - a2 Y),
//   P = is (v(x1, u) + c1 (v(u, xi) + b2 xiP)),  xiP = -inv v(xi, y),
// and (t', s') chosen so that the result and its X-derivative vanish at (0, 0). Differentiating every piece in the
// direction h (with t_h, s_h the normalization derivatives of h and u_h = t_h + s_h X, y_h = t_h + s_h Y) gives
// Q = P_h + t' A_h + s' B_h, and D^2 R[v, h] = Q + tau A + varsigma B with (tau, varsigma) fixed by the same two
// conditions on Q: the normalization projection is the same for both orders of derivative.
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>

namespace dynsyslab::core::connection {

class RenormalizationSecondDerivative {
public:
    // phi: the ball of maps (or a thin map); r: its rigorous renormalization; v: the fixed vector (on phi's bidisc).
    RenormalizationSecondDerivative(const BiBall& phi, const Renormalized& r, const BiBall& v);
    [[nodiscard]] const BiBall& first() const { return first_; }   // DR(phi) v
    // D^2 R(phi)[v, m] for the monomial m = (x - cx)^i (y - cy)^j of phi's bidisc.
    [[nodiscard]] BiBall applyMonomial(int i, int j) const;
    // A ball holding D^2 R(phi)[v, h] for every h with ||h|| <= 1 and no terms of total degree <= N.
    [[nodiscard]] BiBall applyTail(int N) const;
    // sup over ||h|| <= 1 of ||D^2 R(phi)[v, h]||: the largest over the scaled monomials of degree <= N and the tail.
    [[nodiscard]] double bound(int N) const;
    // A ball holding D^2 R(phi)[v, h] for every h with ||h|| <= 1 (h o q and its partials as pure error balls).
    [[nodiscard]] BiBall applyGeneric() const;

private:
    struct Direction {   // h at the three inner pairs, its partial derivatives there, t_h, s_h and DR(phi) h
        BiBall h1, h2, h3, hx1, hy1, hx2, hy2, hx3, hy3, Rh;
        Interval th{0}, sh{0};
    };
    [[nodiscard]] BiBall second(const Direction& d) const;
    [[nodiscard]] const BiBall& power(int which, int k) const;
    BiBall phi_, v_;
    Renormalized r_;
    RenormalizationDerivative D_;
    BiBall X_, Y_, one_;
    BiBall a2_, b1_, b2_, c1_, c2_, inv_, inv2_, pxx_[3], pxy_[3], pyy_[3];
    BiBall xiA_, xiB_, x1A_, x1B_, GA_, GB_, A_, B_, oneMinusA2_, xMinusA2Y_;
    BiBall vq_[3], vx_[3], vy_[3], xiP_, x1P_, Pin_;
    Interval is_{1}, tp_{0}, sp_{0}, det_{1}, A0_{0}, A1_{0}, B0_{0}, B1_{0};
    BiBall first_;
    double theta_{1};
    mutable std::vector<BiBall> pow_[6];   // powers of xi - cx, y - cy, u - cx, xi - cy, x1 - cx, u - cy
};

// A bound on the bilinear norm sup ||D^2 R(phi)[g, h]|| over ||g||, ||h|| <= 1 and every phi of the ball phiBall (r its
// rigorous renormalization): the second derivative with both arguments as pure error balls. With it every column of
// DR(phi*) lies within radius * bound of the column of DR(phi0) computed at the thin centre.
double bilinearBound(const BiBall& phiBall, const Renormalized& r);

// An enclosure of DR(phi*) v for every phi* in B(phi0, radius), in the centred form: DR(phi0) v at the thin centre,
// widened by radius times sup ||D^2 R[v, h]|| over the ball and ||h|| <= 1. bound (optional): that supremum.
BiBall centredImage(const BiBall& phi0, const PlanarSettings& s, double radius, const BiBall& v, double tGuess = 0,
                    double* bound = nullptr);

}  // namespace dynsyslab::core::connection
