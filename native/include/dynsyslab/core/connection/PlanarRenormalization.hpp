#pragma once
// Period-doubling renormalization of Hénon-like maps F(x, y) = (phi(x, y), x), that is of second-order recurrences
// x_{n+1} = phi(x_n, x_{n-1}), with Jacobian det DF = -phi_y of any size (area-preserving to degenerate), in rigorous
// bivariate ball arithmetic (core/connection/BiBall.hpp).
//
// The operator is the one of de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611, eq. (3.3)) and of Chapter Q of
// docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md, without their small-Jacobian assumption:
//   1. branch: xi(u, y) solves phi(xi, y) = u (the intermediate point x_{-1} of x_{-2} = y, x_0 = u);
//   2. straightened square: G(u, y) = phi(phi(u, xi), u) (the even-time recurrence x_2 = G(x_0, x_{-2}));
//   3. rescaling: (R phi)(X, Y) = (G(t + s X, t + s Y) - t) / s;
//   4. normalization: f(X) = (R phi)(X, 0) has f(0) = 1 and f'(0) = 0, so t solves G_u(t, t) = 0 and s = G(t, t) - t.
// On degenerate maps phi = g(x) this is Lanford's operator f(f(s x)) / s (Lanford 1982, Bull. Amer. Math. Soc. 6:427). On
// area-preserving reversible maps it is the operator of Eckmann, Koch & Wittwer (1984, Mem. Amer. Math. Soc. 47 no. 289)
// written for positions instead of generating functions (Gaidashev & Johnson 2015, arXiv:1412.5900, eqs. (9)-(11)): the
// recurrence of the even-time positions, rescaled by lambda. The normalization point (0, 0) need not be the centre of the
// zoom; translates of a fixed point are fixed points of the operator normalized at a different point, so the normalization
// only selects a representative of the affine conjugacy class.
#include <dynsyslab/core/connection/BiBall.hpp>

#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core::connection {

struct PlanarSettings {
    Bidisc domain{0, 0, 1.6, 1.6};   // the bidisc of phi and of R(phi)
    int degree{20};                   // total degree of R(phi)
    double xiStart{0.5};              // the branch: starting value of xi at the normalization point
    double normRadius{0.08};          // the small bidisc (alpha, tau) of the normalization solve
    int normDegree{30};   // 18 left the enclosure of t, sigma 135 times wider (its truncation set the floor of Y)
};

struct Normalization {
    Interval t{0}, sigma{1};
    double xiCentre{0};   // xi(t, t), for the start of the branch on the big domain
};

struct Renormalized {
    BiBall phi;                 // R(phi)
    Normalization n;
    BiBall u, y, xi, x1, G;     // inner maps on the output bidisc: u = t + s X, y = t + s Y, xi, x1 = phi(u, xi), G
    double xiY{0}, xiZ{0}, xiR{0};   // the Newton-Kantorovich data of the branch (rigorous mode)
};

// t and s for phi (rigorous: an interval Newton enclosure valid for every function in the ball phi).
Normalization normalization(const BiBall& phi, const PlanarSettings& s, bool rigorous, double tGuess = 0);
// R(phi). Rigorous: an enclosure of R(f) for every f in the ball phi. Float: the polynomial computation only.
Renormalized renormalize(const BiBall& phi, const PlanarSettings& s, bool rigorous, double tGuess = 0);
// R(phi) with a given normalization (t, s enclosing those of every function in the ball phi).
Renormalized renormalizeWith(const BiBall& phi, const PlanarSettings& s, const Normalization& n, bool rigorous);
// R over the ball B(phi0, r) with a sharp normalization: t and s of phi0 enclosed tightly, widened by r times bounds on
// |t'| and |s'| over the ball (mean value theorem; the bounds from RenormalizationDerivative on a first, cruder pass).
Renormalized renormalizeBall(const BiBall& phi0, double r, const PlanarSettings& s, double tGuess = 0);

// DR(phi) h, with the derivative of the normalization included. Built once per phi from a rigorous (or float) Renormalized;
// apply() is linear in h. The derivative is
//   xi' = (u' - h(xi, y) - phi_y(xi, y) y') / phi_x(xi, y),  x1' = h(u, xi) + phi_x(u, xi) u' + phi_y(u, xi) xi',
//   G' = h(x1, u) + phi_x(x1, u) x1' + phi_y(x1, u) u',  (R phi)' = (G' - t') / s - (G - t) s' / s^2,
// with u' = t' + s' X, y' = t' + s' Y, and (t', s') fixed by (R phi)'(0, 0) = 0 = d/dX (R phi)'(0, 0).
class RenormalizationDerivative {
public:
    RenormalizationDerivative(const BiBall& phi, const Renormalized& r, bool rigorous = true);   // false: float data, no bidisc checks
    [[nodiscard]] BiBall apply(const BiBall& h) const;
    // A bound for DR(phi) h over every h with ||h|| <= 1 and no terms of total degree <= N (the h-compositions are bounded
    // by theta^(N+1), theta the largest ratio ||q - c|| / r of the inner maps).
    // tp, sp (optional): the normalization derivatives t', s' of the same h.
    [[nodiscard]] BiBall applyTail(int N, Interval* tp = nullptr, Interval* sp = nullptr) const;
    // DR(phi) applied to the monomial (x - cx)^i (y - cy)^j of phi's bidisc, from cached powers of the inner maps.
    [[nodiscard]] BiBall applyMonomial(int i, int j, Interval* tp = nullptr, Interval* sp = nullptr) const;
    // Error radii of the cached pieces and of the column of the monomial (i, j), stage by stage (diagnostics).
    [[nodiscard]] std::string errorReport(int i, int j) const;
    [[nodiscard]] double theta() const { return theta_; }
    // The six ratios ||q - c|| / r of the inner maps (xi, y), (u, xi), (x1, u) in phi's bidisc.
    [[nodiscard]] std::vector<double> ratios() const;
    // Bounds on |t'| and |s'| over all h with ||h|| <= 1 (and all phi in the ball the object was built on).
    [[nodiscard]] std::pair<double, double> normalizationBounds() const;
    // ||dR/dt|| and ||dR/ds|| at fixed phi (the rescaling's parameters), over the ball and the normalization box.
    [[nodiscard]] std::pair<double, double> parameterNorms() const { return {A_.norm(), B_.norm()}; }

private:
    [[nodiscard]] BiBall finish(const BiBall& hXiY, const BiBall& hUXi, const BiBall& hX1U, Interval* tp = nullptr, Interval* sp = nullptr) const;
    BiBall phi_;
    Renormalized r_;
    BiBall inv_, fyXiY_, fxUXi_, fyUXi_, fxX1U_, fyX1U_, A_, B_, X_, Y_;
    double theta_{1};
    mutable std::vector<BiBall> pow_[6];   // powers of xi - cx, y - cy, u - cx, xi - cy, x1 - cx, u - cy
    [[nodiscard]] const BiBall& power(int which, int k) const;
};

}  // namespace dynsyslab::core::connection
