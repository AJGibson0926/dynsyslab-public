#pragma once
// The period-doubling operator in the coordinates of the certificates. An even map f(x) = psi(x^2) with psi(0) = 1 is
// written psi(z) = 1 + z phi(z), and phi is expanded about z = c on the disk |z - c| <= rho (variable w = z - c). With
// s = psi(1), R f(x) = f(f(s x)) / s becomes
//     (R psi)(z) = psi( psi(s^2 z)^2 ) / s,     Phi(phi) = ((R psi) - 1) / z,
// and R psi(0) = 1 holds exactly, so the division by z is exact (Lanford 1982, Bull. Amer. Math. Soc. 6:427, uses the same
// variable z = x^2). The disk c = 0.7, rho = 1.5 contains [0, 1] and is mapped well inside itself by both compositions.
// With power p (default 2) the variable is z = |x|^p and the map f(x) = psi(|x|^p): (R psi)(z) = psi(psi(s^p z)^p) / s. For
// even p this is the class of maps phi(x^p) of critical order p, which R preserves (Epstein 1981, Commun. Math. Phys.
// 81:437); core/criticality/CriticalityLadder.hpp certifies g_4 and g_6 in it.
#include "BallAlgebra.hpp"

namespace dynsyslab::core::certify {

struct Coordinates { double c{0.7}; int power{2}; };

// Norms met while applying Phi, for the derivative bounds of the certificates.
struct PhiNorms { double s{}, inverseS{}, inner{}, h{}, a{}, rpsi{}, dpsiInner{}, dpsiH{}; };

// psi = 1 + z phi as an element (coefficient length grows by one).
template <class M> ElementT<M> psiOf(const AlgebraT<M>& A, const ElementT<M>& phi, const Coordinates& k) {
    using Interval = IntervalT<M>;
    using Element = ElementT<M>;
    using Ball = BallT<M>;
    Element z(phi.L);
    z.c[0] = Ball(2); z.c[0].a[0] = Interval(k.c); z.c[0].a[1] = Interval(1);
    return A.add(A.constant(phi.L, Interval(1)), A.mul(z, phi));
}

template <class M> ElementT<M> phiMap(const AlgebraT<M>& A, const ElementT<M>& phi, const Coordinates& k, PhiNorms* norms = nullptr) {
    using Interval = IntervalT<M>;
    using Element = ElementT<M>;
    using Ball = BallT<M>;
    const Layout* L = phi.L;
    const Element psi = psiOf(A, phi, k);
    const Element s = A.evalAt(psi, Interval(1 - k.c));
    Element s2 = s;
    for (int i = 1; i < k.power; ++i) s2 = A.mul(s2, s);                          // s^p
    Element z(L);
    z.c[0] = Ball(2); z.c[0].a[0] = Interval(k.c); z.c[0].a[1] = Interval(1);
    const Element inner = A.sub(A.mul(s2, z), A.constant(L, Interval(k.c)));   // s^2 z - c, as a value of w
    const Element a = A.compose(psi, inner);
    Element ap = a;
    for (int i = 1; i < k.power; ++i) ap = A.mul(ap, a);                          // a^p
    const Element h = A.sub(ap, A.constant(L, Interval(k.c)));
    const Element is = A.inverse(s);
    const Element rpsi = A.mul(A.compose(psi, h), is);
    if (norms) {
        const auto full = [&](const Element& x) { double t = 0; for (std::size_t n = 0; n < L->parts.size(); ++n) t = addUp(t, A.partNorm(x, n)); return t; };
        norms->s = full(s); norms->inverseS = full(is); norms->inner = full(inner); norms->h = full(h); norms->a = full(a); norms->rpsi = full(rpsi);
        norms->dpsiInner = full(A.compose(psi, inner, true));
        norms->dpsiH = full(A.compose(psi, h, true));
    }
    return A.divideByRoot(A.sub(rpsi, A.constant(L, Interval(1))), k.c);
}

// Bound on ||DPhi(phi) eta|| / ||eta|| from the norms above (all evaluated over the set of phi considered):
//   ds = zeta(1), d(inner) = p s^(p-1) ds z, da = zeta o inner + psi' o inner d(inner), dh = p a^(p-1) da,
//   d(R psi) = (zeta o h + psi' o h dh)/s - R psi ds/s,  with zeta = z eta, ||zeta|| <= (c + rho) ||eta||.
// With `geometric` > 0 the bound is for eta = w^k / rho^k (k = geometric): zeta o q then has norm (c + r)(r/rho)^k.
inline double derivativeBound(const PhiNorms& n, const Coordinates& k, double rho, int geometric = 0) {
    const double zeta = up(k.c + rho);
    double atOne = zeta, atInner = zeta, atH = zeta;
    if (geometric > 0) {
        atOne = 1; atInner = up(k.c + n.inner); atH = up(k.c + n.h);
        for (int i = 0; i < geometric; ++i) {
            atOne = mulUp(atOne, up(std::abs(1 - k.c) / rho));
            atInner = mulUp(atInner, up(n.inner / rho));
            atH = mulUp(atH, up(n.h / rho));
        }
        atOne = mulUp(atOne, 1.0);
    }
    const double ds = atOne;
    double sp = 1, ap = 1;   // ||s||^(p-1), ||a||^(p-1) bound ||s^(p-1)||, ||a^(p-1)|| (Banach algebra)
    for (int i = 1; i < k.power; ++i) { sp = mulUp(sp, n.s); ap = mulUp(ap, n.a); }
    const double dinner = mulUp(mulUp(double(k.power), sp), mulUp(ds, up(k.c + rho)));
    const double da = addUp(atInner, mulUp(n.dpsiInner, dinner));
    const double dh = mulUp(mulUp(double(k.power), ap), da);
    const double drpsi = addUp(mulUp(n.inverseS, addUp(atH, mulUp(n.dpsiH, dh))), mulUp(mulUp(n.rpsi, n.inverseS), ds));
    return up(drpsi / numerics::roundDown(rho - k.c));
}

}  // namespace dynsyslab::core::certify
