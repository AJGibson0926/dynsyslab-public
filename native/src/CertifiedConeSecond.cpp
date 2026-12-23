// The second derivative D^2R(f)[k, h] of the period-doubling operator R f(x) = f(f(s x)) / s, s = f(1), enclosed for every
// f of a ball, for the mean-value form of the cone certificate of hypothesis H1 (CertifiedCone.cpp, PLANAR_QUANTITATIVE.md
// section Q.7). Differentiating
//     DR(f) h = [h(y) + f'(y) (h(s x) + f'(s x) x h(1))] / s - R f h(1) / s,   y = f(s x),
// along k is forward-mode differentiation (a first-order jet) of every intermediate quantity: s' = k(1), q' = 2 s s' z,
// y' = k(s x) + f'(s x) x s', and so on, each composition F(Q) giving F'(Q) = K(Q) + F'(Q) Q' with K the tangent of F. The
// enclosures are those of Lanford (1982, Bull. Amer. Math. Soc. 6:427) and Koch, Schenkel & Wittwer (1996, SIAM Rev.
// 38:565) on the pair algebra of certify/PairSeries.hpp; derivatives of error balls are bounded by the Cauchy estimate.
// The mean-value form DR(f) = DR(g) + int_0^1 D^2R(g + t (f - g))[f - g, .] dt is the centred form of interval analysis
// (Moore 1966, Interval Analysis, Prentice-Hall; Neumaier 1990, Interval Methods for Systems of Equations, CUP, section 2.3)
// and the "Z_2" bound of the radii-polynomial method (van den Berg & Lessard 2015, Notices AMS 62:1057).
#include "certify/ConeInternals.hpp"

#include <stdexcept>

namespace dynsyslab::core::certify::cone {
namespace {

Ball exactBall(const std::vector<double>& x) { Ball b(x.size()); for (std::size_t i = 0; i < x.size(); ++i) b.a[i] = Interval(x[i]); return b; }

// The polynomial part of F^(k): G_n = F_{n+k} (n+1) ... (n+k), without the error ball.
Ball derivativeSeries(const Ball& F, int k) {
    const std::size_t n = F.a.size();
    Ball G(n > std::size_t(k) ? n - k : 1);
    for (std::size_t i = 0; i + k < n; ++i) {
        double m = 1;
        for (int j = 1; j <= k; ++j) m *= double(i + j);   // exact: small integers
        G.a[i] = F.a[i + k] * Interval(m);
    }
    return G;
}

// ||E^(k) o Y|| <= ||E|| k! binomialSup(k, r0 / rho) / rho^k.
double derivativeError(const Disk& D, double err, int k, double r0) {
    if (err == 0) return 0;
    double fact = 1; for (int j = 2; j <= k; ++j) fact *= j;
    return up(mulUp(mulUp(err, fact), binomialSup(k, r0 / D.rho)) / D.weightLow(std::size_t(k)));
}

// sup over n >= m0 of C(n,k) x^(n-k), x < 1 (a function with no coefficients below m0). The terms decrease once
// n + 1 >= k / (1 - x) (binomialSup), so when m0 is past that point the supremum is the term at m0.
double tailBinomialSup(int k, double x, std::size_t m0) {
    if (!(x >= 0 && x < 1)) throw std::domain_error("cone certificate: point outside the disk");
    const double peak = std::floor(double(k) / (1 - x)) + 2;
    if (double(m0) < peak || m0 < std::size_t(k)) return binomialSup(k, x);
    return binomialTermUp((long long)m0, k, x);
}

// ||E^(k) o Q|| for an error ball E of norm <= err with no coefficients below m0 (k! tailBinomialSup / rho^k).
double tailError(const Disk& D, double err, int k, double r0, std::size_t m0) {
    double fact = 1; for (int j = 2; j <= k; ++j) fact *= j;
    return up(mulUp(mulUp(err, fact), tailBinomialSup(k, r0 / D.rho, m0)) / D.weightLow(std::size_t(k)));
}

// The tangent of a composition F(Q) in the tangent direction K of F: K^(k) o Q. For a tail direction (tailOrder > 0) K is an
// error ball with no coefficients below tailOrder, and its compositions carry the factor (r / rho)^tailOrder.
Ball tangentCompose(const Disk& D, const Ball& K, const Ball& q, int k, std::size_t tailOrder) {
    if (tailOrder == 0) return composeK(D, K, q, k);
    Ball r = Ball::constant(Interval(0), 1);
    r.err = tailError(D, K.err, k, D.norm(q), tailOrder);
    return r;
}
Pair tangentCompose(const PairDisk& P, const Ball& K, const Pair& Y, int k, std::size_t tailOrder) {
    if (tailOrder == 0) return composeK(P, K, Y, k);
    Pair Ym = Y; Ym.e = P.D.sub(Y.e, Ball::constant(Interval(P.c), 1));
    const double r0 = P.norm(Ym);
    if (!(r0 < P.D.rho)) throw std::domain_error("cone certificate: tail composition leaves the disk");
    Pair r = P.even(Ball::constant(Interval(0), 1));
    P.addError(r, tailError(P.D, K.err, k, r0, tailOrder));
    return r;
}
Interval tangentEval(const Disk& D, const Ball& K, Interval w, std::size_t tailOrder) {
    if (tailOrder == 0) return D.eval(K, w);
    return Interval(DD(0), tailError(D, K.err, 0, w.mag(), tailOrder));
}

}  // namespace

Ball composeK(const Disk& D, const Ball& F, const Ball& q, int k) {
    if (k == 0) return D.compose(F, q);
    Ball r = D.compose(derivativeSeries(F, k), q);
    r.err = addUp(r.err, derivativeError(D, F.err, k, D.norm(q)));
    return r;
}

Pair composeK(const PairDisk& P, const Ball& F, const Pair& Y, int k) {
    if (k == 0) return P.compose(F, Y);
    Pair r = P.compose(derivativeSeries(F, k), Y);
    Pair Ym = Y; Ym.e = P.D.sub(Y.e, Ball::constant(Interval(P.c), 1));
    P.addError(r, derivativeError(P.D, F.err, k, P.norm(Ym)));
    return r;
}

Tangent prepareTangent(const Setup& st, const PairDisk& P, const Prepared& p, const MapPair& k, std::size_t tailOrder) {
    const Disk& D = P.D;
    const double c = st.k.c;
    const Ball z = P.zBall();
    if (tailOrder > 0)
        for (const Ball* K : {&k.phi, &k.beta}) for (const auto& a : K->a) if (!a.isZero()) throw std::invalid_argument("cone certificate: a tail direction must be an error ball");
    const Ball Ad = D.mul(z, k.phi), Bd = D.mul(z, k.beta);   // tangents of A and B (z keeps the order of a tail)
    const Interval w1(1 - c);
    Tangent t;
    t.s = tangentEval(D, Ad, w1, tailOrder) + tangentEval(D, Bd, w1, tailOrder);
    t.invS = Interval(0) - t.s * p.invS * p.invS;
    const Interval twoSs = Interval(2) * p.s * t.s;   // q = s^2 z - c, q' = 2 s s' z
    t.q = Ball(2); t.q.a[0] = twoSs * Interval(c); t.q.a[1] = twoSs;
    const Ball aqd = D.add(tangentCompose(D, Ad, p.q, 0, tailOrder), D.mul(p.dAq, t.q));
    const Ball bqd = D.add(tangentCompose(D, Bd, p.q, 0, tailOrder), D.mul(p.dBq, t.q));
    const Ball dAqd = D.add(tangentCompose(D, Ad, p.q, 1, tailOrder), D.mul(p.d2Aq, t.q));
    const Ball dBqd = D.add(tangentCompose(D, Bd, p.q, 1, tailOrder), D.mul(p.d2Bq, t.q));
    t.y = Pair(aqd, D.add(D.scale(p.bq, t.s), D.scale(bqd, p.s)));   // y = (A(q), s B(q))
    t.Y = P.scale(P.mul(p.y, t.y), Interval(2));
    const Pair AYd = P.add(tangentCompose(P, Ad, p.Y, 0, tailOrder), P.mul(p.dAY, t.Y));
    const Pair BYd = P.add(tangentCompose(P, Bd, p.Y, 0, tailOrder), P.mul(p.dBY, t.Y));
    const Pair dAYd = P.add(tangentCompose(P, Ad, p.Y, 1, tailOrder), P.mul(p.d2AY, t.Y));
    const Pair dBYd = P.add(tangentCompose(P, Bd, p.Y, 1, tailOrder), P.mul(p.d2BY, t.Y));
    // R f = (A(Y) + y B(Y)) / s
    const Pair num = P.add(p.AY, P.mul(p.y, p.BY));
    const Pair numd = P.add(AYd, P.add(P.mul(t.y, p.BY), P.mul(p.y, BYd)));
    t.Rf = P.add(P.scale(numd, p.invS), P.scale(num, t.invS));
    // f'(Y-point) = B(Y) + 2 (Y B'(Y) + y A'(Y)); f'(s x) = (B(q) + 2 s^2 z B'(q), 2 s A'(q))
    t.fpY = P.add(BYd, P.scale(P.add(P.add(P.mul(t.Y, p.dBY), P.mul(p.Y, dBYd)), P.add(P.mul(t.y, p.dAY), P.mul(p.y, dAYd))), Interval(2)));
    t.fpSx = Pair(D.add(bqd, D.scale(D.add(D.mul(t.q, p.dBq), D.mul(p.s2z, dBqd)), Interval(2))),
                  D.scale(D.add(D.scale(p.dAq, t.s), D.scale(dAqd, p.s)), Interval(2)));
    return t;
}

Column prepareColumn(const Setup& st, const PairDisk& P, const Prepared& p, const std::vector<double>& hPhi,
                     const std::vector<double>& hBeta) {
    const Disk& D = P.D;
    const Ball hp = exactBall(hPhi), hb = exactBall(hBeta);
    Column h;
    h.hpY = composeK(P, hp, p.Y, 0); h.hbY = composeK(P, hb, p.Y, 0);
    h.dhpY = composeK(P, hp, p.Y, 1); h.dhbY = composeK(P, hb, p.Y, 1);
    h.hpq = composeK(D, hp, p.q, 0); h.hbq = composeK(D, hb, p.q, 0);
    h.dhpq = composeK(D, hp, p.q, 1); h.dhbq = composeK(D, hb, p.q, 1);
    const Interval w1(1 - st.k.c);
    h.h1 = D.eval(hp, w1) + D.eval(hb, w1);
    const Pair hY = P.mul(p.Y, P.add(h.hpY, P.mul(p.y, h.hbY)));   // h(y) = Y hphi(Y) + y Y hbeta(Y)
    const Pair hSx(D.mul(p.s2z, h.hpq), D.scale(D.mul(p.s2z, h.hbq), p.s));
    h.inner = P.add(hSx, P.scale(P.mul(p.fpSx, P.x()), h.h1));
    h.num = P.add(hY, P.mul(p.fpY, h.inner));
    return h;
}

Column prepareTailColumn(const Setup& st, const PairDisk& P, const Prepared& p, double errPhi, double errBeta, std::size_t tailOrder) {
    if (tailOrder == 0) throw std::invalid_argument("cone certificate: a tail column needs a tail order");
    const Disk& D = P.D;
    Ball hp = Ball::constant(Interval(0), 1), hb = hp;
    hp.err = errPhi; hb.err = errBeta;
    Column h;
    h.hpY = tangentCompose(P, hp, p.Y, 0, tailOrder); h.hbY = tangentCompose(P, hb, p.Y, 0, tailOrder);
    h.dhpY = tangentCompose(P, hp, p.Y, 1, tailOrder); h.dhbY = tangentCompose(P, hb, p.Y, 1, tailOrder);
    h.hpq = tangentCompose(D, hp, p.q, 0, tailOrder); h.hbq = tangentCompose(D, hb, p.q, 0, tailOrder);
    h.dhpq = tangentCompose(D, hp, p.q, 1, tailOrder); h.dhbq = tangentCompose(D, hb, p.q, 1, tailOrder);
    const Interval w1(1 - st.k.c);
    h.h1 = tangentEval(D, hp, w1, tailOrder) + tangentEval(D, hb, w1, tailOrder);
    const Pair hY = P.mul(p.Y, P.add(h.hpY, P.mul(p.y, h.hbY)));
    const Pair hSx(D.mul(p.s2z, h.hpq), D.scale(D.mul(p.s2z, h.hbq), p.s));
    h.inner = P.add(hSx, P.scale(P.mul(p.fpSx, P.x()), h.h1));
    h.num = P.add(hY, P.mul(p.fpY, h.inner));
    return h;
}

MapPair applySecond(const Setup& st, const PairDisk& P, const Prepared& p, const Tangent& t, const Column& h) {
    const Disk& D = P.D;
    // h(y)' = Y' (hphi(Y) + y hbeta(Y)) + Y (hphi'(Y) Y' + y' hbeta(Y) + y hbeta'(Y) Y')
    const Pair hYd = P.add(P.mul(t.Y, P.add(h.hpY, P.mul(p.y, h.hbY))),
                           P.mul(p.Y, P.add(P.add(P.mul(h.dhpY, t.Y), P.mul(t.y, h.hbY)), P.mul(p.y, P.mul(h.dhbY, t.Y)))));
    // h(s x)' = (q' hphi(q) + s^2 z hphi'(q) q', s' s^2 z hbeta(q) + s (q' hbeta(q) + s^2 z hbeta'(q) q'))
    const Ball e = D.add(D.mul(t.q, h.hpq), D.mul(p.s2z, D.mul(h.dhpq, t.q)));
    const Ball o = D.add(D.scale(D.mul(p.s2z, h.hbq), t.s), D.scale(D.add(D.mul(t.q, h.hbq), D.mul(p.s2z, D.mul(h.dhbq, t.q))), p.s));
    const Pair innerd = P.add(Pair(e, o), P.scale(P.mul(t.fpSx, P.x()), h.h1));
    const Pair numd = P.add(hYd, P.add(P.mul(t.fpY, h.inner), P.mul(p.fpY, innerd)));
    // (num / s - R f h(1) / s)'
    const Pair outd = P.sub(P.add(P.scale(numd, p.invS), P.scale(h.num, t.invS)),
                            P.scale(P.add(P.scale(t.Rf, p.invS), P.scale(p.Rf, t.invS)), h.h1));
    MapPair r{D.divideByRoot(outd.e, st.k.c), D.divideByRoot(outd.o, st.k.c)};
    truncate(r.phi, st.L, D); truncate(r.beta, st.L, D);
    return r;
}

}  // namespace dynsyslab::core::certify::cone
