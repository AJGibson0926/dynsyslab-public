// Stages 2-3 of the certified universal jets (core/CertifiedJets.hpp): the slow-unstable manifold K(u, v) of the
// period-doubling operator and the jets of the event surfaces on it.
//
// Manifold: parametrization method (Cabre, Fontich & de la Llave 2003, Indiana Univ. Math. J. 52:283; validated form:
// Haro et al. 2016, The Parameterization Method for Invariant Manifolds, Springer). The invariance Phi(K(u, v)) =
// K(delta u, lambda v) is solved for the coefficients K_p,n (p <= P, |n| <= order) in increasing total degree, each from
// (DPhi(g) - delta^p lambda^n) K_p,n = -[Phi(K with K_p,n = 0)]_p,n with a certified solve (certify/Certificates.hpp).
// The rest T (u-order > P) is the fixed point of T = [Phi(K_P + T)]_{>P} (u / delta, v / lambda) on |u| <= U, a
// contraction because T enters at |u| <= U / delta, which gains delta^-(P+1).
// Events: interval Newton / Krawczyk (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611) on W^u,
// then the implicit-function jets of u = H_E(v), all in interval arithmetic.
#include <dynsyslab/core/CertifiedJets.hpp>

#include "certify/Certificates.hpp"
#include "certify/ClassM.hpp"
#include "certify/UnimodalMap.hpp"
#include "certify/WindowFold.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace dynsyslab::core::certify {
namespace {

Interval power(Interval x, int p) { Interval r(1); for (int i = 0; i < p; ++i) r = r * x; return r; }
int vDegreeOf(const std::vector<int>& e) { int s = 0; for (std::size_t k = 1; k < e.size(); ++k) s += e[k]; return s; }
Interval rateOf(const std::vector<int>& e, Interval delta, const std::vector<Interval>& lambda) {
    Interval r = power(delta, e[0]);
    for (std::size_t j = 0; j < lambda.size(); ++j) r = r * power(lambda[j], e[j + 1]);
    return r;
}
std::string number(double x) { std::ostringstream s; s.precision(17); s << x; return s.str(); }

// Copy the coefficients of X into layout L (by exponent; missing ones are dropped, new ones zero).
Element relayout(const Element& X, const Layout* L) {
    Element r(L);
    for (std::size_t i = 0; i < X.L->e.size(); ++i) { const int at = L->find(X.L->e[i]); if (at >= 0) r.c[std::size_t(at)] = X.c[i]; }
    return r;
}

// The map at u is f = R F with F = K(u / delta, v / lambda) (one pull-back). It is evaluated through the composition
// f(x) = F(F(s x)) / s, s = F(1), so that f can be evaluated at points (the critical orbit at full chaos reaches
// |x| ~ 1.57) outside the disk on which f itself is represented. F(y) = psi(y^2), psi(z) = 1 + z phi(z - c).
Element psiAt(const Algebra& A, const Element& phi, const Element& z, double c) {
    return A.add(A.constant(phi.L, Interval(1)), A.mul(z, A.compose(phi, A.sub(z, A.constant(phi.L, Interval(c))))));
}
Element dpsiAt(const Algebra& A, const Element& phi, const Element& z, double c) {
    const Element w = A.sub(z, A.constant(phi.L, Interval(c)));
    return A.add(A.compose(phi, w), A.mul(z, A.compose(phi, w, true)));
}
Element mapValue(const Algebra& A, const Element& phi, const Element& x, double c) {
    const Element s = psiAt(A, phi, A.constant(phi.L, Interval(1)), c);
    const Element z1 = A.mul(A.mul(s, s), A.mul(x, x));
    const Element a = psiAt(A, phi, z1, c);
    return A.mul(psiAt(A, phi, A.mul(a, a), c), A.inverse(s));
}
Element mapSlope(const Algebra& A, const Element& phi, const Element& x, double c) {
    const Element s = psiAt(A, phi, A.constant(phi.L, Interval(1)), c);
    const Element s2 = A.mul(s, s);
    const Element z1 = A.mul(s2, A.mul(x, x));
    const Element a = psiAt(A, phi, z1, c);
    const Element outer = A.scale(A.mul(dpsiAt(A, phi, A.mul(a, a), c), a), Interval(2));
    const Element inner = A.scale(A.mul(dpsiAt(A, phi, z1, c), A.mul(s2, x)), Interval(2));
    return A.mul(A.mul(outer, inner), A.inverse(s));
}
Element critical(const Algebra& A, const Element& phi, int n, double c) {
    Element x = A.constant(phi.L, Interval(0));
    while (n--) x = mapValue(A, phi, x, c);
    return x;
}

// The value of a scalar ball: its constant plus the error ball.
Interval scalarOf(const Ball& b) { return b.err > 0 ? b.a[0] + Interval(DD(0), b.err) : b.a[0]; }

// X strictly inside Y (midpoint-radius): |mK - mY| + rK < rY.
bool inside(const Interval& K, const Interval& Y) {
    return up(dd_bound::absUp(K.m - Y.m) + K.r) < Y.r * (1 - 1e-12);
}
Enclosure enclosure(const Interval& x) { return {x.lower(), x.upper(), decimal(x)}; }

// Krawczyk test for a zero of F in X: returns the contracted interval or throws.
Interval krawczyk(const std::function<Interval(Interval)>& F, const std::function<Interval(Interval)>& dF, Interval X, const char* what) {
    for (int it = 0; it < 12; ++it) {
        const Interval m(X.m);
        const Interval d = dF(X);
        const double C = 1 / dF(m).mid();
        Interval K = m - Interval(C) * F(m) + (Interval(1) - Interval(C) * d) * (X - m);
        if (!inside(K, X)) {
            if (it == 0) throw std::runtime_error(std::string("certified jets: Krawczyk test failed for ") + what + ": m " + decimal(m, 17) + ", F(m) " + decimal(F(m), 6) + ", dF(X) " + decimal(d, 6) + ", K " + decimal(K, 17));
            return X;
        }
        if (K.r >= 0.9 * X.r) return K;
        K.r = std::max(K.r, 1e-12 * X.r);   // keep a little room for the next test
        X = Interval(K.m, up(K.r * 4));
        if (!inside(K, X)) return K;
    }
    return X;
}

// The fixed point of f near 0.55 as a scalar element: certified constant, then Newton on the nilpotent part.
Element fixedPoint(const Algebra& A, const Element& phi, double c) {
    static const Layout one(0, 0, 0);
    Element phi0(&one); phi0.c[0] = phi.c[0];
    const auto at = [&](Interval x) { Element X(&one); X.c[0] = Ball::constant(x, 1); return X; };
    const auto F = [&](Interval x) { return scalarOf(mapValue(A, phi0, at(x), c).c[0]) - x; };
    const auto dF = [&](Interval x) { return scalarOf(mapSlope(A, phi0, at(x), c).c[0]) - Interval(1); };
    double x = 0.55;
    for (int i = 0; i < 40; ++i) x -= F(Interval(x)).mid() / dF(Interval(x)).mid();
    Interval x0;
    for (double radius : {1e-8, 1e-5, 1e-3, 3e-2}) {
        try { x0 = krawczyk(F, dF, Interval(DD(x), radius), "the fixed point"); break; }
        catch (const std::runtime_error&) { if (radius == 3e-2) throw; }
    }
    Element X = A.constant(phi.L, x0);
    for (int it = 0; it < 6; ++it) {
        const Element h = A.mul(A.sub(mapValue(A, phi, X, c), X), A.inverse(A.sub(mapSlope(A, phi, X, c), A.constant(phi.L, Interval(1)))));
        X = A.sub(X, Algebra::withoutConstant(h));
    }
    return X;
}

// Upper bounds, over x in [0, 1], of the numerator F' F''' - 1.5 F''^2 of the Schwarzian derivative of F(x) = psi(x^2),
// psi(z) = 1 + z phi(z - c), and of psi'(x^2). Negative numerator: S F < 0 on (0, 1] (and S F = -infinity at the
// critical point), so S f < 0 for f = R F (S(A o B) = (S A o B) B'^2 + S B) on [-1, 1] when F(s x) and s x lie in [-1, 1].
// Singer (1978, SIAM J. Appl. Math. 35:260): every non-repelling cycle of such a unimodal map attracts the critical point or
// a boundary point of the invariant interval.
struct SchwarzBound { double numerator{-1e300}, psiPrime{-1e300}; };
SchwarzBound schwarzianOnUnit(const Disk& D, const Ball& phi, double c) {
    SchwarzBound r;
    const int pieces = 1024;   // dyadic: the piece midpoints and radii are exact doubles
    for (int i = 0; i < pieces; ++i) {
        const Interval x(DD((i + 0.5) / pieces), 0.5 / pieces);
        const Interval z = x * x, w = z - Interval(c);
        const Interval p0 = derivativeAt(D, phi, 0, w), p1 = derivativeAt(D, phi, 1, w), p2 = derivativeAt(D, phi, 2, w),
                       p3 = derivativeAt(D, phi, 3, w);
        const Interval s1 = p0 + z * p1, s2 = Interval(2) * p1 + z * p2, s3 = Interval(3) * p2 + z * p3;   // psi', psi'', psi'''
        const Interval F1 = Interval(2) * x * s1, F2 = Interval(2) * s1 + Interval(4) * z * s2,
                       F3 = Interval(12) * x * s2 + Interval(8) * x * z * s3;
        r.numerator = std::max(r.numerator, (F1 * F3 - Interval(1.5) * F2 * F2).upper());
        r.psiPrime = std::max(r.psiPrime, s1.upper());
    }
    return r;
}

using Functional = std::function<Element(const Algebra&, const Element&, double)>;
struct Event { const char* name; double low, high; Functional phi; };
std::vector<Event> eventList() {
    return {
        {"flip", 0.85, 0.92, [](const Algebra& A, const Element& p, double c) {
             return A.add(mapSlope(A, p, fixedPoint(A, p, c), c), A.constant(p.L, Interval(1))); }},
        {"superstable", 0.49, 0.56, [](const Algebra& A, const Element& p, double c) { return critical(A, p, 2, c); }},
        {"merge", -0.19, -0.14, [](const Algebra& A, const Element& p, double c) { return A.sub(critical(A, p, 3, c), fixedPoint(A, p, c)); }},
        {"window_3", -0.45, -0.39, [](const Algebra& A, const Element& p, double c) { return critical(A, p, 3, c); }},
        {"full_chaos", -0.80, -0.75, [](const Algebra& A, const Element& p, double c) { return A.sub(critical(A, p, 3, c), critical(A, p, 2, c)); }}};
}

struct Manifold {
    const Layout* L{};
    Element K;
    std::vector<double> tail;   // per v-part: ||T_n|| on |u| <= U (joint norm with the w-disk)
    double U{};
};

// K(u0 + t, v) as an element of layout E (capU = degree in t), u0 an interval.
Element expand(const Setup& s, const Manifold& M, const Layout* E, Interval u0) {
    Element r(E);
    const double x = u0.mag() / M.U;
    for (std::size_t i = 0; i < E->e.size(); ++i) {
        const int k = E->e[i][0];
        std::vector<int> e = E->e[i];
        Ball sum = Ball::constant(Interval(0), 1);
        for (int p = k; p <= M.L->capU; ++p) {
            e[0] = p;
            const int at = M.L->find(e);
            if (at < 0) continue;
            double binom = 1; for (int j = 0; j < k; ++j) binom = binom * double(p - j) / double(j + 1);
            sum = s.A.D.add(sum, s.A.D.scale(M.K.c[std::size_t(at)], Interval(binom) * power(u0, p - k)));
        }
        std::vector<int> v(E->e[i].begin() + 1, E->e[i].end());
        const auto pt = std::find(M.L->parts.begin(), M.L->parts.end(), v);
        double t = mulUp(M.tail[std::size_t(pt - M.L->parts.begin())], binomialSup(k, x));
        for (int j = 0; j < k; ++j) t = up(t / numerics::roundDown(M.U));
        sum.err = addUp(sum.err, t);
        r.c[i] = sum;
    }
    return r;
}

// F = K((u + t) / delta, v / lambda), whose renormalization R F is K(u + t, v): the series is only needed on |u| <= U.
Element pulled(const Setup& s, const Manifold& M, const Layout* E, Interval u, Interval delta, const std::vector<Interval>& lambda) {
    Element K = expand(s, M, E, u / delta);
    for (std::size_t i = 0; i < E->e.size(); ++i) K.c[i] = s.A.D.scale(K.c[i], Interval(1) / rateOf(E->e[i], delta, lambda));
    return K;   // F; the event functionals apply R through mapValue
}

// Hypothesis M at an event box X (merge: c_3 = p; full chaos: c_3 = c_2): the critical orbit 0 -> 1 -> c_2 -> c_3 lands on
// a fixed point; its multiplier, s = F(1) and the Schwarzian bounds of F = K(u / delta). A separate, non-inlined function keeps
// these locals out of the stack frame of certifyManifoldAndEvents, whose tail stage recurses deeply.
#if defined(_MSC_VER)
__declspec(noinline)
#endif
MisiurewiczCheck misiurewiczAt(const Setup& s, const Manifold& M, const Layout* L1, Interval X, Interval delta,
                               const std::vector<Interval>& lambda, const char* name) {
    const Algebra& A = s.A;
    const Element phiX = pulled(s, M, L1, X, delta, lambda);
    const Element c2 = critical(A, phiX, 2, s.k.c);
    const Element land = std::string(name) == "merge" ? fixedPoint(A, phiX, s.k.c) : c2;
    const SchwarzBound sb = schwarzianOnUnit(A.D, phiX.c[0], s.k.c);
    MisiurewiczCheck mc;
    mc.name = name;
    const Element sF = psiAt(A, phiX, A.constant(phiX.L, Interval(1)), s.k.c);
    mc.scaleF = enclosure(scalarOf(sF.c[0]));
    mc.innerMin = enclosure(scalarOf(psiAt(A, phiX, A.mul(sF, sF), s.k.c).c[0]));   // F decreasing on [0, 1]: min at |s|
    mc.secondIterate = enclosure(scalarOf(c2.c[0]));
    mc.landing = enclosure(scalarOf(land.c[0]));
    mc.multiplier = enclosure(scalarOf(mapSlope(A, phiX, land, s.k.c).c[0]));
    mc.schwarzianNumerator = sb.numerator;
    mc.psiPrimeMax = sb.psiPrime;
    return mc;
}

// The window's fold (certify/WindowFold.hpp) from the superstable parameter u0; non-inlined for the stack (as above).
#if defined(_MSC_VER)
__declspec(noinline)
#endif
void windowFoldAt(const Setup& s, const Manifold& M, const Layout* L1, double u0, Interval delta, const std::vector<Interval>& lambda,
                  CertifiedJets& out) {
    const auto fold = windowFold(s.A.D, s.k.c, [&](Interval u) { return pulled(s, M, L1, u, delta, lambda).c[0]; }, u0);
    out.windowFold = fold.boxes;
    out.windowFoldHolds = fold.holds;
    out.log.push_back(fold.note);
}

}  // namespace

void certifyManifoldAndEvents(const Setup& s, const Ball& g, const Operator& B, const std::vector<Eigenpair>& pairs, int order, int termsU,
                              int stage, const ClassMOptions& classM, CertifiedJets& out) {
    const int m = int(pairs.size()) - 1;
    const int P = termsU;
    const Interval delta = pairs[0].mu;
    std::vector<Interval> lambda;
    for (int j = 1; j <= m; ++j) lambda.push_back(pairs[std::size_t(j)].mu);
    static std::vector<std::unique_ptr<Layout>> keep;
    keep.push_back(std::make_unique<Layout>(m, P, order));
    const Layout* LK = keep.back().get();
    Manifold M{LK, Element(LK), std::vector<double>(LK->parts.size(), 0.0), 0.25};   // events reached by one pull-back

    // Order 0 and 1: g, the unstable eigenvector (phi(z = 0) = 1, as in UniversalJets.cpp) and the scaling fields.
    M.K.c[0] = g;
    {
        std::vector<int> e(std::size_t(m) + 1, 0); e[0] = 1;
        const Interval n = s.A.D.eval(pairs[0].vector, Interval(-s.k.c));
        M.K.c[std::size_t(LK->find(e))] = s.A.D.scale(pairs[0].vector, Interval(1) / n);
        for (int j = 0; j < m; ++j) {
            std::vector<int> f(std::size_t(m) + 1, 0); f[std::size_t(j) + 1] = 1;
            M.K.c[std::size_t(LK->find(f))] = pairs[std::size_t(j) + 1].vector;
        }
    }
    double worstZ = 0, widest = 0;
    for (int d = 2; d <= P + order; ++d) {
        const Layout Ld(m, P, order, d);
        Element Kd = relayout(M.K, &Ld);
        const Element G = phiMap(s.A, Kd, s.k);
        for (std::size_t i = 0; i < Ld.e.size(); ++i) {
            int total = 0; for (int y : Ld.e[i]) total += y;
            if (total != d) continue;
            const Interval rate = rateOf(Ld.e[i], delta, lambda);
            const Solve x = solveShifted(s, B, rate, s.A.D.scale(G.c[i], Interval(-1)));
            worstZ = std::max(worstZ, x.Z);
            M.K.c[std::size_t(LK->find(Ld.e[i]))] = x.x;
        }
        if (std::getenv("DSL_CERT_VERBOSE")) {
            static const auto t0 = std::chrono::steady_clock::now();
            std::fprintf(stderr, "degree %d: %zu monomials, Z %.3g, %.1f s\n", d, Ld.e.size(), worstZ,
                         std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
    }
    for (const auto& b : M.K.c) widest = std::max(widest, b.err);
    out.largestSolveZ = worstZ;
    out.log.push_back("manifold: " + std::to_string(LK->e.size()) + " coefficients, largest solve Z " + number(worstZ) + ", largest ball " + number(widest));

    // Tail: T = [Phi(K_P + T)]_{>P}(u / delta, v / lambda), in v rescaled by V (v-part n weighted V^|n|).
    {
        const double V = 0.02;
        const double invDelta = up(1 / delta.lower());
        double gain = 1; for (int p = 0; p <= P; ++p) gain = mulUp(gain, invDelta);
        std::vector<double> vw(LK->parts.size()), lam(LK->parts.size());
        for (std::size_t n = 0; n < LK->parts.size(); ++n) {
            int dn = 0; double l = 1;
            for (std::size_t j = 0; j < LK->parts[n].size(); ++j) { dn += LK->parts[n][j]; for (int q = 0; q < LK->parts[n][j]; ++q) l = up(l / numerics::roundDown(std::min(std::abs(lambda[j].lower()), std::abs(lambda[j].upper())))); }
            double w = 1; for (int q = 0; q < dn; ++q) w = w * V;
            vw[n] = w; lam[n] = l;
        }
        Algebra An = s.A; An.weightU = up(M.U * invDelta);
        Element Ks(LK);
        for (std::size_t i = 0; i < LK->e.size(); ++i) Ks.c[i] = s.A.D.scale(M.K.c[i], Interval(vw[std::size_t(LK->part[i])]));
        std::vector<double> r(LK->parts.size(), 0.0);   // scaled tail bounds on |u| <= U
        double lip = 0;
        bool ok = false;
        for (int attempt = 0; attempt < 6 && !ok; ++attempt) {
            Element X = Ks;
            for (std::size_t n = 0; n < r.size(); ++n) X.J[n] = mulUp(r[n], gain);
            PhiNorms norms;
            const Element G = phiMap(An, X, s.k, &norms);
            if (!(norms.inner < s.A.D.rho && norms.h < s.A.D.rho)) throw std::runtime_error("certified manifold: compositions leave the disk: inner " + number(norms.inner) + ", h " + number(norms.h) + ", a " + number(norms.a) + ", s " + number(norms.s));
            std::vector<double> next(r.size(), 0.0);
            for (std::size_t i = 0; i < LK->e.size(); ++i) {
                const Ball diff = s.A.D.sub(G.c[i], s.A.D.scale(Ks.c[i], rateOf(LK->e[i], delta, lambda)));
                const std::size_t n = std::size_t(LK->part[i]);
                next[n] = addUp(next[n], mulUp(s.A.D.norm(diff), An.weightOf(*LK, i)));
            }
            ok = true;
            for (std::size_t n = 0; n < r.size(); ++n) {
                next[n] = mulUp(addUp(next[n], G.J[n]), lam[n]);
                if (!(next[n] <= r[n])) ok = false;
            }
            double lamMax = 0; for (double l : lam) lamMax = std::max(lamMax, l);
            lip = mulUp(mulUp(derivativeBound(norms, s.k, s.A.D.rho), gain), lamMax);
            if (!(lip < 1)) throw std::runtime_error("certified manifold: tail map not a contraction (" + number(lip) + ")");
            if (!ok) for (std::size_t n = 0; n < r.size(); ++n) r[n] = std::max(up(2 * next[n]), 1e-300);
        }
        if (!ok) throw std::runtime_error("certified manifold: tail radius not found");
        for (std::size_t n = 0; n < r.size(); ++n) M.tail[n] = up(r[n] / vw[n]);
        out.manifoldTail = M.tail[0];
        if (std::getenv("DSL_CERT_VERBOSE")) std::fprintf(stderr, "tail %.3g contraction %.3g\n", M.tail[0], lip);
        out.log.push_back("tail on |u| <= " + number(M.U) + ": " + number(M.tail[0]) + " (v^0), contraction " + number(lip));
    }
    if (stage < 3) return;

    // Events on W^u and their jets in v.
    const Layout L1(m, 1, 0), LE(m, 2, order), LV(m, 0, order);
    std::vector<int> uOne(std::size_t(m) + 1, 0); uOne[0] = 1;
    for (const auto& ix : LV.e) out.indices.push_back(std::vector<int>(ix.begin() + 1, ix.end()));
    const Algebra& A = s.A;
    std::vector<std::vector<Interval>> coefficients;   // H_E,n per event, kept as double-double balls
    for (const auto& ev : eventList()) {
        if (std::getenv("DSL_CERT_VERBOSE")) std::fprintf(stderr, "event %s\n", ev.name);
        const auto atU = [&](Interval u) { const Element phi = pulled(s, M, &L1, u, delta, lambda); return ev.phi(A, phi, s.k.c); };
        const auto F = [&](Interval u) { return scalarOf(atU(u).c[0]); };
        const auto dF = [&](Interval u) { return scalarOf(atU(u).c[std::size_t(L1.find(uOne))]); };
        double a = ev.low, b = ev.high, fa = F(Interval(a)).mid();
        if (!(fa * F(Interval(b)).mid() < 0)) throw std::runtime_error(std::string("certified jets: no sign change for ") + ev.name);
        for (int i = 0; i < 60; ++i) { const double c = 0.5 * (a + b), fc = F(Interval(c)).mid(); if (fc * fa <= 0) b = c; else { a = c; fa = fc; } }
        const Interval X = krawczyk(F, dF, Interval(DD(0.5 * (a + b)), 1e-5), ev.name);
        const Interval slope = dF(X);
        // Jets: E(t, v) at u = X + t; H~ by Newton with the constant slope.
        const Element E = ev.phi(A, pulled(s, M, &LE, X, delta, lambda), s.k.c);
        std::vector<Element> Ek(3, Element(&LV));
        for (std::size_t i = 0; i < LE.e.size(); ++i) {
            std::vector<int> v(LE.e[i].begin() + 1, LE.e[i].end());
            v.insert(v.begin(), 0);
            Ek[std::size_t(LE.e[i][0])].c[std::size_t(LV.find(v))] = Ball::constant(E.c[i].a[0], 1);
            if (E.c[i].err > 0) Ek[std::size_t(LE.e[i][0])].c[std::size_t(LV.find(v))].a[0] = Ek[std::size_t(LE.e[i][0])].c[std::size_t(LV.find(v))].a[0] + Interval(DD(0), E.c[i].err);
        }
        const Interval c1 = Ek[1].c[0].a[0];
        Element H(&LV);
        for (int it = 0; it < order + 2; ++it) {
            Element value = Ek[2];
            value = A.add(A.mul(value, H), Ek[1]);
            value = A.add(A.mul(value, H), Ek[0]);
            H = A.sub(H, Algebra::withoutConstant(A.scale(value, Interval(1) / c1)));
        }
        CertifiedEvent e;
        coefficients.emplace_back();
        e.name = ev.name;
        e.position = enclosure(X);
        e.slope = enclosure(slope);
        for (std::size_t t = 0; t < LV.e.size(); ++t) {
            const Interval h = t ? H.c[t].a[0] : X;
            e.coefficient.push_back(enclosure(h)); coefficients.back().push_back(h);
        }
        out.events.push_back(e);
        if (std::getenv("DSL_CERT_VERBOSE")) { std::fprintf(stderr, "  u %s slope %s\n", decimal(X, 20).c_str(), decimal(slope, 6).c_str());
            for (std::size_t t = 1; t < LV.e.size(); ++t) std::fprintf(stderr, "  H%zu %s\n", t, decimal(H.c[t].a[0], 12).c_str()); }
        out.log.push_back(std::string(ev.name) + ": u = " + decimal(X) + ", slope " + decimal(slope, 6));
        if (std::string(ev.name) == "window_3") windowFoldAt(s, M, &L1, X.mid(), delta, lambda, out);
        if (std::string(ev.name) == "merge" || std::string(ev.name) == "full_chaos") {
            out.misiurewicz.push_back(misiurewiczAt(s, M, &L1, X, delta, lambda, ev.name));
            const auto& mc = out.misiurewicz.back();
            out.log.push_back(std::string(ev.name) + " Misiurewicz: s = F(1) " + mc.scaleF.text + ", F(s) " + mc.innerMin.text + ", c2 " + mc.secondIterate.text +
                              ", landing " + mc.landing.text + ", multiplier " + mc.multiplier.text +
                              ", sup Schwarzian numerator of F on [0, 1] " + number(mc.schwarzianNumerator) + ", sup psi_F' " + number(mc.psiPrimeMax));
            if (classM.enabled && classM.event == ev.name) {   // the landing constants of this event's map (ClassMLanding.hpp), then stop
                const Element phiEvent = pulled(s, M, &L1, X, delta, lambda);
                const auto ds = classM.delta1List.empty() ? std::vector<double>{classM.delta1} : classM.delta1List;
                const auto ls = classM.lambdaList.empty() ? std::vector<double>{classM.lambdaStar} : classM.lambdaList;
                for (const double d1 : ds)
                    for (const double l1 : ls) {
                        ClassMOptions o = classM;
                        o.delta1 = d1; o.lambdaStar = l1;
                        out.classM.push_back(classMForMap(A, phiEvent.c[0], s.k.c, o));
                        out.log.push_back(out.classM.back().log.front());
                    }
                return;
            }
        }
    }
    // Invariants, gauge fixed on the flips.
    std::vector<std::size_t> unit;
    for (int j = 0; j < m; ++j) { std::vector<int> z(std::size_t(m), 0); z[std::size_t(j)] = 1;
      unit.push_back(std::size_t(std::find(out.indices.begin(), out.indices.end(), z) - out.indices.begin())); }
    const auto& flip = coefficients[0];
    for (std::size_t ei = 0; ei < out.events.size(); ++ei) {
        auto& e = out.events[ei];
        const auto& h = coefficients[ei];
        for (std::size_t t = 0; t < out.indices.size(); ++t) {
            Interval ref(1);
            for (int j = 0; j < m; ++j) for (int p = 0; p < out.indices[t][std::size_t(j)]; ++p) ref = ref * flip[unit[std::size_t(j)]] / flip[0];
            try { e.invariant.push_back(enclosure(t ? (h[t] / h[0]) / ref : h[0] / flip[0])); }
            catch (const std::domain_error&) { e.invariant.push_back({0, 0, "not certified (enclosure contains 0)"}); }
        }
        if (order >= 2)
            for (int j = 0; j < m; ++j) {
                std::vector<int> two(std::size_t(m), 0); two[std::size_t(j)] = 2;
                const auto at = std::size_t(std::find(out.indices.begin(), out.indices.end(), two) - out.indices.begin());
                const Interval b = h[unit[std::size_t(j)]];
                try { e.selfSecond.push_back(enclosure(h[at] * h[0] / (b * b))); }
                catch (const std::domain_error&) { e.selfSecond.push_back({0, 0, "not certified (enclosure contains 0)"}); }
            }
    }
}

}  // namespace dynsyslab::core::certify
