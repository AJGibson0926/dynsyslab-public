// n-variable ball arithmetic: rebasing, derivatives, composition, evaluation, reciprocal (core/ndim/PolyBall.hpp).
#include <dynsyslab/core/ndim/PolyBall.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::ndim {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
double powUp(double r, int k) { double w = 1; for (int i = 0; i < k; ++i) w = mulUp(w, r); return w; }

// sup over m >= a of m!/(m-a)! t^(m-a), rounded up, for 0 <= t < 1 (a = 0: 1). The Cauchy factor of a-th derivatives of the
// ball part: |d^a/dx^a x^m| = m!/(m-a)! |x|^(m-a), and the monomial's norm weight is r^m.
double cauchyFactor(int a, double t) {
    if (a == 0) return 1;
    if (!(t < 1)) throw std::domain_error("PolyBall: derivative on the boundary of the polydisc");
    double best = 0, w = 1;   // w = t^(m-a)
    const double past = double(a) / (1 - t) + 2;
    for (double m = a; m < 5e6; ++m) {
        double fall = 1;
        for (int q = 0; q < a; ++q) fall = mulUp(fall, m - q);
        best = std::max(best, mulUp(fall, w));
        if (m > past) break;
        w = mulUp(w, t);
    }
    return best;
}
void sameDomain(const PolyBall& a, const PolyBall& b) {
    if (!a.domain().sameAs(b.domain())) throw std::invalid_argument("PolyBall: different domains");
}
// acc += s * P (compensated by a single fma; rounding swept into acc.err).
void axpy(PolyBall& acc, double s, const PolyBall& P) {
    if (s == 0) return;
    const auto& w = acc.domain().t->wUp;
    double mass = 0;
    auto& c = acc.coefficients();
    for (std::size_t j = 0; j < c.size(); ++j) {
        const double v = P.coefficient(j);
        if (v == 0) continue;
        c[j] = std::fma(s, v, c[j]);
        mass += std::abs(c[j]) * w[j];
    }
    acc.err = addUp(addUp(acc.err, mulUp(std::abs(s), P.err)), up(0.5 * kRound * mass * (1 + 1e-6)));
}
}  // namespace

PolyBall rebase(const PolyBall& a, const PolyDomain& dst) {
    const PolyDomain& s = a.domain();
    if (dst.nv != s.nv) throw std::invalid_argument("rebase: different variable counts");
    for (int k = 0; k < kMaxVars; ++k)
        if (!(dst.r[std::size_t(k)] <= s.r[std::size_t(k)]) || dst.c[std::size_t(k)] != s.c[std::size_t(k)])
            throw std::invalid_argument("rebase: target is not a smaller polydisc with the same centre");
    PolyBall r(dst);
    r.err = a.err;
    std::array<std::vector<double>, kMaxVars> pw;
    for (int k = 0; k < kMaxVars; ++k) for (int m = 0; m <= s.cap[std::size_t(k)]; ++m) pw[std::size_t(k)].push_back(powUp(dst.r[std::size_t(k)], m));
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double v = a.coefficient(i);
        if (v == 0) continue;
        const auto& e = s.t->exps[i];
        const bool inside = dst.allows(e);
        std::size_t at = 0;
        double w = 1;
        for (int k = 0; k < kMaxVars; ++k) {
            if (inside) at += std::size_t(e[std::size_t(k)]) * dst.t->stride[std::size_t(k)];
            w = mulUp(w, pw[std::size_t(k)][std::size_t(e[std::size_t(k)])]);
        }
        if (inside) r.coefficients()[at] = v; else r.err = addUp(r.err, mulUp(std::abs(v), w));
    }
    return r;
}

PolyBall derivative(const PolyBall& f, int k, const PolyDomain& dst) {
    const PolyDomain& s = f.domain();
    if (k < 0 || k >= s.nv) throw std::invalid_argument("derivative: bad variable");
    const double t = up(dst.r[std::size_t(k)] / roundDown(s.r[std::size_t(k)]));
    PolyBall r(dst);
    double mass = 0;
    std::array<std::vector<double>, kMaxVars> pw;
    for (int j = 0; j < kMaxVars; ++j) for (int m = 0; m <= s.cap[std::size_t(j)]; ++m) pw[std::size_t(j)].push_back(powUp(dst.r[std::size_t(j)], m));
    double extra = 0;
    for (std::size_t i = 0; i < f.size(); ++i) {
        const double v = f.coefficient(i);
        const int m = s.t->exps[i][std::size_t(k)];
        if (v == 0 || m == 0) continue;
        const double d = v * double(m);
        auto e = s.t->exps[i];
        e[std::size_t(k)] = std::int16_t(m - 1);
        const bool inside = dst.allows(e);
        std::size_t at = 0;
        double w = 1;
        for (int j = 0; j < kMaxVars; ++j) {
            if (inside) at += std::size_t(e[std::size_t(j)]) * dst.t->stride[std::size_t(j)];
            w = mulUp(w, pw[std::size_t(j)][std::size_t(e[std::size_t(j)])]);
        }
        mass = addUp(mass, mulUp(std::abs(d), w));
        if (inside) r.coefficients()[at] = d; else extra = addUp(extra, mulUp(std::abs(d), w));
    }
    const double cf = cauchyFactor(1, t);
    const double ballPart = up(mulUp(f.err, cf) / roundDown(s.r[std::size_t(k)]));
    r.err = addUp(addUp(ballPart, extra), mulUp(kRound, mass));
    return r;
}

PolyBall compose(const PolyBall& f, const std::array<PolyBall, kMaxVars>& q, bool checkDomain) {
    const PolyDomain& fd = f.domain();
    const int nv = fd.nv;
    const PolyDomain& D = q[0].domain();
    // P[k][m] = (q_k - c_k)^m
    std::array<std::vector<PolyBall>, kMaxVars> P;
    for (int k = 0; k < nv; ++k) {
        if (!q[std::size_t(k)].domain().sameAs(D)) throw std::invalid_argument("compose: the inner maps live on different polydiscs");
        const PolyBall Q = q[std::size_t(k)] + Interval(-fd.c[std::size_t(k)]);
        if (checkDomain && !(Q.norm() <= fd.r[std::size_t(k)]))
            throw std::domain_error("compose: inner map " + std::to_string(k) + " has norm " + std::to_string(Q.norm()) + " > radius " + std::to_string(fd.r[std::size_t(k)]));
        P[std::size_t(k)].push_back(PolyBall::constant(D, Interval(1)));
        for (int m = 1; m <= fd.cap[std::size_t(k)]; ++m) P[std::size_t(k)].push_back(P[std::size_t(k)].back() * Q);
    }
    // Contract variable 0 by linear combinations, then the others by products with the power tables.
    std::size_t rest = 1;
    for (int k = 1; k < kMaxVars; ++k) rest *= std::size_t(fd.cap[std::size_t(k)] + 1);
    std::vector<PolyBall> cur(rest, PolyBall(D));
    const std::size_t s0 = fd.t->stride[0];
    for (std::size_t r = 0; r < rest; ++r)
        for (int m = 0; m <= fd.cap[0]; ++m) axpy(cur[r], f.coefficient(r + std::size_t(m) * s0), P[0][std::size_t(m)]);
    // cur is indexed by (i1, i2, i3) in the layout of f with variable 0 removed: contract variable 1, then 2, then 3.
    std::size_t count = rest;
    for (int k = 1; k < nv; ++k) {
        const std::size_t ck = std::size_t(fd.cap[std::size_t(k)] + 1), inner = count / ck;
        std::vector<PolyBall> next(inner, PolyBall(D));
        for (std::size_t r = 0; r < inner; ++r)
            for (std::size_t m = 0; m < ck; ++m) {
                PolyBall term = cur[r + m * inner] * P[std::size_t(k)][m];
                next[r] = next[r] + term;
            }
        cur = std::move(next);
        count = inner;
    }
    PolyBall out = cur[0];
    out.err = addUp(out.err, f.err);   // the error function of f, composed with q, has l1 norm <= f.err (Banach algebra)
    return out;
}

Interval evaluate(const PolyBall& f, const std::array<Interval, kMaxVars>& x) {
    const PolyDomain& d = f.domain();
    std::array<Interval, kMaxVars> X;
    for (int k = 0; k < d.nv; ++k) {
        X[std::size_t(k)] = x[std::size_t(k)] - Interval(d.c[std::size_t(k)]);
        if (!(X[std::size_t(k)].mag() <= d.r[std::size_t(k)])) throw std::domain_error("PolyBall: evaluation outside the polydisc");
    }
    const auto rec = [&](auto&& self, int k, std::size_t off) -> Interval {
        if (k == kMaxVars) return Interval(f.coefficient(off));
        Interval s(0);
        for (int m = d.cap[std::size_t(k)]; m >= 0; --m) s = s * X[std::size_t(k)] + self(self, k + 1, off + std::size_t(m) * d.t->stride[std::size_t(k)]);
        return s;
    };
    return rec(rec, 0, 0) + Interval(-f.err, f.err);
}

Interval evaluateDerivative(const PolyBall& f, const std::array<Interval, kMaxVars>& x, int k0, int order) {
    const PolyDomain& d = f.domain();
    std::array<Interval, kMaxVars> X;
    for (int k = 0; k < d.nv; ++k) {
        X[std::size_t(k)] = x[std::size_t(k)] - Interval(d.c[std::size_t(k)]);
        if (!(X[std::size_t(k)].mag() <= d.r[std::size_t(k)])) throw std::domain_error("PolyBall: evaluation outside the polydisc");
    }
    const double t = up(X[std::size_t(k0)].mag() / roundDown(d.r[std::size_t(k0)]));
    const auto rec = [&](auto&& self, int k, std::size_t off) -> Interval {
        if (k == kMaxVars) return Interval(f.coefficient(off));
        Interval s(0);
        for (int m = d.cap[std::size_t(k)]; m >= (k == k0 ? order : 0); --m) {
            Interval mult(1);
            if (k == k0) { double fall = 1; for (int q = 0; q < order; ++q) fall *= double(m - q); mult = Interval(fall); }
            s = s * X[std::size_t(k)] + self(self, k + 1, off + std::size_t(m) * d.t->stride[std::size_t(k)]) * mult;
        }
        return s;
    };
    const double e = up(mulUp(f.err, cauchyFactor(order, t)) / powUp(roundDown(d.r[std::size_t(k0)]), order));
    return rec(rec, 0, 0) + Interval(-e, e);
}

PolyBall approximateInverse(const PolyBall& g) {
    const PolyDomain& d = g.domain();
    const double c0 = g.coefficient(0);
    if (c0 == 0) throw std::domain_error("approximateInverse: zero constant term");
    PolyBall p = PolyBall::constant(d, Interval(1.0 / c0));
    p.err = 0;
    const PolyBall gp = polynomialPart(g);
    const PolyBall two = PolyBall::constant(d, Interval(2));
    for (int it = 0; it < 60; ++it) {
        PolyBall n = polynomialPart(p * (two - polynomialPart(gp * p)));
        double diff = 0;
        for (std::size_t i = 0; i < n.size(); ++i) diff = std::max(diff, std::abs(n.coefficient(i) - p.coefficient(i)));
        p = n;
        if (diff < 1e-17) break;
    }
    return p;
}

PolyBall reciprocal(const PolyBall& g) {
    PolyBall p = approximateInverse(g);
    const PolyBall res = PolyBall::constant(g.domain(), Interval(1)) - p * g;
    const double theta = res.norm();
    if (!(theta < 1)) throw std::domain_error("reciprocal: the approximate inverse does not contract");
    p.err = up(mulUp(p.norm(), theta) / roundDown(1 - theta));
    return p;
}

}  // namespace dynsyslab::core::ndim
