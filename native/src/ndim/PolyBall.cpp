// n-variable ball arithmetic: layout, norms, sums, products (core/ndim/PolyBall.hpp; method and references there).
#include <dynsyslab/core/ndim/PolyBall.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::ndim {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
double radiusOf(const Interval& s) { const double m = s.mid(); return up(std::max(up(s.hi - m), up(m - s.lo))); }

// Sum of a_i w_i (a_i, w_i >= 0 after |.|), rounded up: Neumaier compensation with exact product errors (fma); the result
// is inflated by 4 u, which covers the compensated sum's error u |sum| + O(n^2 u^2).
double weightedSumUp(const double* c, const double* w, std::size_t n, int onlyFactor = -1, const std::int16_t* exps = nullptr) {
    double s = 0, comp = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (c[i] == 0) continue;
        if (onlyFactor >= 0 && exps[i * kMaxVars + std::size_t(onlyFactor)] < 1) continue;
        const double a = std::abs(c[i]), p = a * w[i], pe = std::fma(a, w[i], -p);
        const double t = s + p;
        comp += (std::abs(s) >= std::abs(p)) ? (s - t) + p : (p - t) + s;
        comp += pe;
        s = t;
    }
    return up((s + comp) * (1 + 2 * kRound) + 1e-300);
}
}  // namespace

PolyDomain PolyDomain::make(int nv, std::array<double, kMaxVars> c, std::array<double, kMaxVars> r, std::array<int, kMaxVars> cap, int total) {
    if (nv < 1 || nv > kMaxVars) throw std::invalid_argument("PolyDomain: bad variable count");
    PolyDomain d;
    d.nv = nv; d.c = c; d.r = r; d.cap = cap; d.total = total;
    for (int k = 0; k < kMaxVars; ++k) {
        if (k >= nv) { d.cap[std::size_t(k)] = 0; d.r[std::size_t(k)] = 1; d.c[std::size_t(k)] = 0; }
        if (!(d.r[std::size_t(k)] > 0) || d.cap[std::size_t(k)] < 0) throw std::invalid_argument("PolyDomain: bad radius or cap");
    }
    auto t = std::make_shared<PolyTables>();
    std::size_t n = 1;
    for (int k = kMaxVars - 1; k >= 0; --k) { t->stride[std::size_t(k)] = n; n *= std::size_t(d.cap[std::size_t(k)] + 1); }
    t->n = n;
    t->wUp.assign(n, 1.0); t->wDown.assign(n, 1.0); t->exps.resize(n);
    std::array<std::vector<double>, kMaxVars> pu, pd;
    for (int k = 0; k < kMaxVars; ++k) {
        pu[std::size_t(k)].assign(std::size_t(d.cap[std::size_t(k)] + 1), 1.0); pd[std::size_t(k)] = pu[std::size_t(k)];
        for (int m = 1; m <= d.cap[std::size_t(k)]; ++m) {
            pu[std::size_t(k)][std::size_t(m)] = mulUp(pu[std::size_t(k)][std::size_t(m - 1)], d.r[std::size_t(k)]);
            pd[std::size_t(k)][std::size_t(m)] = roundDown(pd[std::size_t(k)][std::size_t(m - 1)] * d.r[std::size_t(k)]);
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t rest = i;
        double wu = 1, wd = 1;
        for (int k = 0; k < kMaxVars; ++k) {
            const std::size_t m = rest / t->stride[std::size_t(k)];
            rest %= t->stride[std::size_t(k)];
            t->exps[i][std::size_t(k)] = std::int16_t(m);
            wu = mulUp(wu, pu[std::size_t(k)][m]); wd = roundDown(wd * pd[std::size_t(k)][m]);
        }
        t->wUp[i] = wu; t->wDown[i] = wd;
    }
    d.t = std::move(t);
    return d;
}
PolyDomain PolyDomain::with(std::array<double, kMaxVars> radii, std::array<int, kMaxVars> caps, int newTotal) const {
    return make(nv, c, radii, caps, newTotal < 0 ? total : newTotal);
}
bool PolyDomain::sameAs(const PolyDomain& o) const {
    if (t == o.t) return true;
    return nv == o.nv && c == o.c && r == o.r && cap == o.cap && total == o.total;
}

PolyBall::PolyBall(const PolyDomain& d) : d_(d), c_(d.size(), 0.0) {}
PolyBall PolyBall::constant(const PolyDomain& d, Interval value) {
    PolyBall b(d);
    b.c_[0] = value.mid();
    b.err = radiusOf(value);
    return b;
}
PolyBall PolyBall::variable(const PolyDomain& d, int k, Interval offset, Interval scale) {
    const Interval centre = offset + scale * Interval(d.c[std::size_t(k)]);
    PolyBall b = constant(d, centre);
    if (d.cap[std::size_t(k)] == 0) { b.err = addUp(b.err, mulUp(scale.mag(), d.r[std::size_t(k)])); return b; }
    b.c_[d.t->stride[std::size_t(k)]] = scale.mid();
    b.err = addUp(b.err, mulUp(radiusOf(scale), d.r[std::size_t(k)]));
    return b;
}
std::size_t PolyBall::index(const std::array<int, kMaxVars>& a) const {
    std::size_t i = 0;
    for (int k = 0; k < kMaxVars; ++k) i += std::size_t(a[std::size_t(k)]) * d_.t->stride[std::size_t(k)];
    return i;
}
double PolyBall::polyNorm() const { return weightedSumUp(c_.data(), d_.t->wUp.data(), c_.size()); }
double PolyBall::norm() const { return addUp(polyNorm(), err); }
double PolyBall::normWithFactor(int k) const {
    return weightedSumUp(c_.data(), d_.t->wUp.data(), c_.size(), k, reinterpret_cast<const std::int16_t*>(d_.t->exps.data()));
}

namespace {
void sameDomain(const PolyBall& a, const PolyBall& b) {
    if (!a.domain().sameAs(b.domain())) throw std::invalid_argument("PolyBall: different domains");
}
}  // namespace

PolyBall operator+(const PolyBall& a, const PolyBall& b) {
    sameDomain(a, b);
    PolyBall r = a;
    for (std::size_t i = 0; i < r.size(); ++i) r.coefficients()[i] += b.coefficient(i);
    r.err = addUp(addUp(a.err, b.err), mulUp(kRound, r.polyNorm()));
    return r;
}
PolyBall operator-(const PolyBall& a) {
    PolyBall r = a;
    for (auto& x : r.coefficients()) x = -x;
    return r;
}
PolyBall operator-(const PolyBall& a, const PolyBall& b) { return a + (-b); }
PolyBall operator*(Interval s, const PolyBall& a) {
    PolyBall r = a;
    const double m = s.mid();
    for (auto& x : r.coefficients()) x *= m;
    const double p = a.polyNorm();
    r.err = addUp(addUp(mulUp(s.mag(), a.err), mulUp(radiusOf(s), p)), mulUp(mulUp(kRound, std::abs(m)), p));
    return r;
}
PolyBall operator+(const PolyBall& a, Interval s) {
    PolyBall r = a;
    const double m = s.mid(), before = r.coefficients()[0];
    r.coefficients()[0] = before + m;
    r.err = addUp(addUp(r.err, radiusOf(s)), mulUp(kRound, up(std::abs(before) + std::abs(m))));
    return r;
}
PolyBall widened(PolyBall a, double r) { a.err = addUp(a.err, r); return a; }
PolyBall polynomialPart(PolyBall a) { a.err = 0; return a; }

// Products: Dot2 accumulation (compensated dot product; Ogita, Rump & Oishi 2005, Proposition 5.5: |result - exact| <=
// u |exact| + gamma_m^2 sum |a_p b_q|) of every pair that stays inside the caps, and the weighted norm of every pair that
// leaves them added to err. With A = a_p + e_a, B = b_p + e_b: AB = a_p b_p + a_p e_b + e_a b_p + e_a e_b.
PolyBall operator*(const PolyBall& a, const PolyBall& b) {
    sameDomain(a, b);
    const PolyDomain& d = a.domain();
    const PolyTables& T = *d.t;
    struct Entry { std::size_t i; double v; const std::array<std::int16_t, kMaxVars>* e; };
    std::vector<Entry> ea, eb;
    for (std::size_t i = 0; i < a.size(); ++i) if (a.coefficient(i) != 0) ea.push_back({i, a.coefficient(i), &T.exps[i]});
    for (std::size_t i = 0; i < b.size(); ++i) if (b.coefficient(i) != 0) eb.push_back({i, b.coefficient(i), &T.exps[i]});
    std::vector<double> hi(a.size(), 0.0), lo(a.size(), 0.0);
    double tail = 0;
    const std::array<int, kMaxVars>& cap = d.cap;
    for (const Entry& x : ea) {
        for (const Entry& y : eb) {
            bool inside = (*x.e)[0] + (*y.e)[0] + (*x.e)[1] + (*y.e)[1] <= d.total;
            for (int k = 0; inside && k < kMaxVars; ++k)
                if ((*x.e)[std::size_t(k)] + (*y.e)[std::size_t(k)] > cap[std::size_t(k)]) inside = false;
            if (!inside) { tail += std::abs(x.v) * std::abs(y.v) * T.wUp[x.i] * T.wUp[y.i]; continue; }
            const std::size_t at = x.i + y.i;
            const double h = x.v * y.v, rr = std::fma(x.v, y.v, -h);   // TwoProduct
            const double sum = hi[at] + h, z = sum - hi[at];            // TwoSum
            lo[at] += (hi[at] - (sum - z)) + (h - z) + rr;
            hi[at] = sum;
        }
    }
    PolyBall r(d);
    for (std::size_t k = 0; k < hi.size(); ++k) r.coefficients()[k] = hi[k] + lo[k];
    const double pa = a.polyNorm(), pb = b.polyNorm();
    const double g = up(double(2 * std::min(ea.size(), eb.size()) + 2) * kRound), g2 = mulUp(mulUp(g, g), mulUp(pa, pb));
    // tail: plain sum of nonnegative terms of n terms, relative error <= n u; the factor 1 + 1e-7 covers n <= 5e8.
    tail = up(tail * (1 + 1e-7) + 1e-300);
    double e = addUp(mulUp(a.err, addUp(pb, b.err)), mulUp(pa, b.err));
    e = addUp(e, addUp(mulUp(kRound, addUp(r.polyNorm(), g2)), g2));
    r.err = addUp(e, tail);
    return r;
}

}  // namespace dynsyslab::core::ndim
