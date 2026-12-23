// Bivariate ball arithmetic: layout, norms, sums, products, evaluation (core/connection/BiBall.hpp; method and references
// there; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/BiBall.hpp>

#include "../certify/BallSeries.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
double powUp(double r, int k) { double w = 1; for (int i = 0; i < k; ++i) w = mulUp(w, r); return w; }
double powDown(double r, int k) { double w = 1; for (int i = 0; i < k; ++i) w = roundDown(w * r); return w; }
double radiusOf(const Interval& s) { const double m = s.mid(); return up(std::max(up(s.hi - m), up(m - s.lo))); }
// Dot-product rounding: gamma_m = m u / (1 - m u) <= (m + 1) * 2^-52 for m u < 1/2 (Higham 2002, Lemma 3.1).
double gammaOf(std::size_t m) { return up(double(m + 2) * kRound); }

void sameDomain(const BiBall& a, const BiBall& b) {
    const auto& x = a.domain(); const auto& y = b.domain();
    if (x.cx != y.cx || x.cy != y.cy || x.rx != y.rx || x.ry != y.ry) throw std::invalid_argument("BiBall: different domains");
}
}  // namespace

BiBall::BiBall(int degree, Bidisc domain) : n_(degree), d_(domain) {
    if (degree < 0 || !(domain.rx > 0) || !(domain.ry > 0)) throw std::invalid_argument("BiBall: bad degree or bidisc");
    c_.assign(std::size_t(degree + 1) * std::size_t(degree + 2) / 2, 0.0);
}
BiBall BiBall::constant(int degree, Bidisc domain, Interval value) {
    BiBall b(degree, domain);
    b.c_[0] = value.mid();
    b.err = up(radiusOf(value) + kRound * std::abs(b.c_[0]));
    return b;
}
BiBall BiBall::affine(int degree, Bidisc domain, int which, Interval a, Interval s) {
    BiBall b = constant(degree, domain, a);
    if (degree == 0) { b.err = addUp(b.err, mulUp(s.mag(), which == 0 ? domain.rx : domain.ry)); return b; }
    const double m = s.mid();
    b.c_[which == 0 ? b.index(1, 0) : b.index(0, 1)] = m;
    b.err = addUp(b.err, mulUp(up(radiusOf(s) + kRound * std::abs(m)), which == 0 ? domain.rx : domain.ry));
    return b;
}
std::size_t BiBall::index(int i, int j) const {
    return std::size_t(i) * std::size_t(n_ + 1) - std::size_t(i) * std::size_t(i - 1) / 2 + std::size_t(j);
}
double BiBall::weight(int i, int j) const { return mulUp(powUp(d_.rx, i), powUp(d_.ry, j)); }
double BiBall::weightLow(int i, int j) const { return roundDown(powDown(d_.rx, i) * powDown(d_.ry, j)); }
Interval BiBall::enclosure(int i, int j) const {
    const double v = i + j <= n_ ? c_[index(i, j)] : 0.0;
    const double r = up(err / weightLow(i, j));
    return {roundDown(v - r), roundUp(v + r)};
}
double BiBall::polyNorm() const {
    double s = 0;
    for (int i = 0; i <= n_; ++i) {
        const double wx = powUp(d_.rx, i);
        double wy = 1;
        for (int j = 0; j <= n_ - i; ++j) { s = addUp(s, mulUp(std::abs(c_[index(i, j)]), mulUp(wx, wy))); wy = mulUp(wy, d_.ry); }
    }
    return s;
}
double BiBall::norm() const { return addUp(polyNorm(), err); }

BiBall withDegree(const BiBall& a, int degree) {
    BiBall r(degree, a.domain());
    r.err = a.err;
    for (int i = 0; i <= a.degree(); ++i)
        for (int j = 0; j <= a.degree() - i; ++j) {
            const double v = a.coefficient(i, j);
            if (i + j <= degree) r.coefficient(i, j) = v;
            else r.err = addUp(r.err, mulUp(std::abs(v), a.weight(i, j)));
        }
    return r;
}
BiBall onSmallerDomain(const BiBall& a, double rx, double ry) {
    if (!(rx <= a.domain().rx && ry <= a.domain().ry)) throw std::invalid_argument("BiBall: domain is not smaller");
    Bidisc d = a.domain(); d.rx = rx; d.ry = ry;
    BiBall r(a.degree(), d);
    r.coefficients() = a.coefficients();
    r.err = a.err;   // sum |e_ij| rx'^i ry'^j <= sum |e_ij| rx^i ry^j
    return r;
}
BiBall widened(BiBall a, double r) { a.err = addUp(a.err, r); return a; }

BiBall operator+(const BiBall& a, const BiBall& b) {
    sameDomain(a, b);
    const int n = std::max(a.degree(), b.degree());
    BiBall r = withDegree(a, n);
    double mags = 0;
    for (int i = 0; i <= b.degree(); ++i)
        for (int j = 0; j <= b.degree() - i; ++j) {
            double& x = r.coefficient(i, j);
            const double y = b.coefficient(i, j);
            if (y == 0) continue;
            mags = addUp(mags, mulUp(up(std::abs(x) + std::abs(y)), b.weight(i, j)));
            x += y;
        }
    r.err = addUp(addUp(r.err, b.err), mulUp(kRound, mags));
    return r;
}
BiBall operator*(Interval s, const BiBall& a) {
    BiBall r = a;
    const double m = s.mid();
    for (auto& x : r.coefficients()) x *= m;
    const double p = a.polyNorm();
    r.err = addUp(addUp(mulUp(s.mag(), a.err), mulUp(radiusOf(s), p)), mulUp(mulUp(kRound, std::abs(m)), p));
    return r;
}
BiBall operator-(const BiBall& a) {
    BiBall r = a;
    for (auto& x : r.coefficients()) x = -x;
    return r;
}
BiBall operator-(const BiBall& a, const BiBall& b) { return a + (-b); }
BiBall operator+(const BiBall& a, Interval s) {
    BiBall r = a;
    const double m = s.mid();
    const double before = r.coefficient(0, 0);
    r.coefficient(0, 0) = before + m;
    r.err = addUp(addUp(r.err, radiusOf(s)), mulUp(kRound, up(std::abs(before) + std::abs(m))));
    return r;
}

// Products accumulate each coefficient by the compensated dot product Dot2 of Ogita, Rump & Oishi (2005, SIAM J. Sci.
// Comput. 26:1955, Proposition 5.5): |result - exact| <= u |exact| + gamma_m^2 sum |a_p b_q|, with the exact sum at most
// |result| + that bound. Weighted over the coefficients this is u ||c|| (1 + u) + gamma_m^2 ||a|| ||b|| (+ the same again).
BiBall operator*(const BiBall& a, const BiBall& b) {
    sameDomain(a, b);
    const int n = std::max(a.degree(), b.degree());
    BiBall r(n, a.domain());
    std::vector<double> lo(r.size(), 0.0);
    std::vector<double> ga(std::size_t(a.degree()) + 1, 0.0), gb(std::size_t(b.degree()) + 1, 0.0);
    const auto& bc = b.coefficients();
    for (int i1 = 0; i1 <= a.degree(); ++i1)
        for (int j1 = 0; j1 <= a.degree() - i1; ++j1) {
            const double x = a.coefficient(i1, j1);
            if (x == 0) continue;
            ga[std::size_t(i1 + j1)] = addUp(ga[std::size_t(i1 + j1)], mulUp(std::abs(x), a.weight(i1, j1)));
            for (int i2 = 0; i2 <= b.degree() && i1 + i2 <= n; ++i2) {
                const int jmax = std::min(b.degree() - i2, n - i1 - i2 - j1);
                if (jmax < 0) continue;
                const std::size_t at = r.index(i1 + i2, j1);
                double* out = &r.coefficients()[at];
                double* low = &lo[at];
                const std::size_t base = b.index(i2, 0);
                for (int j2 = 0; j2 <= jmax; ++j2) {
                    const double y = bc[base + std::size_t(j2)];
                    const double h = x * y, rr = std::fma(x, y, -h);   // TwoProduct
                    const double sum = out[j2] + h, z = sum - out[j2];  // TwoSum
                    const double q = (out[j2] - (sum - z)) + (h - z);
                    out[j2] = sum;
                    low[j2] += q + rr;
                }
            }
        }
    for (std::size_t k = 0; k < lo.size(); ++k) r.coefficients()[k] += lo[k];
    for (int i = 0; i <= b.degree(); ++i)
        for (int j = 0; j <= b.degree() - i; ++j)
            gb[std::size_t(i + j)] = addUp(gb[std::size_t(i + j)], mulUp(std::abs(b.coefficient(i, j)), b.weight(i, j)));
    const std::size_t terms = std::min(a.size(), b.size());
    double pa = 0, pb = 0, trunc = 0;
    for (double x : ga) pa = addUp(pa, x);
    for (double x : gb) pb = addUp(pb, x);
    for (std::size_t d1 = 0; d1 < ga.size(); ++d1)
        for (std::size_t d2 = 0; d2 < gb.size(); ++d2)
            if (int(d1 + d2) > n) trunc = addUp(trunc, mulUp(ga[d1], gb[d2]));
    // (P + E)(Q + F) = PQ + PF + EQ + EF
    double e = addUp(mulUp(a.err, addUp(pb, b.err)), mulUp(pa, b.err));
    const double g = gammaOf(2 * terms);
    const double g2 = mulUp(mulUp(g, g), mulUp(pa, pb));
    e = addUp(e, addUp(mulUp(kRound, addUp(r.polyNorm(), g2)), g2));
    r.err = addUp(e, trunc);
    return r;
}

Interval evaluate(const BiBall& f, Interval x, Interval y) {
    const auto& d = f.domain();
    const Interval X = x - Interval(d.cx), Y = y - Interval(d.cy);
    if (!(X.mag() <= d.rx && Y.mag() <= d.ry)) throw std::domain_error("BiBall: evaluation outside the bidisc");
    Interval s(0);
    for (int i = f.degree(); i >= 0; --i) {
        Interval inner(0);
        for (int j = f.degree() - i; j >= 0; --j) inner = inner * Y + Interval(f.coefficient(i, j));
        s = s * X + inner;
    }
    return s + Interval(-f.err, f.err);
}
Interval evaluateDx(const BiBall& f, Interval x, Interval y) {
    // d/dx sum c_ij X^i Y^j = sum i c_ij X^(i-1) Y^j; the ball part by Cauchy: |dE/dx| <= err sup_i i t^(i-1) / rx.
    const auto& d = f.domain();
    const Interval X = x - Interval(d.cx), Y = y - Interval(d.cy);
    const double tx = X.mag() / d.rx;
    if (!(tx < 1 && Y.mag() <= d.ry)) throw std::domain_error("BiBall: derivative at a point not inside the bidisc");
    Interval s(0);
    for (int i = f.degree(); i >= 1; --i) {
        Interval inner(0);
        for (int j = f.degree() - i; j >= 0; --j) inner = inner * Y + Interval(f.coefficient(i, j)) * Interval(double(i));
        s = s * X + inner;
    }
    const double e = up(mulUp(f.err, certify::binomialSup(1, up(tx))) / roundDown(d.rx));
    return s + Interval(-e, e);
}
Interval evaluateDy(const BiBall& f, Interval x, Interval y) {
    const auto& d = f.domain();
    const Interval X = x - Interval(d.cx), Y = y - Interval(d.cy);
    const double ty = Y.mag() / d.ry;
    if (!(ty < 1 && X.mag() <= d.rx)) throw std::domain_error("BiBall: derivative at a point not inside the bidisc");
    Interval s(0);
    for (int i = f.degree() - 1; i >= 0; --i) {
        Interval inner(0);
        for (int j = f.degree() - i; j >= 1; --j) inner = inner * Y + Interval(f.coefficient(i, j)) * Interval(double(j));
        s = s * X + inner;
    }
    const double e = up(mulUp(f.err, certify::binomialSup(1, up(ty))) / roundDown(d.ry));
    return s + Interval(-e, e);
}

Interval evaluateDerivative(const BiBall& f, Interval x, Interval y, int a, int b) {
    const auto& d = f.domain();
    const Interval X = x - Interval(d.cx), Y = y - Interval(d.cy);
    const double tx = X.mag() / d.rx, ty = Y.mag() / d.ry;
    if (!((a == 0 ? tx <= 1 : tx < 1) && (b == 0 ? ty <= 1 : ty < 1))) throw std::domain_error("BiBall: derivative at a point not inside the bidisc");
    const auto falling = [](int n, int k) { double r = 1; for (int q = 0; q < k; ++q) r *= double(n - q); return r; };   // exact: small integers
    Interval s(0);
    for (int i = f.degree(); i >= a; --i) {
        Interval inner(0);
        for (int j = f.degree() - i; j >= b; --j) inner = inner * Y + Interval(f.coefficient(i, j)) * Interval(falling(i, a) * falling(j, b));
        s = s * X + inner;
    }
    double e = f.err;
    double fa = 1, fb = 1;
    for (int q = 2; q <= a; ++q) fa *= q;
    for (int q = 2; q <= b; ++q) fb *= q;
    if (a > 0) e = up(mulUp(mulUp(e, fa), certify::binomialSup(a, up(tx))) / powDown(d.rx, a));
    if (b > 0) e = up(mulUp(mulUp(e, fb), certify::binomialSup(b, up(ty))) / powDown(d.ry, b));
    return s + Interval(-e, e);
}

}  // namespace dynsyslab::core::connection
