#pragma once
// Rigorous arithmetic on analytic functions of one variable: a truncated power series with interval coefficients plus an
// error ball in the weighted l1 norm  ||f|| = sum |f_n| rho^n  of the disk |w| <= rho. This norm makes the space a Banach
// algebra (||fg|| <= ||f|| ||g||) and bounds the supremum on the disk, so products, compositions and evaluations close on
// "polynomial + ball" with rigorous bounds; the method is that of Lanford's computer-assisted proof of the Feigenbaum
// conjectures (Lanford 1982, Bull. Amer. Math. Soc. 6:427) and of the Taylor-model / analytic-norm arithmetic of Eckmann,
// Koch & Wittwer (1984, Mem. Amer. Math. Soc. 47 no. 289) and Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565).
// Rounding is outward (numerics/Interval.hpp). Header-only; used by the renormalization certificates.
#include "DDInterval.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core::certify {


inline double up(double x) { return numerics::roundUp(x); }
inline double addUp(double a, double b) { return up(a + b); }
inline double mulUp(double a, double b) { return up(a * b); }

// f(w) = sum_{n<=degree} a_n w^n + E,  ||E||_rho <= err (E arbitrary in the space, low orders included).
struct Ball {
    std::vector<Interval> a;
    double err{0};
    Ball() = default;
    explicit Ball(std::size_t length) : a(length, Interval(0)) {}
    static Ball constant(Interval x, std::size_t length) { Ball b(length); b.a[0] = x; return b; }
};

// sup over n >= k of C(n,k) x^(n-k), x = r/rho < 1: bounds the k-th Taylor coefficient E^(k)/k! of a function of norm
// 1 at any point of modulus <= r, times rho^k.
// The terms t_n = C(n,k) x^(n-k) satisfy t_{n+1} / t_n = (n+1) x / (n+1-k) >= 1 exactly when n + 1 <= k / (1 - x), so the
// supremum is t_n at n* = max(k, floor(k / (1 - x))). n* is computed in floating point and may be off by one, so the bound
// is the largest of t_n over n* - 1, n*, n* + 1 (n >= k), each evaluated with every rounding upward.
inline double binomialTermUp(long long n, int k, double x) {   // >= C(n,k) x^(n-k)
    double c = 1;
    for (int i = 1; i <= k; ++i) c = up(up(c * double(n - k + i)) / double(i));
    double p = 1, base = x;
    for (long long e = n - k; e > 0; e >>= 1) {   // x^(n-k) by squaring, every product rounded up (all factors >= 0)
        if (e & 1) p = up(p * base);
        if (e > 1) base = up(base * base);
    }
    return up(c * p);
}
inline double binomialSup(int k, double x) {
    if (!(x >= 0 && x < 1) || k < 0) throw std::domain_error("certify: point outside the disk");
    if (k == 0) return 1;
    const double peak = std::floor(double(k) / (1 - x));
    if (!(peak < 1e15)) throw std::domain_error("certify: point too close to the edge of the disk");
    const long long top = std::max<long long>(k, (long long)peak);
    double best = 0;
    for (long long n = std::max<long long>(k, top - 1); n <= top + 1; ++n) best = std::max(best, binomialTermUp(n, k, x));
    return best;
}

struct Disk {
    double rho{1.5};
    std::size_t length{25};   // degree + 1

    [[nodiscard]] double weight(std::size_t n) const { double w = 1; for (std::size_t i = 0; i < n; ++i) w = mulUp(w, rho); return w; }
    // A lower bound of rho^n (a downward chain), for dividing by ||e_n|| = rho^n where an upper bound of the quotient is meant.
    [[nodiscard]] double weightLow(std::size_t n) const {
        double w = 1; for (std::size_t i = 0; i < n; ++i) w = numerics::roundDown(w * rho); return w;
    }
    [[nodiscard]] double norm(const Ball& f) const {
        double s = f.err, w = 1;
        for (const auto& x : f.a) { s = addUp(s, mulUp(x.mag(), w)); w = mulUp(w, rho); }
        return s;
    }
    [[nodiscard]] Ball zero() const { return Ball(length); }
    [[nodiscard]] Ball constant(Interval x) const { return Ball::constant(x, length); }
    [[nodiscard]] Ball variable() const { Ball b(length); b.a[1] = Interval(1); return b; }

    // Balls may be shorter than `length` (higher coefficients zero): constants have one coefficient.
    [[nodiscard]] Ball add(const Ball& f, const Ball& g) const {
        Ball r(std::max(f.a.size(), g.a.size()));
        for (std::size_t i = 0; i < f.a.size(); ++i) r.a[i] += f.a[i];
        for (std::size_t i = 0; i < g.a.size(); ++i) r.a[i] += g.a[i];
        r.err = addUp(f.err, g.err);
        return r;
    }
    [[nodiscard]] Ball sub(const Ball& f, const Ball& g) const { return add(f, scale(g, Interval(-1))); }
    [[nodiscard]] Ball scale(const Ball& f, Interval s) const {
        Ball r(f.a.size());
        for (std::size_t i = 0; i < f.a.size(); ++i) r.a[i] = f.a[i] * s;
        r.err = mulUp(f.err, s.mag());
        return r;
    }
    [[nodiscard]] Ball mul(const Ball& f, const Ball& g) const {
        Ball r(std::min(length, f.a.size() + g.a.size() - 1));
        double dropped = 0;
        for (std::size_t i = 0; i < f.a.size(); ++i)
            for (std::size_t j = 0; j < g.a.size(); ++j) {
                const Interval p = f.a[i] * g.a[j];
                if (i + j < r.a.size()) r.a[i + j] += p;
                else dropped = addUp(dropped, mulUp(p.mag(), weight(i + j)));
            }
        // (P+E)(Q+F) = PQ + PF + EQ + EF: bounded by ||f|| err_g + err_f ||g||.
        if (f.err > 0 || g.err > 0) r.err = addUp(mulUp(norm(f), g.err), mulUp(f.err, norm(g)));
        r.err = addUp(r.err, dropped);
        return r;
    }
    // f(w0), |w0| <= rho.
    [[nodiscard]] Interval eval(const Ball& f, Interval w0) const {
        if (!(w0.mag() <= rho)) throw std::domain_error("certify: evaluation outside the disk");
        Interval s = f.a.back();
        for (std::size_t i = f.a.size() - 1; i-- > 0;) s = s * w0 + f.a[i];
        return s + Interval(DD(0), f.err);
    }
    // f'(w0), |w0| < rho: the polynomial part exactly, the ball by binomialSup.
    [[nodiscard]] Interval evalDerivative(const Ball& f, Interval w0) const {
        Interval s = Interval(0);
        for (std::size_t i = f.a.size() - 1; i >= 1; --i) s = s * w0 + f.a[i] * Interval(double(i));
        const double e = f.err * binomialSup(1, w0.mag() / rho) / rho;
        return s + Interval(DD(0), up(e));
    }
    // f o q for ||q|| < rho: Horner on the polynomial part; ||E o q|| <= sum |e_n| ||q||^n <= err.
    [[nodiscard]] Ball compose(const Ball& f, const Ball& q) const {
        if (!(norm(q) < rho)) throw std::domain_error("certify: composition leaves the disk");
        Ball r = Ball::constant(f.a.back(), 1);
        for (std::size_t i = f.a.size() - 1; i-- > 0;) { r = mul(r, q); r.a[0] += f.a[i]; }
        r.err = addUp(r.err, f.err);
        return r;
    }
    // f' o q for ||q|| = r < rho.
    [[nodiscard]] Ball composeDerivative(const Ball& f, const Ball& q) const {
        const double nq = norm(q);
        if (!(nq < rho)) throw std::domain_error("certify: composition leaves the disk");
        Ball r = Ball::constant(Interval(0), 1);
        for (std::size_t i = f.a.size(); i-- > 1;) { r = mul(r, q); r.a[0] += f.a[i] * Interval(double(i)); }
        r.err = addUp(r.err, up(f.err * binomialSup(1, nq / rho) / rho));
        return r;
    }
    // f / (w + c0) for a function with f(-c0) = 0, 0 <= c0 < rho: synthetic division of the polynomial part, and
    // ||(E - E(-c0)) / (w + c0)|| <= ||E|| / (rho - c0).
    [[nodiscard]] Ball divideByRoot(const Ball& f, double c0) const {
        if (!(c0 >= 0 && c0 < rho)) throw std::domain_error("certify: root outside the disk");
        Ball q(std::max<std::size_t>(1, f.a.size() - 1));
        Interval carry(0);
        const Interval mc(-c0);
        for (std::size_t n = f.a.size() - 1; n-- > 0;) {   // q_n = f_{n+1} + (-c0) q_{n+1}
            carry = f.a[n + 1] + mc * carry;
            q.a[n] = carry;
        }
        q.err = up(f.err / numerics::roundDown(rho - c0));
        return q;
    }
};

}  // namespace dynsyslab::core::certify
