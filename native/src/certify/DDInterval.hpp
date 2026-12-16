#pragma once
// Midpoint-radius intervals with a double-double midpoint (about 31 digits) and an upward-rounded double radius, for the
// renormalization certificates: forward error growth in the cohomological equations of the manifold costs several digits
// per degree, more than double intervals can afford. Rigour follows Rump's midpoint-radius arithmetic (Rump 1999, BIT
// 39:534, "Fast and parallel interval arithmetic"); the rounding error of each double-double operation is bounded by
// 2^-100 (|a| + |b|) for sums and 2^-100 |a b| for products, a margin of 16-32 over the error analysis of the QD
// algorithms (Hida, Li & Bailey 2001; Joldes, Muller & Popescu 2017, ACM TOMS 44:15, give 3u^2 and 4u^2, u = 2^-53).
#include <dynsyslab/numerics/DoubleDouble.hpp>
#include <dynsyslab/numerics/Interval.hpp>

#include <cmath>
#include <string>

namespace dynsyslab::core::certify {

using DD = numerics::DoubleDouble;

namespace dd_bound {
inline constexpr double kEps = 7.888609052210118e-31;   // 2^-100
inline constexpr double kTiny = 1e-300;                 // underflow guard
inline double up(double x) { return numerics::roundUp(x); }
inline double absUp(const DD& x) { return up(std::abs(x.hi) + std::abs(x.lo)); }
}  // namespace dd_bound

struct Interval {
    DD m{};
    double r{0};
    Interval() = default;
    Interval(double x) : m(x) {}                                      // NOLINT: a point is an interval
    Interval(DD x, double radius = 0) : m(x), r(radius) {}            // NOLINT
    Interval(double a, double b) {                                    // the hull of [a, b]
        m = (DD(a) + DD(b)) * DD(0.5);
        const double half = dd_bound::absUp((DD(b) - DD(a)) * DD(0.5));
        r = dd_bound::up(half + dd_bound::kEps * (std::abs(a) + std::abs(b)) + dd_bound::kTiny);
    }
    [[nodiscard]] double mid() const { return m.hi + m.lo; }
    [[nodiscard]] double mag() const { return dd_bound::up(dd_bound::absUp(m) + r); }
    [[nodiscard]] double lower() const { return numerics::roundDown(numerics::roundDown(m.hi + m.lo) - r); }
    [[nodiscard]] double upper() const { return numerics::roundUp(numerics::roundUp(m.hi + m.lo) + r); }
    [[nodiscard]] bool isZero() const { return m.hi == 0 && m.lo == 0 && r == 0; }
    [[nodiscard]] bool contains(double x) const { return std::abs((m - DD(x)).hi) <= r * (1 - 1e-15); }
    [[nodiscard]] numerics::Interval toDouble() const { return {lower(), upper()}; }
};

inline Interval operator+(const Interval& a, const Interval& b) {
    using namespace dd_bound;
    const DD s = a.m + b.m;
    return {s, up(up(a.r + b.r) + up(kEps * up(absUp(a.m) + absUp(b.m))) + kTiny)};
}
inline Interval operator-(const Interval& a) { return {-a.m, a.r}; }
inline Interval operator-(const Interval& a, const Interval& b) { return a + (-b); }
inline Interval operator*(const Interval& a, const Interval& b) {
    using namespace dd_bound;
    const DD p = a.m * b.m;
    const double ma = absUp(a.m), mb = absUp(b.m);
    double r = up(up(ma * b.r) + up(a.r * mb));
    r = up(r + up(a.r * b.r));
    r = up(r + up(kEps * up(ma * mb)) + kTiny);
    return {p, r};
}
inline Interval inverse(const Interval& b) {
    using namespace dd_bound;
    const double mb = std::abs(b.m.hi + b.m.lo);
    const double low = numerics::roundDown(numerics::roundDown(mb * (1 - 1e-15)) - b.r);
    if (!(low > 0)) throw std::domain_error("certify: division by an interval containing zero");
    const DD q = DD(1) / b.m;
    // |1/x - 1/m| <= r / (|m| (|m| - r)); the double-double quotient is within 2^-100 |q| after its correction steps.
    const double r = up(up(b.r / numerics::roundDown(numerics::roundDown(mb * (1 - 1e-15)) * low)) + up(kEps * absUp(q)) + kTiny);
    return {q, r};
}
inline Interval operator/(const Interval& a, const Interval& b) { return a * inverse(b); }
inline Interval& operator+=(Interval& a, const Interval& b) { return a = a + b; }
inline Interval& operator-=(Interval& a, const Interval& b) { return a = a - b; }
inline Interval& operator*=(Interval& a, const Interval& b) { return a = a * b; }

// mid +- rad in decimal, about 30 digits (for reports; the radius printed is rounded up).
inline std::string decimal(const Interval& x, int digits = 30) {
    DD v = x.m;
    std::string sign = v.hi < 0 ? "-" : "";
    if (v.hi < 0) v = -v;
    int e = 0;
    if (v.hi != 0) { e = int(std::floor(std::log10(v.hi))); DD p(1); const DD ten(10);
        for (int i = 0; i < std::abs(e); ++i) p = p * ten;
        v = e >= 0 ? v / p : v * p;
        while (v.hi >= 10) { v = v / ten; ++e; }
        while (v.hi < 1) { v = v * ten; --e; } }
    std::string s;
    for (int i = 0; i < digits; ++i) {
        int d = int(std::floor(v.hi));
        if (v.hi - d + v.lo < 0) --d;
        d = std::max(0, std::min(9, d));
        s += char('0' + d);
        if (i == 0) s += '.';
        v = (v - DD(double(d))) * DD(10);
    }
    char rad[32];
    std::snprintf(rad, sizeof rad, "%.2e", x.r * 1.01 + 1e-31 * std::abs(x.m.hi));
    return sign + s + "e" + std::to_string(e) + " +- " + rad;
}

}  // namespace dynsyslab::core::certify
