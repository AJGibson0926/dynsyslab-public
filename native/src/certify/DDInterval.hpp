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
#include <stdexcept>
#include <string>
#include <utility>

namespace dynsyslab::core::certify {

using DD = numerics::DoubleDouble;

namespace dd_bound {
inline constexpr double kEps = 7.888609052210118e-31;   // 2^-100
inline constexpr double kTiny = 1e-300;                 // underflow guard
inline double up(double x) { return numerics::roundUp(x); }
inline double absUp(const DD& x) { return up(std::abs(x.hi) + std::abs(x.lo)); }
}  // namespace dd_bound

// The midpoint type M is a parameter: IntervalT<M> needs the MidTraits<M> below (the rounding bound of one + - * / and a
// conversion to binary64). Interval = IntervalT<DD> is the type of every existing certificate; IntervalT<WideMid> (256-bit
// midpoints, certify/WideMid.hpp) reaches 1e-70 where double-double stops near 1e-27 along the composition of the
// fixed-point map (QUOTIENT_SPECTRUM.md).
template <class M> struct MidTraits;
template <> struct MidTraits<DD> {
    static constexpr double eps = dd_bound::kEps;                       // |fl(a op b) - a op b| <= eps |a op b| (sum: eps (|a|+|b|))
    static double approx(const DD& x) { return x.hi + x.lo; }          // nearest binary64 (to within one ulp)
    static double absUp(const DD& x) { return dd_bound::absUp(x); }
    static double down(const DD& x) { return numerics::roundDown(x.hi + x.lo); }
    static double up(const DD& x) { return numerics::roundUp(x.hi + x.lo); }
    static bool isZero(const DD& x) { return x.hi == 0 && x.lo == 0; }
};

template <class M> struct IntervalT {
    using Tr = MidTraits<M>;
    M m{};
    double r{0};
    IntervalT() = default;
    IntervalT(double x) : m(x) {}                                      // NOLINT: a point is an interval
    IntervalT(M x, double radius = 0) : m(std::move(x)), r(radius) {}  // NOLINT
    IntervalT(double a, double b) {                                    // the hull of [a, b]
        m = (M(a) + M(b)) * M(0.5);
        const double half = Tr::absUp((M(b) - M(a)) * M(0.5));
        r = dd_bound::up(half + Tr::eps * (std::abs(a) + std::abs(b)) + dd_bound::kTiny);
    }
    [[nodiscard]] double mid() const { return Tr::approx(m); }
    [[nodiscard]] double mag() const { return dd_bound::up(Tr::absUp(m) + r); }
    [[nodiscard]] double lower() const { return numerics::roundDown(Tr::down(m) - r); }
    [[nodiscard]] double upper() const { return numerics::roundUp(Tr::up(m) + r); }
    [[nodiscard]] bool isZero() const { return Tr::isZero(m) && r == 0; }
    [[nodiscard]] bool contains(double x) const { return std::abs(Tr::approx(m - M(x))) <= r * (1 - 1e-15); }
    [[nodiscard]] numerics::Interval toDouble() const { return {lower(), upper()}; }

    friend IntervalT operator+(const IntervalT& a, const IntervalT& b) {
        M s = a.m + b.m;
        const double rad = dd_bound::up(dd_bound::up(a.r + b.r) + dd_bound::up(Tr::eps * dd_bound::up(Tr::absUp(a.m) + Tr::absUp(b.m))) + dd_bound::kTiny);
        return {std::move(s), rad};
    }
    friend IntervalT operator-(const IntervalT& a) { return {-a.m, a.r}; }
    friend IntervalT operator-(const IntervalT& a, const IntervalT& b) { return a + (-b); }
    friend IntervalT operator*(const IntervalT& a, const IntervalT& b) {
        M p = a.m * b.m;
        const double ma = Tr::absUp(a.m), mb = Tr::absUp(b.m);
        double r = dd_bound::up(dd_bound::up(ma * b.r) + dd_bound::up(a.r * mb));
        r = dd_bound::up(r + dd_bound::up(a.r * b.r));
        r = dd_bound::up(r + dd_bound::up(Tr::eps * dd_bound::up(ma * mb)) + dd_bound::kTiny);
        return {std::move(p), r};
    }
    friend IntervalT inverse(const IntervalT& b) {
        const double mb = std::abs(Tr::approx(b.m));
        const double low = numerics::roundDown(numerics::roundDown(mb * (1 - 1e-15)) - b.r);
        if (!(low > 0)) throw std::domain_error("certify: division by an interval containing zero");
        M q = M(1) / b.m;
        // |1/x - 1/m| <= r / (|m| (|m| - r)); the quotient is within eps |q| (double-double: after its correction steps).
        const double r = dd_bound::up(dd_bound::up(b.r / numerics::roundDown(numerics::roundDown(mb * (1 - 1e-15)) * low)) + dd_bound::up(Tr::eps * Tr::absUp(q)) + dd_bound::kTiny);
        return {std::move(q), r};
    }
    friend IntervalT operator/(const IntervalT& a, const IntervalT& b) { return a * inverse(b); }
    friend IntervalT& operator+=(IntervalT& a, const IntervalT& b) { return a = a + b; }
    friend IntervalT& operator-=(IntervalT& a, const IntervalT& b) { return a = a - b; }
    friend IntervalT& operator*=(IntervalT& a, const IntervalT& b) { return a = a * b; }
};
using Interval = IntervalT<DD>;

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
