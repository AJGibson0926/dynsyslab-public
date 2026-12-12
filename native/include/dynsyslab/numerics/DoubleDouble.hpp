#pragma once
// Double-double arithmetic: an unevaluated sum hi + lo of two doubles with |lo| <= ulp(hi)/2, about 32 significant
// digits. Error-free transformations: TwoSum (Knuth, TAOCP vol. 2, 3rd ed., 1997, sec. 4.2.2) and TwoProduct with a
// fused multiply-add (Dekker 1971, Numer. Math. 18:224; Ogita, Rump & Oishi 2005, SIAM J. Sci. Comput. 26:1955).
// Operations follow the QD library (Hida, Li & Bailey 2001, Proc. ARITH-15, "Algorithms for quad-double precision
// floating point arithmetic"). Header only; used where double precision cannot resolve deep renormalization levels.
#include <cmath>

namespace dynsyslab::numerics {

struct DoubleDouble {
    double hi{0}, lo{0};
    constexpr DoubleDouble() = default;
    constexpr DoubleDouble(double h) : hi(h), lo(0) {}   // NOLINT: implicit from double by design
    constexpr DoubleDouble(double h, double l) : hi(h), lo(l) {}
    [[nodiscard]] double toDouble() const { return hi + lo; }
};

namespace dd_detail {
inline DoubleDouble quickTwoSum(double a, double b) { const double s = a + b; return {s, b - (s - a)}; }
inline DoubleDouble twoSum(double a, double b) {
    const double s = a + b, v = s - a;
    return {s, (a - (s - v)) + (b - v)};
}
inline DoubleDouble twoProd(double a, double b) { const double p = a * b; return {p, std::fma(a, b, -p)}; }
}  // namespace dd_detail

inline DoubleDouble operator+(DoubleDouble a, DoubleDouble b) {
    auto s = dd_detail::twoSum(a.hi, b.hi);
    auto t = dd_detail::twoSum(a.lo, b.lo);
    s.lo += t.hi;
    s = dd_detail::quickTwoSum(s.hi, s.lo);
    s.lo += t.lo;
    return dd_detail::quickTwoSum(s.hi, s.lo);
}
inline DoubleDouble operator-(DoubleDouble a) { return {-a.hi, -a.lo}; }
inline DoubleDouble operator-(DoubleDouble a, DoubleDouble b) { return a + (-b); }
inline DoubleDouble operator*(DoubleDouble a, DoubleDouble b) {
    auto p = dd_detail::twoProd(a.hi, b.hi);
    p.lo += a.hi * b.lo + a.lo * b.hi;
    return dd_detail::quickTwoSum(p.hi, p.lo);
}
inline DoubleDouble operator/(DoubleDouble a, DoubleDouble b) {   // long division, two correction steps
    const double q1 = a.hi / b.hi;
    DoubleDouble r = a - b * DoubleDouble(q1);
    const double q2 = r.hi / b.hi;
    r = r - b * DoubleDouble(q2);
    const double q3 = r.hi / b.hi;
    return dd_detail::quickTwoSum(q1, q2) + DoubleDouble(q3);
}
inline DoubleDouble& operator+=(DoubleDouble& a, DoubleDouble b) { return a = a + b; }
inline DoubleDouble& operator-=(DoubleDouble& a, DoubleDouble b) { return a = a - b; }
inline DoubleDouble& operator*=(DoubleDouble& a, DoubleDouble b) { return a = a * b; }
inline DoubleDouble& operator/=(DoubleDouble& a, DoubleDouble b) { return a = a / b; }
inline bool operator<(DoubleDouble a, DoubleDouble b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
inline bool operator>(DoubleDouble a, DoubleDouble b) { return b < a; }
inline DoubleDouble abs(DoubleDouble a) { return a.hi < 0 || (a.hi == 0 && a.lo < 0) ? -a : a; }
inline DoubleDouble sqrt(DoubleDouble a) {   // one Newton step on the double square root (Karp & Markstein 1997)
    if (a.hi <= 0) return DoubleDouble(0);
    const double x = 1 / std::sqrt(a.hi), ax = a.hi * x;
    const DoubleDouble r = a - dd_detail::twoProd(ax, ax);
    return dd_detail::twoSum(ax, r.hi * x * 0.5);
}

// pi to double-double (QD library constant).
inline constexpr DoubleDouble kDoubleDoublePi{3.141592653589793116e+00, 1.224646799147353207e-16};

// sin and cos by argument reduction modulo pi/2 and Taylor series (|r| <= pi/4, 27 terms suffice for 1e-32).
inline void sinCos(DoubleDouble x, DoubleDouble& s, DoubleDouble& c) {
    const DoubleDouble halfPi = kDoubleDoublePi * DoubleDouble(0.5);
    const double k = std::round((x / halfPi).toDouble());
    const DoubleDouble r = x - halfPi * DoubleDouble(k);
    const DoubleDouble r2 = r * r;
    DoubleDouble term = r, sinr = r, cosr = DoubleDouble(1), cterm = DoubleDouble(1);
    for (int n = 1; n <= 27; ++n) {
        cterm = -cterm * r2 / DoubleDouble(double((2 * n - 1) * (2 * n)));
        term = -term * r2 / DoubleDouble(double((2 * n) * (2 * n + 1)));
        cosr += cterm;
        sinr += term;
    }
    const int q = int(((long long)k % 4 + 4) % 4);
    switch (q) {
        case 0: s = sinr; c = cosr; break;
        case 1: s = cosr; c = -sinr; break;
        case 2: s = -sinr; c = -cosr; break;
        default: s = -cosr; c = sinr; break;
    }
}

}  // namespace dynsyslab::numerics
