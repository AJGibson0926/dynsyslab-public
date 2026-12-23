#pragma once
// Interval arithmetic with outward rounding (Moore, Kearfott & Cloud, Introduction to Interval Analysis, SIAM 2009, ch. 2-4).
// Each result is widened by one ulp on each side after the round-to-nearest operation, which encloses the
// exact result of +, -, *, /, sqrt. sin, cos, exp and log widen the library value by 4 ulps (sin and cos also add the extrema the
// interval contains); this assumes the C library's sin, cos, exp and log are accurate to within 4 ulps (true of the common libraries by a wide margin, but
// not a proved property: a proof that relies on it says so). Header-only.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace dynsyslab::numerics {

// The next double above and below: the value of std::nextafter towards an infinity (tested), without its library call. Doubles of
// one sign are ordered like their bit patterns (IEEE 754-2019, sec. 3.4), so the neighbour is one step in the integer.
inline double roundUp(double x) {
    if (!(x < std::numeric_limits<double>::infinity())) return x;   // +infinity and NaN
    x += 0.0;                                                       // -0 becomes +0
    std::int64_t bits;
    std::memcpy(&bits, &x, sizeof bits);
    bits += 1 | (bits >> 63);                                       // away from zero when positive, towards it when negative
    std::memcpy(&x, &bits, sizeof bits);
    return x;
}
inline double roundDown(double x) { return -roundUp(-x); }

struct Interval {
    double lo{}, hi{};
    Interval() = default;
    Interval(double x) : lo(x), hi(x) {}   // NOLINT: a point is an interval
    Interval(double a, double b) : lo(a), hi(b) {
        if (!(a <= b)) throw std::invalid_argument("interval with lo > hi or NaN");
    }
    [[nodiscard]] double mid() const { return 0.5 * lo + 0.5 * hi; }
    [[nodiscard]] double width() const { return roundUp(hi - lo); }
    [[nodiscard]] double mag() const { return std::max(std::abs(lo), std::abs(hi)); }
    [[nodiscard]] bool contains(double x) const { return lo <= x && x <= hi; }
};

inline Interval operator+(Interval a, Interval b) { return {roundDown(a.lo + b.lo), roundUp(a.hi + b.hi)}; }
inline Interval operator-(Interval a, Interval b) { return {roundDown(a.lo - b.hi), roundUp(a.hi - b.lo)}; }
inline Interval operator-(Interval a) { return {-a.hi, -a.lo}; }
inline Interval operator*(Interval a, Interval b) {
    const double p = a.lo * b.lo, q = a.lo * b.hi, r = a.hi * b.lo, s = a.hi * b.hi;
    return {roundDown(std::min(std::min(std::min(p, q), r), s)), roundUp(std::max(std::max(std::max(p, q), r), s))};
}
inline Interval operator/(Interval a, Interval b) {
    if (b.lo <= 0 && b.hi >= 0) throw std::domain_error("interval division by an interval containing zero");
    return a * Interval(roundDown(1 / b.hi), roundUp(1 / b.lo));
}
inline Interval& operator+=(Interval& a, Interval b) { return a = a + b; }
inline Interval& operator-=(Interval& a, Interval b) { return a = a - b; }
inline Interval& operator*=(Interval& a, Interval b) { return a = a * b; }

inline Interval hull(Interval a, Interval b) { return {std::min(a.lo, b.lo), std::max(a.hi, b.hi)}; }
// a lies in the interior of b
inline bool interiorSubset(Interval a, Interval b) { return b.lo < a.lo && a.hi < b.hi; }
inline Interval inflate(Interval a, double relative, double absolute) {
    const double r = relative * (a.hi - a.lo) + absolute;
    return {roundDown(a.lo - r), roundUp(a.hi + r)};
}

// pi enclosed: the double nearest pi lies below it.
inline Interval piInterval() { return {3.141592653589793, roundUp(3.141592653589793)}; }

namespace detail {
inline double widen(double x, int ulps, bool up) { for (int i = 0; i < ulps; ++i) x = up ? roundUp(x) : roundDown(x); return x; }
// True when some point c + 2 pi k (k integer) may lie in [lo, hi]; conservative in the rounding of pi.
inline bool mayContainShift(double lo, double hi, double c) {
    const double twoPi = 6.283185307179586, slack = 1e-15 * (1 + std::max(std::abs(lo), std::abs(hi)));
    const double k = std::ceil((lo - c - slack) / twoPi);
    return c + twoPi * k <= hi + slack + 1e-15 * std::abs(k);
}
}  // namespace detail

inline Interval sin(Interval x) {
    if (x.hi - x.lo >= 6.283185307179586) return {-1, 1};
    const double a = std::sin(x.lo), b = std::sin(x.hi);
    double lo = std::max(-1.0, detail::widen(std::min(a, b), 4, false));
    double hi = std::min(1.0, detail::widen(std::max(a, b), 4, true));
    if (detail::mayContainShift(x.lo, x.hi, 1.5707963267948966)) hi = 1;
    if (detail::mayContainShift(x.lo, x.hi, -1.5707963267948966)) lo = -1;
    return {lo, hi};
}
inline Interval cos(Interval x) {
    if (x.hi - x.lo >= 6.283185307179586) return {-1, 1};
    const double a = std::cos(x.lo), b = std::cos(x.hi);
    double lo = std::max(-1.0, detail::widen(std::min(a, b), 4, false));
    double hi = std::min(1.0, detail::widen(std::max(a, b), 4, true));
    if (detail::mayContainShift(x.lo, x.hi, 0.0)) hi = 1;
    if (detail::mayContainShift(x.lo, x.hi, 3.141592653589793)) lo = -1;
    return {lo, hi};
}

inline Interval exp(Interval x) {   // increasing
    return {std::max(0.0, detail::widen(std::exp(x.lo), 4, false)), detail::widen(std::exp(x.hi), 4, true)};
}
// sqrt is correctly rounded (IEEE 754), so one ulp encloses it; log widens by 4 ulps under the library assumption above.
inline Interval sqrt(Interval x) {   // increasing; needs x >= 0
    if (x.lo < 0) throw std::domain_error("interval sqrt of a possibly negative interval");
    return {std::max(0.0, roundDown(std::sqrt(x.lo))), roundUp(std::sqrt(x.hi))};
}
inline Interval log(Interval x) {    // increasing; needs x > 0
    if (!(x.lo > 0)) throw std::domain_error("interval log of a possibly nonpositive interval");
    return {detail::widen(std::log(x.lo), 4, false), detail::widen(std::log(x.hi), 4, true)};
}
inline Interval abs(Interval x) {
    if (x.lo >= 0) return x;
    if (x.hi <= 0) return -x;
    return {0, std::max(-x.lo, x.hi)};
}
inline Interval intersect(Interval a, Interval b) {
    if (a.hi < b.lo || b.hi < a.lo) throw std::domain_error("disjoint interval enclosures of one quantity");
    return {std::max(a.lo, b.lo), std::min(a.hi, b.hi)};
}

using IVec2 = std::array<Interval, 2>;
using IMat2 = std::array<Interval, 4>;   // row-major
using Mat2 = std::array<double, 4>;

inline IMat2 multiply(const IMat2& a, const IMat2& b) {
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}
inline IMat2 multiply(const IMat2& a, const Mat2& b) {
    return multiply(a, IMat2{Interval(b[0]), Interval(b[1]), Interval(b[2]), Interval(b[3])});
}
inline IVec2 multiply(const IMat2& a, const IVec2& v) { return {a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]}; }
// Enclosure of the inverse of a point 2x2 matrix.
inline IMat2 inverseEnclosure(const Mat2& m) {
    const Interval det = Interval(m[0]) * m[3] - Interval(m[1]) * m[2];
    return {Interval(m[3]) / det, -Interval(m[1]) / det, -Interval(m[2]) / det, Interval(m[0]) / det};
}
inline Mat2 midpoint(const IMat2& m) { return {m[0].mid(), m[1].mid(), m[2].mid(), m[3].mid()}; }

}  // namespace dynsyslab::numerics
