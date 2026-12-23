#pragma once
// Wide fixed-point arithmetic for the quotient-eigenvalue certificate (core/QuotientSpectrum.hpp). Midpoints are integers
// scaled by 2^-256 (a bit more than 77 digits), radii are binary64 numbers inflated outward after every operation, in the
// style of Rump's midpoint-radius arithmetic (Rump 1999, BIT 39:534). The quantities of the certificate run from 1 down to
// lambda^61 ~ 5e-25 while d_61 ~ 2e-8 must be resolved against them, so double-double (1e-32) is not enough.
// Rounding: a floor shift loses less than one unit (2^-256) per product; every radius carries kUlp = 2^-250 per product,
// a margin of 64 over that loss (and over the half unit of every conversion from a real number).
#include <boost/multiprecision/cpp_int.hpp>

#include <cmath>
#include <cstdint>

namespace dynsyslab::core::quotient {

namespace bmp = boost::multiprecision;
using Fx = bmp::number<bmp::cpp_int_backend<1280, 1280, bmp::signed_magnitude, bmp::unchecked, void>>;

inline constexpr unsigned kShift = 256;
inline constexpr double kInflate = 1 + 1e-10;    // outward inflation of every radius sum (a few float roundings each)
inline constexpr double kAbsPad = 1 + 1e-14;     // upper bound of a conversion Fx -> double (relative error <= 2^-52)

inline double ulpBound() { return std::ldexp(1.0, -250); }
inline Fx fxOne() { return Fx(1) << kShift; }

// floor(x / 2^s) for either sign.
inline Fx floorShift(const Fx& x, unsigned s) {
    if (x.sign() >= 0) return x >> s;
    const Fx mask = (Fx(1) << s) - 1;
    return -((-x + mask) >> s);
}
inline Fx fxMul(const Fx& a, const Fx& b) { return floorShift(a * b, kShift); }

// The nearest fixed-point number to a binary64 value (exact whenever the value is a multiple of 2^-256).
inline Fx fxFromDouble(double x) {
    if (x == 0) return Fx(0);
    int e = 0;
    const double m = std::frexp(x, &e);
    const auto mant = static_cast<std::int64_t>(std::ldexp(m, 53));
    const int sh = int(kShift) + e - 53;
    if (sh >= 0) return Fx(mant) << unsigned(sh);
    const unsigned t = unsigned(-sh);
    return floorShift(Fx(mant) * 2 + (Fx(1) << t), t + 1);   // floor(mant / 2^t + 1/2)
}
// x / 2^256 as a double (correct to 2^-52 relative).
inline double fxToDouble(const Fx& x) { return std::ldexp(x.convert_to<double>(), -int(kShift)); }
// An upper bound of |x| / 2^256.
inline double fxAbs(const Fx& x) { return std::abs(fxToDouble(x)) * kAbsPad; }
// round(num * 2^256 / den) for positive integers.
inline Fx fxRational(long long num, long long den) {
    Fx a = (Fx(num) << kShift) * 2 + den;
    return a / (Fx(den) * 2);
}

// Complex ball (re + i im) / 2^256 with radius r.
struct CBall {
    Fx re{0}, im{0};
    double r{0};
    CBall() = default;
    explicit CBall(Fx a, Fx b = Fx(0), double rad = 0) : re(std::move(a)), im(std::move(b)), r(rad) {}
    [[nodiscard]] double mag() const { return std::hypot(fxToDouble(re), fxToDouble(im)) * (1 + 1e-14) + r; }
};
inline CBall operator+(const CBall& a, const CBall& b) { return CBall(a.re + b.re, a.im + b.im, (a.r + b.r) * kInflate); }
inline CBall operator-(const CBall& a, const CBall& b) { return CBall(a.re - b.re, a.im - b.im, (a.r + b.r) * kInflate); }
inline CBall operator*(const CBall& a, const CBall& b) {
    const double ma = std::hypot(fxToDouble(a.re), fxToDouble(a.im)) * (1 + 1e-14);
    const double mb = std::hypot(fxToDouble(b.re), fxToDouble(b.im)) * (1 + 1e-14);
    return CBall(floorShift(a.re * b.re - a.im * b.im, kShift), floorShift(a.re * b.im + a.im * b.re, kShift),
                 (ma * b.r + a.r * mb + a.r * b.r + 2 * ulpBound()) * kInflate);
}
inline CBall scaleBy(const CBall& a, long long k) { return CBall(a.re * k, a.im * k, a.r * double(std::llabs(k))); }

}  // namespace dynsyslab::core::quotient
