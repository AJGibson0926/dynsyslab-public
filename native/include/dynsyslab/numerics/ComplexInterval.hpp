#pragma once
// Rectangular complex interval arithmetic: z = re + i im with re, im enclosed by numerics::Interval (outward rounding, its
// library-accuracy assumption for sin, cos and exp applies). The rectangular form is the one of Moore, Kearfott & Cloud,
// Introduction to Interval Analysis (SIAM 2009, sec. 9.4); sin and cos of a complex box use
// sin(a + ib) = sin a cosh b + i cos a sinh b and cos(a + ib) = cos a cosh b - i sin a sinh b, each factor enclosed separately.
// Header-only; used by the Fourier models (FourierModel.hpp) and the complex period-map integrator (core/ComplexPeriodMap.hpp).
#include <dynsyslab/numerics/Interval.hpp>

#include <array>
#include <cmath>
#include <complex>

namespace dynsyslab::numerics {

struct CInterval {
    Interval re{}, im{};
    CInterval() = default;
    CInterval(Interval r, Interval i = Interval(0)) : re(r), im(i) {}   // NOLINT: a real interval is a complex one
    CInterval(double r) : re(r), im(0) {}                               // NOLINT: a real point
    CInterval(std::complex<double> z) : re(z.real()), im(z.imag()) {}   // NOLINT: a complex point
    // An upper bound of |z| over the box (sqrt is correctly rounded).
    [[nodiscard]] double magUpper() const {
        const double r = re.mag(), i = im.mag();
        return roundUp(std::sqrt(roundUp(roundUp(r * r) + roundUp(i * i))));
    }
    [[nodiscard]] std::complex<double> mid() const { return {re.mid(), im.mid()}; }
};

inline CInterval operator+(const CInterval& a, const CInterval& b) { return {a.re + b.re, a.im + b.im}; }
inline CInterval operator-(const CInterval& a, const CInterval& b) { return {a.re - b.re, a.im - b.im}; }
inline CInterval operator-(const CInterval& a) { return {-a.re, -a.im}; }
inline CInterval operator*(const CInterval& a, const CInterval& b) {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
inline CInterval operator/(const CInterval& a, const CInterval& b) {   // needs 0 outside b
    const Interval d = b.re * b.re + b.im * b.im;
    return {(a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d};
}
inline CInterval conj(const CInterval& a) { return {a.re, -a.im}; }
inline CInterval operator*(Interval s, const CInterval& a) { return {s * a.re, s * a.im}; }
inline CInterval& operator+=(CInterval& a, const CInterval& b) { return a = a + b; }
inline CInterval& operator-=(CInterval& a, const CInterval& b) { return a = a - b; }

inline Interval sqr(Interval x) { const Interval p = x * x; return {std::max(0.0, p.lo), p.hi}; }
// Upper bound of |z - mid| over the box (the radius of the disc about the midpoint that contains the box).
inline double radius(const CInterval& z) {
    const std::complex<double> m = z.mid();
    return CInterval{z.re - Interval(m.real()), z.im - Interval(m.imag())}.magUpper();
}
// The box of the disc |z - c| <= r.
inline CInterval disc(std::complex<double> c, double r) {
    return {Interval(roundDown(c.real() - r), roundUp(c.real() + r)), Interval(roundDown(c.imag() - r), roundUp(c.imag() + r))};
}
inline CInterval hull(const CInterval& a, const CInterval& b) { return {hull(a.re, b.re), hull(a.im, b.im)}; }
inline bool interiorSubset(const CInterval& a, const CInterval& b) { return interiorSubset(a.re, b.re) && interiorSubset(a.im, b.im); }
inline CInterval inflate(const CInterval& a, double relative, double absolute) {
    return {inflate(a.re, relative, absolute), inflate(a.im, relative, absolute)};
}
inline Interval coshI(Interval b) { const Interval e = exp(b), f = exp(-b); return Interval(0.5) * (e + f); }
inline Interval sinhI(Interval b) { const Interval e = exp(b), f = exp(-b); return Interval(0.5) * (e - f); }
inline CInterval sin(const CInterval& z) { return {sin(z.re) * coshI(z.im), cos(z.re) * sinhI(z.im)}; }
inline CInterval cos(const CInterval& z) { return {cos(z.re) * coshI(z.im), -(sin(z.re) * sinhI(z.im))}; }

using CVec2 = std::array<CInterval, 2>;
using CMat2 = std::array<CInterval, 4>;              // row-major
using PointCMat2 = std::array<std::complex<double>, 4>;

inline CMat2 multiply(const CMat2& a, const CMat2& b) {
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}
inline CMat2 enclose(const PointCMat2& m) { return {CInterval(m[0]), CInterval(m[1]), CInterval(m[2]), CInterval(m[3])}; }
inline CVec2 multiply(const CMat2& a, const CVec2& v) { return {a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]}; }
inline PointCMat2 midpoint(const CMat2& m) { return {m[0].mid(), m[1].mid(), m[2].mid(), m[3].mid()}; }
// Enclosure of the inverse of a point complex 2x2 matrix.
inline CMat2 inverseEnclosure(const PointCMat2& m) {
    const CInterval det = CInterval(m[0]) * CInterval(m[3]) - CInterval(m[1]) * CInterval(m[2]);
    const CInterval inv = CInterval(1.0) / det;
    return {CInterval(m[3]) * inv, -(CInterval(m[1]) * inv), -(CInterval(m[2]) * inv), CInterval(m[0]) * inv};
}

}  // namespace dynsyslab::numerics
