#pragma once
// A 256-bit binary floating-point midpoint for the interval type of DDInterval.hpp (IntervalT<WideMid>), so that the
// certificates of the renormalization operator can run past the 1e-27 floor of double-double: the fixed point of the
// period-doubling operator is certified to 1e-70 and below (WideFixedPoint.hpp), which the quotient-spectrum certificate
// needs near n = 61 (QUOTIENT_SPECTRUM.md). Rounding is to nearest, so one + - * / has relative error at most 2^-256; the
// bound carried is 2^-250, a margin of 64 (Rump 1999, BIT 39:534, midpoint-radius arithmetic; Moore 1966).
#include "DDInterval.hpp"

#include <boost/multiprecision/cpp_bin_float.hpp>

namespace dynsyslab::core::certify {

using WideMid = boost::multiprecision::number<boost::multiprecision::backends::cpp_bin_float<256, boost::multiprecision::backends::digit_base_2, void, std::int32_t, -100000, 100000>,
                                              boost::multiprecision::et_off>;

template <> struct MidTraits<WideMid> {
    static constexpr double eps = 6.904e-76;                            // 2^-250 (round to nearest gives 2^-256)
    static double approx(const WideMid& x) { return x.convert_to<double>(); }
    // Upper bound of |x|: the conversion to binary64 has relative error at most 2^-53; 1 + 2^-51 covers it with margin.
    static double absUp(const WideMid& x) { return dd_bound::up(std::abs(x.convert_to<double>()) * (1 + 4.5e-16)); }
    static double down(const WideMid& x) { return numerics::roundDown(x.convert_to<double>() - std::abs(x.convert_to<double>()) * 4.5e-16); }
    static double up(const WideMid& x) { return numerics::roundUp(x.convert_to<double>() + std::abs(x.convert_to<double>()) * 4.5e-16); }
    static bool isZero(const WideMid& x) { return x.is_zero(); }
};
using WideInterval = IntervalT<WideMid>;

}  // namespace dynsyslab::core::certify
