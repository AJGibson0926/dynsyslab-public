#pragma once
// Turn numbers in the angular mode of the cascade certificate (CascadeCertificate.cpp). There x is compared modulo 2 pi, which is
// valid when P(x + 2 pi, v) = P(x, v) + (2 pi, 0), so a periodic orbit of the map on the cylinder lifts to an orbit with
// P^p(y) = y + (2 pi m, 0) for some number of turns m. Internal header, shared with the tests.
#include <dynsyslab/numerics/Interval.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::cascade {

// True when no point of `hull` is mapped into hull + (2 pi m, 0) with m != 0, given an enclosure `image` of P(hull) in the
// lift: (image - 2 pi m) misses hull in x or in v for every such m. Then every orbit of the map on the cylinder whose points
// have representatives in the hull is an orbit of the lift that stays in the hull, and a contraction of the lift on the hull
// has at most one periodic orbit there. Every m that could meet is tested, in outward-rounded interval arithmetic.
[[nodiscard]] inline bool returnsWithoutTurning(const numerics::IVec2& hull, const numerics::IVec2& image) {
    const bool vApart = image[1].hi < hull[1].lo || image[1].lo > hull[1].hi;
    if (vApart) return true;
    const double full = 6.283185307179586;   // 2 pi to double; the range of m below is widened by one turn either side
    if (!(image[0].hi - image[0].lo < 1e3 && hull[0].hi - hull[0].lo < 1e3))
        throw std::runtime_error("cascade certificate: an image wraps the circle many times");
    const long first = long(std::floor((image[0].lo - hull[0].hi) / full)) - 1;
    const long last = long(std::ceil((image[0].hi - hull[0].lo) / full)) + 1;
    for (long m = first; m <= last; ++m) {
        if (m == 0) continue;
        const numerics::Interval moved = image[0] - numerics::Interval(double(2 * m)) * numerics::piInterval();
        if (!(moved.hi < hull[0].lo || moved.lo > hull[0].hi)) return false;
    }
    return true;
}

}  // namespace dynsyslab::core::cascade
