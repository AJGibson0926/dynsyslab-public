#pragma once
// One step of the map families of core/MapCascade.hpp in double-double, with the derivatives Newton's method needs for flips
// (Jacobian, d/da, and the derivatives of the Jacobian in the state and in a). Internal to MapCascade.cpp and
// CascadeAnalysis.cpp; not a public API.
#include <dynsyslab/core/MapCascade.hpp>

#include <array>
#include <cmath>
#include <cstddef>

namespace dynsyslab::core::detail::mapcascade {

using DD = DoubleDouble;
constexpr std::size_t kMax = 2;   // largest state dimension
using Vec = std::array<DD, kMax>;
using Mat = std::array<std::array<DD, kMax>, kMax>;

// One step with the derivatives needed by Newton's method for flips: Jacobian J, df/da, dJ/dz_k and dJ/da.
struct Eval {
    Vec z{}, fa{};
    Mat J{}, dJda{};
    std::array<Mat, kMax> dJdz{};
};

[[nodiscard]] Eval evaluate(const MapFamily& f, const Vec& z, DD a);

[[nodiscard]] inline DD det2(const Mat& m, std::size_t d) { return d == 1 ? m[0][0] : m[0][0] * m[1][1] - m[0][1] * m[1][0]; }
[[nodiscard]] inline double mag(DD v) { return std::abs(v.toDouble()); }

// A difference of states, the angle (standard map's x) reduced modulo 2 pi.
[[nodiscard]] DD difference(const MapFamily& f, DD d, std::size_t i);

}  // namespace dynsyslab::core::detail::mapcascade
