#pragma once
// What the tracking certificates share (OnePairCertificate.cpp, LinearizedCertificate.cpp): the tube |nu| <= r about a target,
// found along rays, and the gains of a linear time-varying loop nu' = N(t) nu in the plane.
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

namespace dynsyslab::core::tube {

using Matrix2 = std::array<double, 4>;   // row-major

inline double norm(const Matrix2& M) {   // largest singular value
    const double a = M[0] * M[0] + M[2] * M[2], b = M[0] * M[1] + M[2] * M[3], c = M[1] * M[1] + M[3] * M[3];
    return std::sqrt((a + c) / 2 + std::sqrt((a - c) * (a - c) / 4 + b * b));
}
inline Matrix2 product(const Matrix2& A, const Matrix2& B) {
    return {A[0] * B[0] + A[1] * B[2], A[0] * B[1] + A[1] * B[3], A[2] * B[0] + A[3] * B[2], A[2] * B[1] + A[3] * B[3]};
}

inline bool inside(const std::vector<double>& lower, const std::vector<double>& upper, const std::vector<double>& x) {
    for (std::size_t j = 0; j < x.size(); ++j)
        if ((j < lower.size() && x[j] < lower[j]) || (j < upper.size() && x[j] > upper[j]) || !std::isfinite(x[j])) return false;
    return true;
}

// The distance along a ray at which `size` (|nu| there, infinite outside the trusted domain) reaches `radius`, bracketed from
// `guess` and bisected; -1 when the domain ends first.
inline double reach(const std::function<double(double)>& size, double radius, double guess) {
    double hi = guess > 0 ? guess : 1e-4, lo;
    if (size(hi) < radius) {
        lo = hi;
        for (int k = 0;; ++k) { hi *= 2; if (size(hi) >= radius) break; lo = hi; if (k == 60) return -1.0; }
    } else {
        if (!std::isfinite(size(hi))) { lo = 0; } else lo = hi / 2;
        for (int k = 0; lo > 0 && size(lo) >= radius; ++k) { hi = lo; lo /= 2; if (k == 60) return -1.0; }
    }
    for (int k = 0; k < 30; ++k) { const double mid = 0.5 * (lo + hi); (size(mid) < radius ? lo : hi) = mid; }
    return std::isfinite(size(hi)) ? hi : -1.0;
}

// The transition matrices Phi(t_{k+1}, t_k) of nu' = N(t) nu over `steps` equal steps, by RK4.
inline std::vector<Matrix2> transitions(const std::function<Matrix2(double)>& N, double start, double stop, std::size_t steps) {
    const double h = (stop - start) / double(steps);
    std::vector<Matrix2> out;
    out.reserve(steps);
    auto before = N(start);
    for (std::size_t k = 0; k < steps; ++k) {
        const double t = start + h * double(k);
        const auto middle = N(t + h / 2), after = N(k + 1 == steps ? stop : t + h);
        const auto ahead = [](const Matrix2& K, double s) { return Matrix2{1 + s * K[0], s * K[1], s * K[2], 1 + s * K[3]}; };
        const auto k2 = product(middle, ahead(before, h / 2)), k3 = product(middle, ahead(k2, h / 2)), k4 = product(after, ahead(k3, h));
        Matrix2 P{1, 0, 0, 1};
        for (int i = 0; i < 4; ++i) P[i] += h / 6 * (before[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        out.push_back(P);
        before = after;
    }
    return out;
}

struct Gains {
    double integral{};   // G = sup_t of the integral of |Phi(t, s)| over s from the start to t
    double peak{1};      // K = sup_t |Phi(t, start)|
    double decay{};      // -log|Phi(stop, start)| / (stop - start)
};
// Phi(t, s) is built backwards from s = t, one step at a time, so nothing is inverted and a fast and a slow rate do not mix.
inline Gains gains(const std::vector<Matrix2>& steps, double h) {
    Gains out;
    Matrix2 forward{1, 0, 0, 1};
    double logarithm = 0;
    for (std::size_t k = 0; k < steps.size(); ++k) {
        forward = product(steps[k], forward);
        const double size = norm(forward);
        out.peak = std::max(out.peak, std::exp(logarithm) * size);
        if (size > 0) { for (double& v : forward) v /= size; logarithm += std::log(size); }
        Matrix2 back{1, 0, 0, 1};
        double integral = 0, previous = 1;
        for (std::size_t j = k + 1; j-- > 0;) {
            back = product(back, steps[j]);
            const double now = norm(back);
            integral += 0.5 * h * (previous + now);
            previous = now;
            if (now < 1e-12 || !std::isfinite(integral)) break;
        }
        out.integral = std::max(out.integral, integral);
        if (!std::isfinite(integral)) break;
    }
    out.decay = steps.empty() ? 0 : -logarithm / (h * double(steps.size()));
    return out;
}

}  // namespace dynsyslab::core::tube
