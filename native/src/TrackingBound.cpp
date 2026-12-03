// How far the closed loop can be from its first-order prediction (docs/architecture/TRACKING_PREDICTION.md, statement 6).
// With x = x_d + e, e' = A e + d + N(t, e) exactly, and e_1 the solution without N and without unknown inputs, variation of constants gives
//   e - e_1 = Phi(t, 0) (e(0) - e_1(0)) + int Phi(t, s) (N(s, e) + G w) ds.
// So |e - e_1| <= delta componentwise, where delta solves the same equation with absolute values,
//   delta = |Phi(t, 0)| r_0 + int |Phi(t, s)| M(s, delta(s)) ds,  M(s, r) = sup over |y| <= r of |N(s, e_1 + y)| + |G| |w|,
// because M grows with r (Volterra comparison: Gripenberg, Londen & Staffans 1990, Volterra Integral and Functional Equations, ch. 9).
// Phi is that of the mean A of each step, and e_1 is computed with A and d linear over each step; M also holds what that leaves out, the
// change of A over the step times delta and the curvature of A and d (second differences).
// As long as delta is finite the run exists and stays within it: no run is computed.
#include "TrackingLoop.hpp"

#include <dynsyslab/numerics/MatrixFunctions.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core::tracking_detail {
namespace {

// Points of the box |y| <= 1, its boundary and its middle: M is the largest value found.
std::vector<Vec> boxPoints(std::size_t n) {
    std::vector<Vec> outer;
    if (n == 2) {
        const std::size_t side = 6;
        for (std::size_t k = 0; k < side; ++k) {
            const double s = -1 + 2 * double(k) / double(side);
            outer.push_back({s, -1}); outer.push_back({1, s}); outer.push_back({-s, 1}); outer.push_back({-1, -s});
        }
    } else {
        for (std::size_t c = 0; c < (std::size_t(1) << n); ++c) {
            Vec y(n);
            for (std::size_t i = 0; i < n; ++i) y[i] = (c >> i) & 1 ? 1 : -1;
            outer.push_back(y);
        }
        for (std::size_t i = 0; i < n; ++i) for (const double s : {1.0, -1.0}) { Vec y(n); y[i] = s; outer.push_back(y); }
    }
    outer.push_back(Vec(n));
    return outer;
}

}  // namespace

void boundFirstOrder(const Loop& loop, const TrackingOptions& o, const Vec& A, const Vec& d, const Vec& G, TrackingPrediction& out) {
    const auto n = loop.n, m = loop.m, K = out.time.size();
    out.offset.assign(K * n, std::numeric_limits<double>::quiet_NaN());
    out.hasOffset = true;
    out.offsetEnd = out.time.front();
    const auto points = boxPoints(n);
    // M(t_k, r); empty when the law or the plant is undefined somewhere in the box.
    const auto remainder = [&](std::size_t k, const Vec& r) {
        const double* target = out.target.data() + k * n;
        const double* first = out.firstOrder.data() + k * n;
        const double* a = A.data() + k * n * n;
        const auto center = loop.closed(out.time[k], target);
        Vec worst(n);
        for (const auto& p : points) {
            Vec e(n), x(n);
            for (std::size_t i = 0; i < n; ++i) { e[i] = first[i] + r[i] * p[i]; x[i] = target[i] + e[i]; }
            auto f = loop.closed(out.time[k], x.data());
            for (std::size_t i = 0; i < n; ++i) {
                f[i] -= center[i];
                for (std::size_t j = 0; j < n; ++j) f[i] -= a[i * n + j] * e[j];
                if (!std::isfinite(f[i])) throw std::runtime_error("tracking prediction: the plant is undefined");
                worst[i] = std::max(worst[i], std::abs(f[i]));
            }
        }
        for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < m; ++j) worst[i] += std::abs(G[k * n * m + i * m + j]) * o.disturbance;
        return worst;
    };
    // What e_1 leaves out of e' = A e + d over step k.
    const auto left = [&](std::size_t k) {
        Vec out_(n);
        const double h = out.time[k + 1] - out.time[k];
        const auto curvature = [&](const Vec& v, std::size_t width, std::size_t entry) {
            double worst = 0;
            for (const std::size_t c : {k, k + 1}) {
                if (c == 0 || c + 1 >= K) continue;
                const double before = out.time[c] - out.time[c - 1], after = out.time[c + 1] - out.time[c];
                const double second = 2 * ((v[(c + 1) * width + entry] - v[c * width + entry]) / after - (v[c * width + entry] - v[(c - 1) * width + entry]) / before) / (before + after);
                worst = std::max(worst, std::abs(second));
            }
            return worst * h * h / 8;
        };
        for (std::size_t i = 0; i < n; ++i) {
            out_[i] = curvature(d, n, i);
            for (std::size_t j = 0; j < n; ++j) {
                const double e0 = out.firstOrder[k * n + j], e1 = out.firstOrder[(k + 1) * n + j];
                out_[i] += curvature(A, n * n, i * n + j) * std::max(std::abs(e0), std::abs(e1))
                         + std::abs(A[(k + 1) * n * n + i * n + j] - A[k * n * n + i * n + j]) * std::abs(e1 - e0);
            }
        }
        return out_;
    };
    struct Past { Vec phi, source; };
    std::vector<Past> past;
    Vec identity(n * n), delta(n);
    for (std::size_t i = 0; i < n; ++i) { identity[i * n + i] = 1; delta[i] = o.initialRadius * out.scale[i]; }
    past.push_back({identity, delta});
    try {
        auto here = remainder(0, delta);
        for (std::size_t k = 0; k < K; ++k) {
            std::copy(delta.begin(), delta.end(), out.offset.begin() + std::ptrdiff_t(k * n));
            out.offsetEnd = out.time[k];
            if (k + 1 == K) { out.offsetEnd = std::numeric_limits<double>::quiet_NaN(); return; }
            const double h = out.time[k + 1] - out.time[k];
            Vec mean(n * n);
            double size = 0;
            for (std::size_t i = 0; i < n * n; ++i) { mean[i] = 0.5 * (A[k * n * n + i] + A[(k + 1) * n * n + i]); size = std::max(size, std::abs(mean[i])); }
            // Phi over the step and the integral of |Phi|, by the trapezoid rule on pieces short against the fastest rate.
            const auto pieces = std::size_t(std::clamp(std::ceil(double(n) * size * h / 0.2), 1.0, 4000.0));
            const auto piece = numerics::matrixExponential(mean, n, h / double(pieces));
            Vec phi = identity, area(n * n);
            for (std::size_t p = 0; p < pieces; ++p) {
                Vec next(n * n);
                for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) for (std::size_t l = 0; l < n; ++l) next[i * n + j] += piece[i * n + l] * phi[l * n + j];
                for (std::size_t i = 0; i < n * n; ++i) area[i] += 0.5 * (std::abs(phi[i]) + std::abs(next[i])) * h / double(pieces);
                phi = std::move(next);
            }
            Vec carried(n);
            std::size_t kept = 0;
            for (auto& q : past) {
                Vec next(n * n);
                bool alive = false;
                for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
                    for (std::size_t l = 0; l < n; ++l) next[i * n + j] += phi[i * n + l] * q.phi[l * n + j];
                    const double part = std::abs(next[i * n + j]) * q.source[j];
                    carried[i] += part;
                    alive = alive || part > 1e-18 * out.scale[i];
                }
                if (!alive) continue;
                q.phi = std::move(next);
                if (&past[kept] != &q) past[kept] = std::move(q);
                ++kept;
            }
            past.resize(kept);
            // delta at the step's end enters its own remainder: a trial box r with carried + area max(M, M(r)) <= r bounds it.
            Vec trial(n), source(n), reached(n), there;
            for (std::size_t i = 0; i < n; ++i) trial[i] = 1.02 * std::max(carried[i], delta[i]) + 1e-15 * out.scale[i];
            const auto rest = left(k);
            bool settled = false;
            for (int it = 0; it < 80 && !settled; ++it) {
                there = remainder(k + 1, trial);
                settled = true;
                for (std::size_t i = 0; i < n; ++i) {
                    source[i] = 0;
                    for (std::size_t j = 0; j < n; ++j) {
                        double forcing = std::max(here[j], there[j]) + rest[j];
                        for (std::size_t l = 0; l < n; ++l) forcing += 0.5 * std::abs(A[(k + 1) * n * n + j * n + l] - A[k * n * n + j * n + l]) * trial[l];
                        source[i] += area[i * n + j] * forcing;
                    }
                    reached[i] = carried[i] + source[i];
                    if (!(reached[i] < 1e9)) return;
                    if (reached[i] > trial[i]) { settled = false; trial[i] = 1.05 * reached[i]; }
                }
            }
            if (!settled) return;
            here = std::move(there);   // M at a box that holds delta
            past.push_back({identity, source});
            delta = std::move(reached);
        }
    } catch (const std::exception&) { return; }
}

}  // namespace dynsyslab::core::tracking_detail
