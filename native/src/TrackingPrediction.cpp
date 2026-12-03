#include "TrackingLoop.hpp"

#include <dynsyslab/core/TrackingPrediction.hpp>
#include <dynsyslab/numerics/LinearAlgebra.hpp>
#include <dynsyslab/numerics/MatrixFunctions.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kNone = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = 3.14159265358979323846;
using tracking_detail::Loop;
using tracking_detail::Vec;

Vec gridOf(const TrackingOptions& o, double clock) {
    Vec t{o.start};
    if (clock > 0) {
        for (std::size_t k = 1; o.start + double(k) * clock <= o.stop + 1e-9 * clock; ++k) t.push_back(o.start + double(k) * clock);
        return t;
    }
    for (double s = 1e-6; s < 4 * o.step; s *= 1.045) if (o.start + s < o.stop) t.push_back(o.start + s);   // the fast transient
    for (std::size_t k = 4; o.start + double(k) * o.step <= o.stop + 1e-9 * o.step; ++k) t.push_back(o.start + double(k) * o.step);
    return t;
}

Vec targetRate(const std::function<Vec(double)>& target, double t, double start) {
    const double h = 1e-5 * std::max(1.0, std::abs(t)), from = t - h >= start ? t - h : t;
    const auto high = target(t + h), low = target(from);
    Vec rate(high.size());
    for (std::size_t i = 0; i < rate.size(); ++i) rate[i] = (high[i] - low[i]) / (t + h - from);
    return rate;
}

// [x; 1] -> exp(h [A d; 0 0]) [x; 1]
Vec affineStep(const Vec& A, const Vec& d, std::size_t n, double h) {
    Vec M((n + 1) * (n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) M[i * (n + 1) + j] = A[i * n + j];
        M[i * (n + 1) + n] = d[i];
    }
    return numerics::matrixExponential(M, n + 1, h);
}

// e' = A e + d with A and d linear over the step: the mean A exactly, its variation times e and d as a linear drive, to a fixed point.
Vec linearStep(const Vec& A0, const Vec& A1, const double* d0, const double* d1, const Vec& e, std::size_t n, double h) {
    Vec start(n), end(n), next = e;
    for (int pass = 0; pass < 4; ++pass) {
        Vec M((n + 2) * (n + 2));
        for (std::size_t i = 0; i < n; ++i) {
            start[i] = d0[i];
            end[i] = d1[i];
            for (std::size_t j = 0; j < n; ++j) {
                const double half = 0.5 * (A1[i * n + j] - A0[i * n + j]);
                M[i * (n + 2) + j] = A0[i * n + j] + half;
                start[i] -= half * e[j];
                end[i] += half * next[j];
            }
            M[i * (n + 2) + n] = (end[i] - start[i]) / h;
            M[i * (n + 2) + n + 1] = start[i];
        }
        M[n * (n + 2) + n + 1] = 1;
        const auto E = numerics::matrixExponential(M, n + 2, h);
        for (std::size_t i = 0; i < n; ++i) {
            next[i] = E[i * (n + 2) + n + 1];
            for (std::size_t j = 0; j < n; ++j) next[i] += E[i * (n + 2) + j] * e[j];
        }
        if (std::any_of(next.begin(), next.end(), [](double v) { return !(std::abs(v) < 1e12); })) break;
    }
    return next;
}

// The tube around `path` (header). Two states at most, so W has a closed-form factor.
void grow(const Loop& loop, const TrackingOptions& o, TrackingPrediction& out) {
    const auto n = loop.n, m = loop.m, K = out.time.size();
    out.radius.assign(K, kNone);
    out.halfWidth.assign(K * n, kNone);
    out.tubeEnd = out.time.back();
    out.hasTube = true;
    // Without an unknown input N keeps W near diag(scale^2): the slow decay everywhere and the fast one, 2 D, along the input. With one,
    // N = alpha W + G G' disturbance^2 / alpha (+ a small part that keeps W regular): then radius 1 is invariant for the linear part, the
    // ellipsoid of reachable states (Kurzhanski & Valyi 1997, Ellipsoidal Calculus for Estimation and Control).
    const double slow = std::max(-out.exponent, 1e-3), alpha = o.disturbance > 0 ? slow : 0;
    double floor = 1;
    if (alpha > 0) {
        const auto G = loop.inputMap(out.time[0], out.path.data(), loop.input(out.time[0], out.path.data()));
        double push = 0;
        for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < m; ++j) push = std::max(push, std::abs(G[i * m + j]) * o.disturbance / out.scale[i]);
        floor = std::max(o.initialRadius, 0.01 * push / std::max(1.0, out.damping[0]));
    }
    Vec base(n * n), N, W(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        W[i * n + i] = std::pow(out.scale[i] * floor, 2);
        base[i * n + i] = W[i * n + i] * slow;
    }
    N = base;
    const auto jacobian = [&](std::size_t k) {
        return loop.derivative([&](const double* x) { return loop.closed(out.time[k], x); }, out.path.data() + k * n, n);
    };
    const auto inputMap = [&](std::size_t k) {
        const double* x = out.path.data() + k * n;
        return loop.inputMap(out.time[k], x, loop.input(out.time[k], x));
    };
    // The largest d|e|_M/dt on the boundary of radius q at grid time k, for W' = A W + W A' + N + alpha W there.
    const auto outward = [&](std::size_t k, const Vec& shape, const Vec& A, const Vec& N, const Vec& G, double q) {
        const double* x = out.path.data() + k * n;
        const double t = out.time[k];
        Vec L(n * n), inverse(n * n);   // W = L L'
        L[0] = std::sqrt(shape[0]);
        if (n == 2) {
            const double det = shape[0] * shape[3] - shape[1] * shape[2];
            if (!(det > 0)) throw std::runtime_error("tracking prediction: the tube is degenerate");
            L[2] = shape[2] / L[0];
            L[3] = std::sqrt(det) / L[0];
            inverse = {shape[3] / det, -shape[1] / det, -shape[2] / det, shape[0] / det};
        } else inverse = {1 / shape[0]};
        const auto center = loop.closed(t, x);
        const auto at = [&](double angle) {
            const double c[2]{std::cos(angle), std::sin(angle)};
            Vec e(n), y(n), Me(n);
            for (std::size_t a = 0; a < n; ++a) { for (std::size_t b = 0; b < n; ++b) e[a] += q * L[a * n + b] * c[b]; y[a] = x[a] + e[a]; }
            auto g = loop.closed(t, y.data());
            for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < n; ++b) { Me[a] += inverse[a * n + b] * e[b]; g[a] -= A[a * n + b] * e[b]; }
            double value = 0;
            for (std::size_t a = 0; a < n; ++a) {
                value += Me[a] * (g[a] - center[a]) - 0.5 * alpha * e[a] * Me[a];
                for (std::size_t b = 0; b < n; ++b) value -= 0.5 * Me[a] * N[a * n + b] * Me[b];
            }
            for (std::size_t j = 0; j < (alpha > 0 ? m : 0); ++j) {   // the worst unknown input here
                double along = 0;
                for (std::size_t a = 0; a < n; ++a) along += Me[a] * G[a * m + j];
                value += o.disturbance * std::abs(along);
            }
            if (!std::isfinite(value)) throw std::runtime_error("tracking prediction: the tube leaves the law's domain");
            return value / q;
        };
        if (n == 1) return std::max(at(0), at(kPi));
        const auto count = o.directions;
        const double step = 2 * kPi / double(count);
        Vec sampled(count);
        for (std::size_t c = 0; c < count; ++c) sampled[c] = at(step * double(c));
        double worst = *std::max_element(sampled.begin(), sampled.end());
        // The peak may be narrow (a fast loop): refine the highest peaks by golden section.
        std::vector<std::pair<double, std::size_t>> peaks;
        for (std::size_t c = 0; c < count; ++c)
            if (sampled[c] >= sampled[(c + 1) % count] && sampled[c] >= sampled[(c + count - 1) % count]) peaks.emplace_back(sampled[c], c);
        std::sort(peaks.rbegin(), peaks.rend());
        for (std::size_t p = 0; p < std::min<std::size_t>(2, peaks.size()); ++p) {
            double lo = step * (double(peaks[p].second) - 1), hi = lo + 2 * step;
            const double golden = 0.3819660112501051;
            double x1 = lo + golden * (hi - lo), x2 = hi - golden * (hi - lo), f1 = at(x1), f2 = at(x2);
            for (int it = 0; it < 12; ++it) {
                worst = std::max({worst, f1, f2});
                if (f1 > f2) { hi = x2; x2 = x1; f2 = f1; x1 = lo + golden * (hi - lo); f1 = at(x1); }
                else { lo = x1; x1 = x2; f1 = f2; x2 = hi - golden * (hi - lo); f2 = at(x2); }
            }
        }
        return worst;
    };
    double q = o.initialRadius / floor;
    Vec A = jacobian(0), G = inputMap(0);
    for (std::size_t k = 0; k < K; ++k) {
        out.radius[k] = q;
        for (std::size_t i = 0; i < n; ++i) out.halfWidth[k * n + i] = q * std::sqrt(W[i * n + i]);
        if (k + 1 == K) { out.tubeEnd = kNone; return; }
        out.tubeEnd = out.time[k];
        const double h = out.time[k + 1] - out.time[k];
        N = base;
        for (std::size_t j = 0; j < m; ++j) {
            double size = 0;
            for (std::size_t i = 0; i < n; ++i) size += std::pow(G[i * m + j] / out.scale[i], 2);
            const double weight = alpha > 0 ? o.disturbance * o.disturbance * double(m) / alpha
                                            : size > 0 ? 2 * std::max(out.damping[k], 0.0) / (double(m) * size) : 0;
            for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < n; ++b) N[a * n + b] += weight * G[a * m + j] * G[b * m + j];
        }
        try {
            auto nextA = jacobian(k + 1), nextG = inputMap(k + 1);
            double size = 0;
            Vec mean(n * n), shifted(n * n);
            for (std::size_t i = 0; i < n * n; ++i) {
                mean[i] = 0.5 * (A[i] + nextA[i]);
                shifted[i] = mean[i] + (i % (n + 1) == 0 ? 0.5 * alpha : 0.0);
                size = std::max(size, std::abs(shifted[i]));
            }
            const auto pieces = std::max(1.0, std::ceil(double(n) * size * h / 8));
            Vec H(4 * n * n);   // W over the step: Van Loan 1978
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
                H[i * 2 * n + j] = -shifted[i * n + j];
                H[i * 2 * n + n + j] = N[i * n + j];
                H[(n + i) * 2 * n + n + j] = shifted[j * n + i];
            }
            const auto E = numerics::matrixExponential(H, 2 * n, h / pieces);
            Vec phi(n * n), gramian(n * n), next = W;
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) phi[i * n + j] = E[(n + j) * 2 * n + n + i];
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j)
                for (std::size_t l = 0; l < n; ++l) gramian[i * n + j] += phi[i * n + l] * E[l * 2 * n + n + j];
            for (std::size_t p = 0; p < std::size_t(pieces); ++p) {
                Vec moved = gramian;
                for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j)
                    for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < n; ++b) moved[i * n + j] += phi[i * n + a] * next[a * n + b] * phi[j * n + b];
                next = std::move(moved);
            }
            if (n == 2) next[1] = next[2] = 0.5 * (next[1] + next[2]);
            // The larger of the rates at the step's two ends, at the radius it starts from and at the one it reaches.
            double rate = std::max(outward(k, W, mean, N, G, q), outward(k + 1, next, mean, N, nextG, q)), reached = q;
            for (int it = 0; it < 12; ++it) {
                reached = q * std::exp(std::min(rate / q * h, 5.0));
                if (reached <= 1.02 * q) break;
                const double again = std::max(outward(k, W, mean, N, G, reached), outward(k + 1, next, mean, N, nextG, reached));
                if (again <= rate * 1.01) break;
                rate = again;
                if (it == 11) return;
            }
            q = std::max(reached, 1e-12);
            if (!(q < 1e6)) return;
            W = std::move(next);
            A = std::move(nextA);
            G = std::move(nextG);
        } catch (const std::exception&) { return; }
    }
}

}  // namespace

TrackingPrediction predictTracking(ODESystem& plant, const ControlPolicy& policy, const std::function<Vec(double)>& target, const TrackingOptions& o) {
    const auto n = plant.descriptor().stateDimension, m = policy.inputDimension;
    if (!policy || !target) throw std::invalid_argument("tracking prediction needs a control law and a state target");
    if (m > 1 && policy.additiveMatrix.empty()) throw std::invalid_argument("tracking prediction: several inputs need an input matrix");
    if (o.initialState.size() != n) throw std::invalid_argument("tracking prediction: the initial state has the wrong dimension");
    if (!(o.stop > o.start + o.settle) || !(o.settle >= 0) || !(o.step > 0) || !(o.initialRadius > 0) || o.disturbance < 0 || o.directions < 8)
        throw std::invalid_argument("tracking prediction: needs start + settle < stop, positive step and initial_radius, and at least 8 directions");
    TrackingPrediction out;
    out.sampleTime = policy.evaluation == ControlEvaluationMode::sampled ? policy.sampleTime : 0;
    out.time = gridOf(o, out.sampleTime);
    const auto K = out.time.size();
    if (K < 3) throw std::invalid_argument("tracking prediction: too few steps");
    for (const double t : out.time) {
        const auto x = target(t), rate = targetRate(target, t, o.start);
        if (x.size() != n) throw std::invalid_argument("tracking prediction: the target has the wrong dimension");
        out.target.insert(out.target.end(), x.begin(), x.end());
        out.targetRate.insert(out.targetRate.end(), rate.begin(), rate.end());
    }
    out.scale = o.scale;
    if (out.scale.empty()) {
        for (std::size_t i = 0; i < n; ++i) {
            double mean = 0, square = 0;
            for (std::size_t k = 0; k < K; ++k) mean += out.target[k * n + i] / double(K);
            for (std::size_t k = 0; k < K; ++k) square += std::pow(out.target[k * n + i] - mean, 2) / double(K);
            out.scale.push_back(square > 0 ? std::sqrt(square) : 1);
        }
    }
    if (out.scale.size() != n || std::any_of(out.scale.begin(), out.scale.end(), [](double s) { return !(s > 0); }))
        throw std::invalid_argument("tracking prediction: one positive scale per state");
    Loop loop{plant, policy, n, m, {}};
    for (const double s : out.scale) loop.increment.push_back(1e-5 * s);

    Vec A(K * n * n), d(K * n), G(K * n * m), U(K * m);   // along the target
    const bool planar = n == 2 && m == 1;
    for (std::size_t k = 0; k < K; ++k) {
        const double t = out.time[k];
        const double* x = out.target.data() + k * n;
        const auto u = loop.input(t, x), f = loop.field(t, x, u), map = loop.inputMap(t, x, u);
        const auto gain = loop.derivative([&](const double* y) { return loop.input(t, y); }, x, m);
        const auto open = loop.derivative([&](const double* y) { return loop.field(t, y, u); }, x, n);
        std::copy(u.begin(), u.end(), U.begin() + std::ptrdiff_t(k * m));
        std::copy(map.begin(), map.end(), G.begin() + std::ptrdiff_t(k * n * m));
        Vec defect(n);
        double damping = 0;
        for (std::size_t i = 0; i < n; ++i) {
            defect[i] = d[k * n + i] = f[i] - out.targetRate[k * n + i];
            for (std::size_t j = 0; j < n; ++j) {
                A[k * n * n + i * n + j] = open[i * n + j];
                for (std::size_t a = 0; a < m; ++a) A[k * n * n + i * n + j] += map[i * m + a] * gain[a * n + j];
            }
            for (std::size_t a = 0; a < m; ++a) damping -= map[i * m + a] * gain[a * n + i];
        }
        for (const double g : gain) out.gains.push_back(-g);
        out.damping.push_back(damping);
        const auto mismatch = numerics::solveLeastSquares(map, n, m, defect, 1);
        double left = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double value = defect[i];
            for (std::size_t a = 0; a < m; ++a) value -= map[i * m + a] * mismatch[a];
            left += value * value;
        }
        out.inputError.insert(out.inputError.end(), mismatch.begin(), mismatch.end());
        out.unreachable.push_back(std::sqrt(left));
    }
    if (planar) {   // e = Z w with N Z = 1, N G = 0, k Z = 0: w' = (N A + N') Z w, A Z = df/dx Z
        Vec N(2 * K);
        for (std::size_t k = 0; k < K; ++k) {
            const double a = G[2 * k], b = G[2 * k + 1], size = std::hypot(a, b);
            N[2 * k] = b / size; N[2 * k + 1] = -a / size;
            if (k && N[2 * k] * N[2 * k - 2] + N[2 * k + 1] * N[2 * k - 1] < 0) { N[2 * k] *= -1; N[2 * k + 1] *= -1; }
        }
        for (std::size_t k = 0; k < K; ++k) {
            const auto l = k ? k - 1 : 0, h = std::min(k + 1, K - 1);
            const double dt = out.time[h] - out.time[l], z0 = out.gains[2 * k + 1], z1 = -out.gains[2 * k];
            double rate = 0;
            for (std::size_t j = 0; j < 2; ++j) {
                double row = (N[2 * h + j] - N[2 * l + j]) / dt;
                for (std::size_t i = 0; i < 2; ++i) row += N[2 * k + i] * A[4 * k + 2 * i + j];
                rate += row * (j ? z1 : z0);
            }
            out.slowRate.push_back(-rate / (N[2 * k] * z0 + N[2 * k + 1] * z1));
        }
    }

    Vec e(n), y(n + 1);
    for (std::size_t i = 0; i < n; ++i) e[i] = o.initialState[i] - out.target[i];
    out.firstOrder = e;
    Vec growth(n * n);
    for (std::size_t i = 0; i < n; ++i) growth[i * n + i] = 1;
    double logGrowth = 0;
    for (std::size_t k = 0; k + 1 < K; ++k) {
        const double h = out.time[k + 1] - out.time[k];
        Vec step((n + 1) * (n + 1));
        if (out.sampleTime > 0) {   // u held at its value at time k: e' = (df/dx) e - G k_k e_k + d
            const double middle = out.time[k] + 0.5 * h;
            const auto x = target(middle), rate = targetRate(target, middle, o.start);
            const Vec u(U.begin() + std::ptrdiff_t(k * m), U.begin() + std::ptrdiff_t((k + 1) * m));
            const auto open = loop.derivative([&](const double* z) { return loop.field(middle, z, u); }, x.data(), n);
            auto defect = loop.field(middle, x.data(), u);
            for (std::size_t i = 0; i < n; ++i) defect[i] -= rate[i];
            step = affineStep(open, defect, n, h);
            const auto map = loop.inputMap(middle, x.data(), u);
            for (std::size_t a = 0; a < m; ++a) {
                Vec column(n);
                for (std::size_t i = 0; i < n; ++i) column[i] = map[i * m + a];
                const auto response = affineStep(open, column, n, h);
                for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j)
                    step[i * (n + 1) + j] -= response[i * (n + 1) + n] * out.gains[k * m * n + a * n + j];
            }
        } else {
            Vec mean(n * n), drive(n);
            for (std::size_t i = 0; i < n * n; ++i) mean[i] = 0.5 * (A[k * n * n + i] + A[(k + 1) * n * n + i]);
            for (std::size_t i = 0; i < n; ++i) drive[i] = 0.5 * (d[k * n + i] + d[(k + 1) * n + i]);
            step = affineStep(mean, drive, n, h);
        }
        Vec next(n);
        const auto at = [&](std::size_t l) { return Vec(A.begin() + std::ptrdiff_t(l * n * n), A.begin() + std::ptrdiff_t((l + 1) * n * n)); };
        if (out.sampleTime == 0) next = linearStep(at(k), at(k + 1), d.data() + k * n, d.data() + (k + 1) * n, e, n, h);
        for (std::size_t i = 0; i < n; ++i) {
            if (out.sampleTime > 0) {
                next[i] = step[i * (n + 1) + n];
                for (std::size_t j = 0; j < n; ++j) next[i] += step[i * (n + 1) + j] * e[j];
            }
            if (!std::isfinite(next[i])) next[i] = 1e12;
            next[i] = std::clamp(next[i], -1e12, 1e12);
        }
        e = next;
        out.firstOrder.insert(out.firstOrder.end(), e.begin(), e.end());
        if (out.time[k] >= o.start + o.settle) {
            Vec product(n * n);
            double size = 0;
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t l = 0; l < n; ++l) product[i * n + j] += step[i * (n + 1) + l] * growth[l * n + j];
                size += std::pow(product[i * n + j] * out.scale[j] / out.scale[i], 2);
            }
            size = std::sqrt(size);
            if (size > 0) { logGrowth += std::log(size); for (auto& v : product) v /= size; }
            growth = std::move(product);
        }
    }
    out.exponent = logGrowth / (o.stop - o.start - o.settle);

    out.tubeEnd = out.offsetEnd = kNone;
    if (o.bound && n <= 6 && out.sampleTime == 0) tracking_detail::boundFirstOrder(loop, o, A, d, G, out);
    if (!o.path) return out;
    IntegrationOptions run;
    run.initialTime = out.time.front();
    run.finalTime = out.time.back();
    run.outputTimes = out.time;
    run.method = IntegrationMethod::bdf;
    run.relativeTolerance = 1e-9;
    run.absoluteTolerance = 1e-11;
    run.maximumStep = 0.01;
    run.truncateOnFailure = true;
    run.maximumInternalSteps = 3000000;
    const auto solved = integrateControlled(plant, o.initialState, 1, run, policy);
    out.path.assign(solved.values.begin(), solved.values.begin() + std::ptrdiff_t(K * n));
    out.pathFailure = solved.terminationReasons.empty() ? "" : solved.terminationReasons[0];
    if (o.tube && n <= 2 && out.sampleTime == 0 && out.pathFailure.empty()) grow(loop, o, out);
    return out;
}

}  // namespace dynsyslab::core
