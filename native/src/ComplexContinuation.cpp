// Holomorphic continuation of a principal eigenfunction along the complexified flow (ComplexContinuation.hpp).
// The steps are Dormand and Prince's embedded 5(4) pair (J. Comput. Appl. Math. 6:19-26, 1980) on the complex state.
#include <dynsyslab/core/ComplexContinuation.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core {
namespace {
using C = std::complex<double>;

// One adaptive run from z0: the time and the state where the series takes over, or how it ended.
struct Run { C value; ComplexPathEnd end; double time; };

Run run(const AnalyticExpression::ComplexFunction& f, std::size_t n, const FunctionExpansion& series, std::size_t output,
        C rate, std::vector<C> z, const ComplexContinuationOptions& o, double maximumTime) {
    static constexpr double a21 = 1.0 / 5, a31 = 3.0 / 40, a32 = 9.0 / 40, a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9,
        a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729,
        a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176, a65 = -5103.0 / 18656,
        b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784, b6 = 11.0 / 84,
        e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200, e6 = 22.0 / 525, e7 = -1.0 / 40;
    std::vector<C> k1(n), k2(n), k3(n), k4(n), k5(n), k6(n), k7(n), y(n), next(n);
    const auto nan = C(std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN());
    double t = 0, h = 1e-3;
    f(z.data(), k1.data());
    for (std::size_t step = 0;; ++step) {
        double tail = INFINITY;
        const auto s = evaluateSeries(series, output, z.data(), &tail);
        if (tail < o.seriesTolerance && std::isfinite(s.real()) && std::isfinite(s.imag()))
            return {std::exp(-rate * t) * s, t == 0 ? ComplexPathEnd::series : ComplexPathEnd::flowed, t};
        if (t > maximumTime) return {nan, ComplexPathEnd::unattracted, t};
        for (;;) {
            if (h < 1e-13 * (1 + t)) return {nan, ComplexPathEnd::singular, t};
            const auto stage = [&](std::vector<C>& out, std::initializer_list<std::pair<double, const std::vector<C>*>> terms) {
                for (std::size_t i = 0; i < n; ++i) {
                    y[i] = z[i];
                    for (const auto& [a, k] : terms) y[i] += h * a * (*k)[i];
                }
                f(y.data(), out.data());
            };
            stage(k2, {{a21, &k1}});
            stage(k3, {{a31, &k1}, {a32, &k2}});
            stage(k4, {{a41, &k1}, {a42, &k2}, {a43, &k3}});
            stage(k5, {{a51, &k1}, {a52, &k2}, {a53, &k3}, {a54, &k4}});
            stage(k6, {{a61, &k1}, {a62, &k2}, {a63, &k3}, {a64, &k4}, {a65, &k5}});
            for (std::size_t i = 0; i < n; ++i) next[i] = z[i] + h * (b1 * k1[i] + b3 * k3[i] + b4 * k4[i] + b5 * k5[i] + b6 * k6[i]);
            f(next.data(), k7.data());
            double error = 0;
            bool finite = true;
            for (std::size_t i = 0; i < n; ++i) {
                const auto e = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
                const double scale = o.absoluteTolerance + o.relativeTolerance * std::max(std::abs(z[i]), std::abs(next[i]));
                error = std::max(error, std::abs(e) / scale);
                finite = finite && std::isfinite(next[i].real()) && std::isfinite(next[i].imag()) && std::abs(next[i]) < o.escape;
            }
            if (!finite) { h *= 0.25; continue; }
            if (error <= 1) {
                t += h; z = next; k1 = k7;
                h *= std::clamp(0.9 * std::pow(std::max(error, 1e-10), -0.2), 0.2, 5.0);
                break;
            }
            h *= std::clamp(0.9 * std::pow(error, -0.2), 0.1, 0.9);
        }
    }
}

}  // namespace

C evaluateSeries(const FunctionExpansion& series, std::size_t output, const C* z, double* tail) {
    const auto& table = series.monomialTable();
    const auto n = table.coordinateDimension, features = table.featureCount();
    if (output >= series.outputCount()) throw std::invalid_argument("series: no such output");
    std::size_t order = 0, top = 0;
    for (std::size_t f = 0; f < features; ++f) {
        std::size_t d = 0;
        for (std::size_t j = 0; j < n; ++j) d += table.exponents[f * n + j];
        order = std::max(order, d);
        top = std::max(top, *std::max_element(table.exponents.begin() + std::ptrdiff_t(f * n), table.exponents.begin() + std::ptrdiff_t((f + 1) * n)));
    }
    // Powers of each scaled coordinate, then each monomial as their product.
    std::vector<C> powers(n * (top + 1));
    for (std::size_t j = 0; j < n; ++j) {
        const C q = (z[j] - table.center[j]) / table.scale[j];
        powers[j * (top + 1)] = 1;
        for (std::size_t p = 1; p <= top; ++p) powers[j * (top + 1) + p] = powers[j * (top + 1) + p - 1] * q;
    }
    std::vector<C> parts(order + 1);
    C value = 0;
    for (std::size_t f = 0; f < features; ++f) {
        C monomial = 1;
        std::size_t d = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const auto e = table.exponents[f * n + j];
            monomial *= powers[j * (top + 1) + e];
            d += e;
        }
        const auto term = series.coefficients()[output * features + f] * monomial;
        value += term;
        parts[d] += term;
    }
    // The last eight degrees together: a series can have two small top degrees where it has not converged (a
    // near-cancellation, or terms of one parity), which two alone would not show.
    double size = 0;
    for (std::size_t d = order >= 7 ? order - 7 : 0; d <= order; ++d) size += std::abs(parts[d]);
    if (tail) *tail = size / std::max(std::abs(value), 1e-300);
    return value;
}

ComplexContinuation continueComplexified(const std::vector<AnalyticExpression>& field, const FunctionExpansion& series,
                                         std::size_t output, C rate, const std::vector<C>& points,
                                         const ComplexContinuationOptions& options) {
    const auto n = field.size();
    if (!n || points.size() % n) throw std::invalid_argument("complex continuation: points are point x state");
    if (series.monomialTable().coordinateDimension != n) throw std::invalid_argument("complex continuation: the series is not on this state");
    if (rate.real() == 0) throw std::invalid_argument("complex continuation: the equilibrium must attract or repel (Re lambda != 0)");
    // A repelling equilibrium: psi is also an eigenfunction of -f with eigenvalue -lambda, and the backward flow carries the
    // states of its backward basin to it: psi(z) = exp(lambda t) psi(phi_{-t}(z)).
    std::vector<AnalyticExpression> forward = field;
    if (rate.real() > 0) {
        for (auto& e : forward) e = -e;
        rate = -rate;
    }
    const auto f = AnalyticExpression::complexified(forward);
    const double maximumTime = options.maximumTime > 0 ? options.maximumTime : 60 / std::abs(rate.real());
    const auto count = points.size() / n;
    ComplexContinuation out;
    out.values.resize(count);
    out.ends.resize(count);
    out.times.resize(count);
    std::atomic<std::size_t> nextPoint{0};
    const auto work = [&] {
        for (std::size_t k; (k = nextPoint++) < count;) {
            const auto r = run(f, n, series, output, rate, std::vector<C>(points.begin() + std::ptrdiff_t(k * n), points.begin() + std::ptrdiff_t((k + 1) * n)),
                               options, maximumTime);
            out.values[k] = r.value; out.ends[k] = r.end; out.times[k] = r.time;
        }
    };
    const auto threads = std::max<std::size_t>(1, std::min<std::size_t>(count, options.threads ? options.threads : std::thread::hardware_concurrency()));
    std::vector<std::thread> pool;
    for (std::size_t i = 1; i < threads; ++i) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
    return out;
}

}  // namespace dynsyslab::core
