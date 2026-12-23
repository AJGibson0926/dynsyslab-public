// Helpers of the flip-cascade search (FlipCascadeSupport.hpp): chi = det(DP^p + I), step-capped Newton on P^p(x) = x with
// ln |det DP^p| accumulated per period (Liouville: det DP over one period is exp of the integrated divergence, here taken from
// the variational equation of that period, so no product of many small determinants underflows), and the newborn orbit's
// stability window.
#include "FlipCascadeSupport.hpp"

#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::detail {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double norm(const std::vector<double>& v) { double s = 0; for (const double x : v) s += x * x; return std::sqrt(s); }

// Gaussian elimination with partial pivoting; returns the solution of a x = b.
std::vector<double> solve(std::vector<double> a, std::vector<double> b, std::size_t n) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("flip cascade: singular Newton matrix (a multiplier is 1)");
        if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]); std::swap(b[p], b[c]); }
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c * n + k] * b[k];
        b[c] /= a[c * n + c];
    }
    return b;
}

// P^p(x) - x (angles wrapped), the orbit points and monodromy, and sum ln |det DP| per period.
std::vector<double> residual(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                             const std::vector<double>& x, std::size_t period, ForcedOrbit& orbit, double& logDet) {
    const std::size_t n = x.size();
    std::vector<double> m(n * n, 0.0), y = x, step, next(n * n);
    for (std::size_t i = 0; i < n; ++i) m[i * n + i] = 1;
    orbit.points.clear();
    logDet = 0;
    for (std::size_t k = 0; k < period; ++k) {
        orbit.points.push_back(y);
        y = stroboscopicMap(system, driver, s, y, &step);
        logDet += std::log(std::abs(squareDeterminant(step, n)));
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                double v = 0;
                for (std::size_t l = 0; l < n; ++l) v += step[i * n + l] * m[l * n + j];
                next[i * n + j] = v;
            }
        m.swap(next);
    }
    orbit.monodromy = m;
    std::vector<double> d(n);
    for (std::size_t i = 0; i < n; ++i) d[i] = y[i] - x[i];
    for (const auto a : s.angles) if (a < n) d[a] -= 2 * kPi * std::round(d[a] / (2 * kPi));
    return d;
}

}  // namespace

double squareDeterminant(std::vector<double> a, std::size_t n) {
    double det = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) return 0;
        if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]); det = -det; }
        det *= a[c * n + c];
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
        }
    }
    return det;
}

double flipDeterminant(const std::vector<double>& monodromy, std::size_t n) {
    std::vector<double> a = monodromy;
    for (std::size_t i = 0; i < n; ++i) a[i * n + i] += 1;
    return squareDeterminant(std::move(a), n);
}

ForcedOrbit cappedPeriodicOrbit(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                std::vector<double> x, std::size_t period, double tolerance, std::size_t maxIterations,
                                double cap, double* logDet) {
    if (period == 0) throw std::invalid_argument("flip cascade: period must be positive");
    const std::size_t n = x.size();
    ForcedOrbit orbit;
    orbit.period = period;
    double ld = 0;
    auto f = residual(system, driver, s, x, period, orbit, ld);
    double r = norm(f);
    // A capped step needs more iterations than plain Newton: allow for the distance it may have to cover.
    const std::size_t limit = cap > 0 ? maxIterations + 40 : maxIterations;
    for (std::size_t it = 0; it < limit && std::isfinite(r); ++it) {
        if (r <= tolerance) break;
        auto a = orbit.monodromy;
        for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= 1;
        for (auto& v : f) v = -v;
        auto dx = solve(a, f, n);
        const double length = norm(dx);
        if (!std::isfinite(length)) break;
        if (cap > 0 && length > cap) for (auto& v : dx) v *= cap / length;
        bool improved = false;
        double lambda = 1;
        for (int halving = 0; halving < 12; ++halving, lambda /= 2) {
            std::vector<double> trial = x;
            for (std::size_t i = 0; i < n; ++i) trial[i] += lambda * dx[i];
            ForcedOrbit candidate;
            candidate.period = period;
            double ldt = 0;
            std::vector<double> ft;
            try { ft = residual(system, driver, s, trial, period, candidate, ldt); } catch (const std::exception&) { continue; }
            const double rt = norm(ft);
            if (std::isfinite(rt) && rt < r) {
                x = std::move(trial); f = std::move(ft); r = rt; orbit = std::move(candidate); ld = ldt; improved = true;
                break;
            }
        }
        if (!improved) break;
        orbit.iterations = it + 1;
    }
    if (!(r <= tolerance))
        throw std::runtime_error("forced periodic orbit: Newton did not converge (residual " + std::to_string(r) + ")");
    orbit.residual = r;
    orbit.multipliers = numerics::eigensystem(orbit.monodromy, n, false).eigenvalues;
    if (logDet) *logDet = ld;
    return orbit;
}

double orbitLogDeterminant(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                           const ForcedOrbit& orbit) {
    double sum = 0;
    std::vector<double> step;
    for (const auto& x : orbit.points) {
        (void)stroboscopicMap(system, driver, s, x, &step);
        sum += std::log(std::abs(squareDeterminant(step, x.size())));
    }
    return sum;
}

double nearestFlipMultiplier(const ForcedOrbit& o, std::vector<double>* vector) {
    const std::size_t n = o.points.front().size();
    double best = std::numeric_limits<double>::infinity();
    for (const auto& l : o.multipliers) {
        if (std::abs(l.imag()) > 1e-9 * (1 + std::abs(l.real()))) continue;
        if (std::abs(l.real() + 1) < std::abs(best + 1)) best = l.real();
    }
    if (!vector || !std::isfinite(best)) return best;
    // Null vector of M - best I by three steps of inverse iteration with a slightly shifted matrix.
    std::vector<double> a = o.monodromy, v(n, 1.0);
    for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= best * (1 + 1e-12) + 1e-14;
    for (int it = 0; it < 3; ++it) {
        std::vector<double> m = a;
        for (std::size_t c = 0; c < n; ++c) if (m[c * n + c] == 0) m[c * n + c] = 1e-300;
        std::vector<double> b;
        try { b = solve(m, v, n); } catch (const std::exception&) { break; }
        const double l = norm(b);
        if (!(l > 0) || !std::isfinite(l)) break;
        for (std::size_t i = 0; i < n; ++i) v[i] = b[i] / l;
    }
    *vector = v;
    return best;
}

bool inStabilityWindow(const ForcedOrbit& o) {
    const std::size_t n = o.points.front().size();
    if (!(flipDeterminant(o.monodromy, n) > 0)) return false;
    for (const auto& m : o.multipliers) if (std::abs(m) > 1 + 1e-7) return false;
    return true;
}

}  // namespace dynsyslab::core::detail
