// Half-period map Q = S phi_{0 -> T/2} of a symmetric driven system (core/HalfPeriodMap.hpp).
#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include "IntegratorTableaus.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
using namespace detail::tableau;

constexpr double kPi = 3.141592653589793238462643383279502884;

double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

// x' = f(t, x) + B(x) u(t) and, when asked, Phi' = (Df + u DB) Phi (the same field as stroboscopicMap integrates).
void field(const ODESystem& system, const SinusoidalDriver& driver, double t, const double* z, double* dz, std::size_t n,
           bool variational) {
    const double u = driver.amplitude * std::cos(2 * kPi * driver.frequencyHz * t + driver.phaseRadians);
    system.rhsWithInput(t, z, u, dz);
    if (!variational) return;
    auto a = system.jacobian(t, z);
    if (u != 0) {
        std::vector<double> x(z, z + n);
        for (std::size_t j = 0; j < n; ++j) {
            const double h = 1e-6 * (1 + std::abs(x[j]));
            x[j] += h; const auto up = system.inputMatrix(x.data());
            x[j] -= 2 * h; const auto down = system.inputMatrix(x.data());
            x[j] += h;
            for (std::size_t i = 0; i < n; ++i) a[i * n + j] += u * (up[i] - down[i]) / (2 * h);
        }
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0;
            for (std::size_t k = 0; k < n; ++k) s += a[i * n + k] * z[n + k * n + j];
            dz[n + i * n + j] = s;
        }
}

// phi_{0 -> T/2}, fixed-step DOP853 (stroboscopicMap integrates [0, T] the same way).
std::vector<double> halfFlow(const ODESystem& system, const SinusoidalDriver& driver, std::size_t steps,
                             const std::vector<double>& state, std::vector<double>* jacobian) {
    const std::size_t n = state.size(), size = jacobian ? n + n * n : n;
    std::vector<double> z(size, 0.0), w(size);
    std::copy(state.begin(), state.end(), z.begin());
    if (jacobian) for (std::size_t i = 0; i < n; ++i) z[n + i * n + i] = 1;
    const double h = 0.5 / driver.frequencyHz / double(steps);
    std::vector<std::vector<double>> k(12, std::vector<double>(size));
    for (std::size_t step = 0; step < steps; ++step) {
        const double t = double(step) * h;
        for (std::size_t i = 0; i < 12; ++i) {
            for (std::size_t q = 0; q < size; ++q) {
                double acc = 0;
                for (std::size_t j = 0; j < i; ++j) acc += dop853A[i][j] * k[j][q];
                w[q] = z[q] + h * acc;
            }
            field(system, driver, t + dop853C[i] * h, w.data(), k[i].data(), n, jacobian != nullptr);
        }
        for (std::size_t q = 0; q < size; ++q) {
            double acc = 0;
            for (std::size_t i = 0; i < 12; ++i) acc += dop853B[i] * k[i][q];
            z[q] += h * acc;
        }
    }
    for (std::size_t q = 0; q < n; ++q)
        if (!std::isfinite(z[q])) throw std::runtime_error("half-period map: the solution is not finite");
    if (jacobian) jacobian->assign(z.begin() + std::ptrdiff_t(n), z.end());
    return {z.begin(), z.begin() + std::ptrdiff_t(n)};
}

std::vector<double> signs(const HalfPeriodSettings& s, std::size_t n) {
    if (s.reflection.empty()) return std::vector<double>(n, -1.0);
    if (s.reflection.size() != n) throw std::invalid_argument("half-period map: reflection needs one sign per state component");
    for (const double v : s.reflection)
        if (v != 1.0 && v != -1.0) throw std::invalid_argument("half-period map: reflection entries must be +1 or -1");
    return s.reflection;
}

std::vector<double> wrapped(std::vector<double> d, const std::vector<std::size_t>& angles) {
    for (const auto i : angles) if (i < d.size()) d[i] = wrapAngle(d[i]);
    return d;
}

std::vector<double> solveSquare(std::vector<double> a, std::vector<double> b, std::size_t n) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("half-period orbit: singular Newton matrix (a multiplier is 1)");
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

double maxNorm(const std::vector<double>& v) { double s = 0; for (const double x : v) s = std::max(s, std::abs(x)); return s; }

// Q^p(x) - x (angles wrapped), the orbit points and D Q^p.
std::vector<double> residual(const ODESystem& system, const SinusoidalDriver& driver, const HalfPeriodSettings& s,
                             const std::vector<double>& x, std::size_t p, ForcedOrbit& orbit) {
    const std::size_t n = x.size();
    std::vector<double> m(n * n, 0.0), y = x;
    for (std::size_t i = 0; i < n; ++i) m[i * n + i] = 1;
    orbit.points.clear();
    for (std::size_t k = 0; k < p; ++k) {
        orbit.points.push_back(y);
        std::vector<double> step;
        y = halfPeriodMap(system, driver, s, y, &step);
        std::vector<double> next(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                for (std::size_t l = 0; l < n; ++l) next[i * n + j] += step[i * n + l] * m[l * n + j];
        m = std::move(next);
    }
    orbit.monodromy = m;
    std::vector<double> d(n);
    for (std::size_t i = 0; i < n; ++i) d[i] = y[i] - x[i];
    return wrapped(d, s.angles);
}

}  // namespace

std::vector<double> halfPeriodMap(const ODESystem& system, const SinusoidalDriver& driver, const HalfPeriodSettings& s,
                                  const std::vector<double>& state, std::vector<double>* jacobian) {
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("half-period map needs a driver with positive frequency");
    if (s.stepsPerPeriod < 16 || s.stepsPerPeriod > 1000000 || s.stepsPerPeriod % 2)
        throw std::invalid_argument("half-period map: steps per period must be even and in 16..1000000");
    const std::size_t n = state.size();
    const auto S = signs(s, n);
    auto y = halfFlow(system, driver, s.stepsPerPeriod / 2, state, jacobian);
    for (std::size_t i = 0; i < n; ++i) y[i] *= S[i];
    if (jacobian)
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) (*jacobian)[i * n + j] *= S[i];
    return y;
}

double halfPeriodDefect(const ODESystem& system, const SinusoidalDriver& driver, const HalfPeriodSettings& s,
                        const std::vector<double>& state) {
    const auto qq = halfPeriodMap(system, driver, s, halfPeriodMap(system, driver, s, state));
    StroboscopicSettings strobe;
    strobe.stepsPerPeriod = s.stepsPerPeriod;
    strobe.angles = s.angles;
    const auto p = stroboscopicMap(system, driver, strobe, state);
    std::vector<double> d(p.size());
    for (std::size_t i = 0; i < p.size(); ++i) d[i] = qq[i] - p[i];
    return maxNorm(wrapped(d, s.angles));
}

ForcedOrbit halfPeriodOrbit(const ODESystem& system, const SinusoidalDriver& driver, const HalfPeriodSettings& s,
                            std::vector<double> x, std::size_t p, double tolerance, std::size_t maxIterations) {
    if (p == 0) throw std::invalid_argument("half-period orbit: period must be positive");
    const std::size_t n = x.size();
    ForcedOrbit orbit;
    orbit.period = p;
    auto f = residual(system, driver, s, x, p, orbit);
    double r = maxNorm(f);
    for (std::size_t it = 0; it < maxIterations && r > tolerance; ++it) {
        auto a = orbit.monodromy;
        for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= 1;
        for (auto& v : f) v = -v;
        const auto dx = solveSquare(a, f, n);
        bool improved = false;
        double lambda = 1;
        for (int halving = 0; halving < 12; ++halving, lambda /= 2) {   // damped Newton
            std::vector<double> trial = x;
            for (std::size_t i = 0; i < n; ++i) trial[i] += lambda * dx[i];
            ForcedOrbit candidate;
            candidate.period = p;
            const auto ft = residual(system, driver, s, trial, p, candidate);
            const double rt = maxNorm(ft);
            if (std::isfinite(rt) && rt < r) { x = trial; f = ft; r = rt; orbit = std::move(candidate); improved = true; break; }
        }
        orbit.iterations = it + 1;
        if (!improved) break;
    }
    if (!(r <= tolerance))
        throw std::runtime_error("half-period orbit: Newton did not converge (residual " + std::to_string(r) + ")");
    orbit.residual = r;
    for (auto& point : orbit.points) point = wrapped(point, s.angles);
    orbit.multipliers = numerics::eigensystem(orbit.monodromy, n, false).eigenvalues;
    return orbit;
}

std::vector<std::vector<double>> halfPeriodIterates(const ODESystem& system, const SinusoidalDriver& driver,
                                                    const HalfPeriodSettings& s, std::vector<double> x, std::size_t settle,
                                                    std::size_t count) {
    for (std::size_t k = 0; k < settle; ++k) x = wrapped(halfPeriodMap(system, driver, s, x), s.angles);
    std::vector<std::vector<double>> out;
    out.reserve(count);
    for (std::size_t k = 0; k < count; ++k) {
        out.push_back(x);
        x = wrapped(halfPeriodMap(system, driver, s, x), s.angles);
    }
    return out;
}

}  // namespace dynsyslab::core
