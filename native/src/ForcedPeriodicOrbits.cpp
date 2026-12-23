// Stroboscopic map, periodic orbits and flip cascades of a periodically driven system (ForcedPeriodicOrbits.hpp).
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/TaylorPeriodMap.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include "IntegratorTableaus.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>

namespace dynsyslab::core {
namespace {
using namespace detail::tableau;

constexpr double kPi = 3.141592653589793238462643383279502884;

double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

double norm(const std::vector<double>& v) { double s = 0; for (const double x : v) s += x * x; return std::sqrt(s); }

// The variational equation uses the derivative of the same explicitly forced field.
void field(const ODESystem& system, const SinusoidalDriver& driver, double t, const double* z, double* dz, std::size_t n,
           bool variational) {
    // SinusoidalDriver::value, inlined: this library does not link the foundation library
    const double u = driver.amplitude * std::cos(2 * kPi * driver.frequencyHz * t + driver.phaseRadians);
    system.rhsWithInput(t, z, u, dz);
    if (!variational) return;
    const auto a = system.jacobianWithInput(t, z, u);
    const double* phi = z + n;
    double* dphi = dz + n;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            double s = 0;
            for (std::size_t k = 0; k < n; ++k) s += a[i * n + k] * phi[k * n + j];
            dphi[i * n + j] = s;
        }
}

std::vector<double> solveSquare(std::vector<double> a, std::vector<double> b, std::size_t n) {   // partial pivoting
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("forced periodic orbit: singular Newton matrix (a multiplier is 1)");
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

std::vector<double> wrapped(std::vector<double> d, const StroboscopicSettings& s) {
    for (const auto i : s.angles) if (i < d.size()) d[i] = wrapAngle(d[i]);
    return d;
}

// P^p(x) - x with the orbit points and the monodromy.
std::vector<double> periodResidual(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                   const std::vector<double>& x, std::size_t period, ForcedOrbit* orbit) {
    const std::size_t n = x.size();
    std::vector<double> m(n * n, 0.0), y = x, d;
    for (std::size_t i = 0; i < n; ++i) m[i * n + i] = 1;
    if (orbit) orbit->points.clear();
    for (std::size_t k = 0; k < period; ++k) {
        if (orbit) orbit->points.push_back(y);
        std::vector<double> step;
        y = stroboscopicMap(system, driver, s, y, &step);
        std::vector<double> next(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                double v = 0;
                for (std::size_t l = 0; l < n; ++l) v += step[i * n + l] * m[l * n + j];
                next[i * n + j] = v;
            }
        m = std::move(next);
    }
    if (orbit) orbit->monodromy = m;
    d.resize(n);
    for (std::size_t i = 0; i < n; ++i) d[i] = y[i] - x[i];
    return wrapped(d, s);
}

}  // namespace

static std::vector<double> integratePeriod(const ODESystem& system, const SinusoidalDriver& driver,
    const StroboscopicSettings& s, const std::vector<double>& state, std::vector<double>* monodromy,
    std::size_t sampleStride, std::vector<double>* samples) {
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("stroboscopic map needs a driver with positive frequency");
    if (s.integrator == "taylor" && !samples)   // TaylorPeriodMap.hpp, compiled once per thread and system
        return cachedTaylorPeriodMap(system, driver, TaylorSettings{s.taylorOrder, s.stepsPerPeriod, {}}).flow(state, 1, monodromy);
    if (s.integrator != "dop853" && s.integrator != "taylor")
        throw std::invalid_argument("stroboscopic map: integrator must be dop853 or taylor, not \"" + s.integrator + "\"");
    if (s.stepsPerPeriod < 8 || s.stepsPerPeriod > 1000000) throw std::invalid_argument("stroboscopic map: steps per period out of range");
    const std::size_t n = state.size();
    const bool variational = monodromy != nullptr;
    const std::size_t size = variational ? n + n * n : n;
    std::vector<double> z(size, 0.0);
    std::copy(state.begin(), state.end(), z.begin());
    if (variational) for (std::size_t i = 0; i < n; ++i) z[n + i * n + i] = 1;
    const double h = 1.0 / driver.frequencyHz / double(s.stepsPerPeriod);
    std::vector<std::vector<double>> k(12, std::vector<double>(size));
    std::vector<double> w(size);
    for (std::size_t step = 0; step < s.stepsPerPeriod; ++step) {
        if (samples && step % sampleStride == 0)
            samples->insert(samples->end(), z.begin(), z.begin() + std::ptrdiff_t(n));
        const double t = double(step) * h;
        for (std::size_t i = 0; i < 12; ++i) {
            for (std::size_t q = 0; q < size; ++q) {
                double acc = 0;
                for (std::size_t j = 0; j < i; ++j) acc += dop853A[i][j] * k[j][q];
                w[q] = z[q] + h * acc;
            }
            field(system, driver, t + dop853C[i] * h, w.data(), k[i].data(), n, variational);
        }
        for (std::size_t q = 0; q < size; ++q) {
            double acc = 0;
            for (std::size_t i = 0; i < 12; ++i) acc += dop853B[i] * k[i][q];
            z[q] += h * acc;
        }
    }
    for (std::size_t q = 0; q < n; ++q)
        if (!std::isfinite(z[q])) throw std::runtime_error("stroboscopic map: the solution is not finite");
    if (variational) monodromy->assign(z.begin() + std::ptrdiff_t(n), z.end());
    return {z.begin(), z.begin() + std::ptrdiff_t(n)};
}

std::vector<double> stroboscopicMap(const ODESystem& system, const SinusoidalDriver& driver,
    const StroboscopicSettings& settings, const std::vector<double>& state, std::vector<double>* monodromy) {
    return integratePeriod(system, driver, settings, state, monodromy, 1, nullptr);
}

StroboscopicImages stroboscopicPowers(const std::vector<const ODESystem*>& workers, const SinusoidalDriver& driver,
    const StroboscopicSettings& s, const std::vector<std::vector<double>>& points, std::size_t periods, bool monodromy) {
    if (workers.empty() || !workers.front()) throw std::invalid_argument("stroboscopic powers: no system");
    if (periods == 0) throw std::invalid_argument("stroboscopic powers: periods must be positive");
    const std::size_t n = workers.front()->descriptor().stateDimension, count = points.size();
    for (const auto& p : points) if (p.size() != n) throw std::invalid_argument("stroboscopic powers: point dimension");
    for (const auto a : s.angles) if (a >= n) throw std::invalid_argument("stroboscopic powers: angle component");
    StroboscopicImages out;
    out.images.assign(count, {});
    if (monodromy) out.monodromies.assign(count, {});
    const std::size_t threads = std::min(workers.size(), std::max<std::size_t>(count, 1));
    std::vector<std::string> errors(threads);
    auto run = [&](std::size_t id) {
        try {
            for (std::size_t i = id; i < count; i += threads) {
                std::vector<double> y = points[i], m, step, next(n * n);
                if (monodromy) { m.assign(n * n, 0.0); for (std::size_t r = 0; r < n; ++r) m[r * n + r] = 1; }
                for (std::size_t k = 0; k < periods; ++k) {
                    y = stroboscopicMap(*workers[id], driver, s, y, monodromy ? &step : nullptr);
                    for (const auto a : s.angles) y[a] = wrapAngle(y[a]);
                    if (!monodromy) continue;
                    for (std::size_t r = 0; r < n; ++r)
                        for (std::size_t c = 0; c < n; ++c) {
                            double v = 0;
                            for (std::size_t l = 0; l < n; ++l) v += step[r * n + l] * m[l * n + c];
                            next[r * n + c] = v;
                        }
                    m.swap(next);
                }
                for (const auto a : s.angles) y[a] = points[i][a] + wrapAngle(y[a] - points[i][a]);
                out.images[i] = std::move(y);
                if (monodromy) out.monodromies[i] = std::move(m);
            }
        } catch (const std::exception& e) {
            errors[id] = e.what();
        }
    };
    if (threads == 1) {
        run(0);
    } else {
        std::vector<std::thread> pool;
        for (std::size_t id = 0; id < threads; ++id) pool.emplace_back(run, id);
        for (auto& th : pool) th.join();
    }
    for (const auto& e : errors) if (!e.empty()) throw std::runtime_error(e);
    return out;
}

std::vector<double> sampleStroboscopicPeriod(const ODESystem& system, const SinusoidalDriver& driver,
    const StroboscopicSettings& settings, const std::vector<double>& state, std::size_t phaseCount,
    std::vector<double>& phaseStates) {
    if (!phaseCount || settings.stepsPerPeriod < phaseCount || settings.stepsPerPeriod % phaseCount)
        throw std::invalid_argument("Phase count must divide the integration steps per forcing period");
    phaseStates.clear();
    phaseStates.reserve(phaseCount * state.size());
    return integratePeriod(system, driver, settings, state, nullptr, settings.stepsPerPeriod / phaseCount, &phaseStates);
}

ForcedOrbit forcedPeriodicOrbit(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& s,
                                std::vector<double> x, std::size_t period, double tolerance, std::size_t maxIterations) {
    if (period == 0) throw std::invalid_argument("forced periodic orbit: period must be positive");
    const std::size_t n = x.size();
    ForcedOrbit orbit;
    orbit.period = period;
    auto f = periodResidual(system, driver, s, x, period, &orbit);
    double r = norm(f);
    for (std::size_t it = 0; it < maxIterations; ++it) {
        if (r <= tolerance) { orbit.residual = r; orbit.iterations = it; break; }
        auto a = orbit.monodromy;
        for (std::size_t i = 0; i < n; ++i) a[i * n + i] -= 1;
        for (auto& v : f) v = -v;
        const auto dx = solveSquare(a, f, n);
        double lambda = 1;
        bool improved = false;
        for (int halving = 0; halving < 12; ++halving, lambda /= 2) {   // damped Newton
            std::vector<double> trial = x;
            for (std::size_t i = 0; i < n; ++i) trial[i] += lambda * dx[i];
            ForcedOrbit candidate;
            candidate.period = period;
            const auto ft = periodResidual(system, driver, s, trial, period, &candidate);
            const double rt = norm(ft);
            if (std::isfinite(rt) && rt < r) { x = trial; f = ft; r = rt; orbit = std::move(candidate); improved = true; break; }
        }
        if (!improved) break;
        orbit.iterations = it + 1;
    }
    if (!(r <= tolerance))
        throw std::runtime_error("forced periodic orbit: Newton did not converge (residual " + std::to_string(r) + ")");
    orbit.residual = r;
    const auto e = numerics::eigensystem(orbit.monodromy, n, false);
    orbit.multipliers = e.eigenvalues;
    return orbit;
}

}  // namespace dynsyslab::core
