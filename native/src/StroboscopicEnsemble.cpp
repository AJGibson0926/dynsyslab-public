// Ensemble transport by the stroboscopic map, with optional additive noise (StroboscopicEnsemble.hpp).
#include <dynsyslab/core/StroboscopicEnsemble.hpp>

#include "IntegratorTableaus.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <thread>

namespace dynsyslab::core {
namespace {
using namespace detail::tableau;

constexpr double kPi = 3.141592653589793238462643383279502884;

// SplitMix64 (Steele, Lea & Flood, OOPSLA 2014): one independent stream per trajectory, keyed by seed and index.
struct SplitMix {
    std::uint64_t state;
    std::uint64_t next() {
        std::uint64_t z = (state += 0x9E3779B97F4A7C15ull);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
        return z ^ (z >> 31);
    }
    double uniform() { return (double(next() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }   // in (0, 1)
};

// Standard normal deviates by the Box-Muller transform (Box & Muller 1958, Ann. Math. Stat. 29:610).
struct Normal {
    SplitMix bits;
    bool cached{false};
    double spare{};
    double draw() {
        if (cached) { cached = false; return spare; }
        const double r = std::sqrt(-2 * std::log(bits.uniform())), a = 2 * kPi * bits.uniform();
        spare = r * std::sin(a);
        cached = true;
        return r * std::cos(a);
    }
};

double observe(const EnsembleObservable& g, const std::vector<double>& d) {
    double v = 1;
    for (std::size_t j = 0; j < g.powers.size(); ++j)
        for (std::size_t p = 0; p < g.powers[j]; ++p) v *= d[j];
    if (!g.signVector.empty()) {
        double s = 0;
        for (std::size_t j = 0; j < d.size(); ++j) s += g.signVector[j] * d[j];
        v *= (s > 0) - (s < 0);
    }
    return v;
}

struct Worker {
    const ODESystem* system;
    const SinusoidalDriver* driver;
    const EnsembleSettings* settings;
    std::size_t n;
    std::vector<std::vector<double>> k;
    std::vector<double> w;

    void rhs(double t, const double* z, double* dz) const {
        const double u = driver->amplitude * std::cos(2 * kPi * driver->frequencyHz * t + driver->phaseRadians);
        system->rhsWithInput(t, z, u, dz);
    }
    // One forcing period from local time 0 (the drive is T-periodic, so every period starts at t = 0).
    void period(std::vector<double>& z, Normal* noise) {
        const std::size_t steps = settings->stepsPerPeriod;
        const double h = 1.0 / driver->frequencyHz / double(steps), root = std::sqrt(h);
        for (std::size_t m = 0; m < steps; ++m) {
            const double t = double(m) * h;
            for (std::size_t i = 0; i < 12; ++i) {
                for (std::size_t q = 0; q < n; ++q) {
                    double acc = 0;
                    for (std::size_t j = 0; j < i; ++j) acc += dop853A[i][j] * k[j][q];
                    w[q] = z[q] + h * acc;
                }
                rhs(t + dop853C[i] * h, w.data(), k[i].data());
            }
            for (std::size_t q = 0; q < n; ++q) {
                double acc = 0;
                for (std::size_t i = 0; i < 12; ++i) acc += dop853B[i] * k[i][q];
                z[q] += h * acc;
            }
            if (noise)
                for (std::size_t q = 0; q < n; ++q)
                    if (settings->noise[q] != 0) z[q] += settings->noise[q] * root * noise->draw();
        }
        for (std::size_t q = 0; q < n; ++q)
            if (!std::isfinite(z[q])) throw std::runtime_error("stroboscopic ensemble: a trajectory is not finite");
    }
};

}  // namespace

EnsembleRelaxation stroboscopicEnsemble(const std::vector<const ODESystem*>& workers, const SinusoidalDriver& driver,
                                        const EnsembleSettings& settings, const std::vector<std::vector<double>>& starts,
                                        const std::vector<double>& weights, const std::vector<double>& centre,
                                        const std::vector<EnsembleObservable>& observables, std::size_t periods) {
    if (workers.empty() || !workers.front()) throw std::invalid_argument("stroboscopic ensemble: no system");
    if (!(driver.frequencyHz > 0)) throw std::invalid_argument("stroboscopic ensemble: the driver needs a positive frequency");
    if (settings.stepsPerPeriod < 8 || settings.stepsPerPeriod > 100000)
        throw std::invalid_argument("stroboscopic ensemble: steps per period out of range");
    const std::size_t n = workers.front()->descriptor().stateDimension;
    if (starts.empty() || weights.size() != starts.size()) throw std::invalid_argument("stroboscopic ensemble: starts and weights");
    if (centre.size() != n) throw std::invalid_argument("stroboscopic ensemble: centre dimension");
    if (!settings.noise.empty() && settings.noise.size() != n) throw std::invalid_argument("stroboscopic ensemble: noise dimension");
    for (const auto& s : starts) if (s.size() != n) throw std::invalid_argument("stroboscopic ensemble: start dimension");
    for (const auto& g : observables)
        if (g.powers.size() > n || (!g.signVector.empty() && g.signVector.size() != n))
            throw std::invalid_argument("stroboscopic ensemble: observable dimension");
    for (const auto a : settings.angles) if (a >= n) throw std::invalid_argument("stroboscopic ensemble: angle component");
    bool noisy = false;
    for (const double s : settings.noise) {
        if (!std::isfinite(s) || s < 0) throw std::invalid_argument("stroboscopic ensemble: noise must be finite and >= 0");
        noisy = noisy || s > 0;
    }

    const std::size_t m = observables.size(), threads = workers.size();
    std::vector<std::vector<double>> partial(threads, std::vector<double>((periods + 1) * m, 0.0));
    std::vector<std::string> errors(threads);
    auto run = [&](std::size_t id) {
        try {
            Worker wk{workers[id], &driver, &settings, n, std::vector<std::vector<double>>(12, std::vector<double>(n)),
                      std::vector<double>(n)};
            auto& acc = partial[id];
            std::vector<double> d(n);
            for (std::size_t i = id; i < starts.size(); i += threads) {
                auto z = starts[i];
                Normal noise{SplitMix{settings.seed * 0x9E3779B97F4A7C15ull + i}};
                for (std::size_t t = 0;; ++t) {
                    for (std::size_t q = 0; q < n; ++q) d[q] = z[q] - centre[q];
                    for (const auto a : settings.angles) d[a] -= 2 * kPi * std::round(d[a] / (2 * kPi));
                    for (std::size_t g = 0; g < m; ++g) acc[t * m + g] += weights[i] * observe(observables[g], d);
                    if (t == periods) break;
                    wk.period(z, noisy ? &noise : nullptr);
                }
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

    EnsembleRelaxation out;
    for (const double w : weights) out.totalWeight += w;
    if (!(out.totalWeight != 0)) throw std::invalid_argument("stroboscopic ensemble: weights sum to zero");
    out.means.assign(periods + 1, std::vector<double>(m, 0.0));
    for (std::size_t t = 0; t <= periods; ++t)
        for (std::size_t g = 0; g < m; ++g) {
            double s = 0;
            for (std::size_t id = 0; id < threads; ++id) s += partial[id][t * m + g];   // summed in thread order
            out.means[t][g] = s / out.totalWeight;
        }
    return out;
}

}  // namespace dynsyslab::core
