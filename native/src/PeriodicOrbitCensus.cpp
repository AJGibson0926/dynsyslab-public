// Periodic-orbit census and window order of a period map (PeriodicOrbitCensus.hpp): Bowen 1971 (entropy from periodic points);
// Metropolis, Stein & Stein 1973 and Milnor & Thurston 1988 (the U-sequence).
#include <dynsyslab/core/PeriodicOrbitCensus.hpp>
#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
double wrapAngle(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }
}  // namespace

OrbitCensus periodicOrbitCensus(const TaylorPeriodMap& map, const OrbitCensusOptions& o,
                                const std::vector<std::vector<double>>& extra) {
    const std::size_t dim = map.dimension();
    if (o.low.size() != dim || o.high.size() != dim) throw std::invalid_argument("periodic orbit census: box dimension");
    if (o.maxPeriod < 1 || o.maxPeriod > 64) throw std::invalid_argument("periodic orbit census: max period in 1..64");
    const auto& angles = map.settings().angles;
    const auto isAngle = [&](std::size_t c) { return std::find(angles.begin(), angles.end(), c) != angles.end(); };
    const auto dist = [&](const std::vector<double>& x, const std::vector<double>& y) {
        double s = 0;
        for (std::size_t c = 0; c < dim; ++c) { const double d = isAngle(c) ? wrapAngle(x[c] - y[c]) : x[c] - y[c]; s += d * d; }
        return std::sqrt(s);
    };
    std::mt19937_64 rng(o.seed);
    // Grid seeds (cell-centred in angle components, endpoints included otherwise).
    std::vector<std::vector<double>> grid;
    if (dim == 2) {
        for (std::size_t j = 0; j < o.grid; ++j)
            for (std::size_t i = 0; i < o.grid; ++i) {
                std::vector<double> x(2);
                for (std::size_t c = 0; c < 2; ++c) {
                    const std::size_t k = c == 0 ? i : j;
                    const double t = isAngle(c) ? double(k) / double(o.grid) : (o.grid > 1 ? double(k) / double(o.grid - 1) : 0.5);
                    x[c] = o.low[c] + t * (o.high[c] - o.low[c]);
                }
                grid.push_back(std::move(x));
            }
    } else {
        grid = randomStates(o.low, o.high, o.grid * o.grid, o.seed);
    }
    // Short transient orbits: their close returns shadow the saddle's periodic orbits.
    std::vector<std::vector<std::vector<double>>> transients(std::min(o.transientStarts, grid.size()));
    numerics::parallelRows(transients.size(), [&](std::size_t s) {
        std::vector<double> x = grid[(s * grid.size()) / std::max<std::size_t>(1, std::min(o.transientStarts, grid.size()))];
        std::vector<std::vector<double>> orbit;
        try {
            map.advance(x.data(), 2);
            for (std::size_t k = 0; k < o.transientLength; ++k) { map.advance(x.data(), 1); orbit.push_back(x); }
        } catch (const std::runtime_error&) {
        }
        transients[s] = std::move(orbit);
    }, o.threads);
    OrbitCensus out;
    out.prime.assign(o.maxPeriod, 0);
    out.saddles.assign(o.maxPeriod, 0);
    out.fixedPoints.assign(o.maxPeriod, 0);
    auto newton = o.newton;
    for (std::size_t c = 0; c < dim; ++c)
        if (!isAngle(c)) newton.bound = std::min(newton.bound, 3 * std::max(std::abs(o.low[c]), std::abs(o.high[c])));
    const bool screened = o.screenOrder && o.screenSteps
        && o.screenOrder * o.screenOrder * o.screenSteps < map.settings().order * map.settings().order * map.settings().stepsPerPeriod;
    const auto coarse = screened ? map.resampled(o.screenOrder, o.screenSteps) : map.resampled(map.settings().order, map.settings().stepsPerPeriod);
    auto trial = newton;
    trial.stateOnly = true;
    if (screened) { trial.tolerance = std::max(trial.tolerance, 1e-8); trial.stepTolerance = std::max(trial.stepTolerance, 1e-9); }
    const auto known = [&](const std::vector<double>& x, std::size_t n) {   // a cycle listed already, whose period divides n
        return std::any_of(out.orbits.begin(), out.orbits.end(), [&](const auto& q) {
            return n % q.period == 0 && std::any_of(q.points.begin(), q.points.end(), [&](const auto& p) { return dist(p, x) < o.dedupe; }); });
    };
    for (std::size_t n = 1; n <= o.maxPeriod; ++n) {
        std::vector<std::vector<double>> seeds;
        if (o.gridSamples && n > 2 && o.gridSamples < grid.size()) {
            std::vector<std::size_t> idx(grid.size());
            for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
            std::shuffle(idx.begin(), idx.end(), rng);
            for (std::size_t i = 0; i < o.gridSamples; ++i) seeds.push_back(grid[idx[i]]);
        } else {
            seeds = grid;
        }
        std::vector<std::vector<double>> close;
        for (const auto& orbit : transients)
            for (std::size_t k = 0; k + n < orbit.size(); ++k)
                if (dist(orbit[k], orbit[k + n]) < o.closeReturn) close.push_back(orbit[k]);
        if (close.size() > o.maxCloseReturns) { std::shuffle(close.begin(), close.end(), rng); close.resize(o.maxCloseReturns); }
        seeds.insert(seeds.end(), close.begin(), close.end());
        seeds.insert(seeds.end(), extra.begin(), extra.end());
        out.seeds += seeds.size();
        std::vector<std::vector<double>> settled(seeds.size());
        numerics::parallelRows(seeds.size(), [&](std::size_t i) {
            auto c = periodMapCycle(coarse, seeds[i], n, trial);
            if (c.converged) settled[i] = std::move(c.points[0]);
        }, o.threads);
        for (const auto& s : settled) {
            if (s.empty() || known(s, n)) continue;
            const auto c = periodMapCycle(map, s, n, newton);
            if (!c.converged || n % c.period || known(c.points[0], c.period)) continue;
            out.orbits.push_back({c.period, c.points, c.largestMultiplier});
            ++out.prime[c.period - 1];
            if (c.largestMultiplier > 1) ++out.saddles[c.period - 1];
        }
    }
    for (std::size_t n = 1; n <= o.maxPeriod; ++n) {
        std::size_t fix = 0;
        for (std::size_t p = 1; p <= n; ++p) if (n % p == 0) fix += p * out.prime[p - 1];
        out.fixedPoints[n - 1] = fix;
        out.entropyEstimate.push_back(std::log(double(std::max<std::size_t>(fix, 1))) / double(n));
    }
    return out;
}

std::vector<Window> windowsFromPeriods(const std::vector<double>& parameters, const std::vector<std::size_t>& periods) {
    if (parameters.size() != periods.size()) throw std::invalid_argument("windows: one period per parameter");
    std::vector<Window> out;
    for (std::size_t i = 0; i < periods.size(); ++i) {
        if (!out.empty() && out.back().period == periods[i] && i > 0 && periods[i - 1] == periods[i]) { out.back().to = parameters[i]; continue; }
        out.push_back({periods[i], parameters[i], parameters[i]});
    }
    return out;
}

std::vector<Window> logisticUSequence(std::size_t maxPeriod, std::size_t grid) {
    const double r0 = 3.5699456718709449, r1 = 4.0;
    const auto g = [](double r, std::size_t p) { double x = 0.5; for (std::size_t k = 0; k < p; ++k) x = r * x * (1 - x); return x - 0.5; };
    std::vector<Window> out;
    for (std::size_t p = 1; p <= maxPeriod; ++p) {
        double prevR = r0, prevG = g(r0, p);
        for (std::size_t i = 1; i <= grid; ++i) {
            const double r = r0 + (r1 - r0) * double(i) / double(grid), gr = g(r, p);
            if ((prevG < 0) != (gr < 0)) {
                double a = prevR, b = r, ga = prevG;
                for (int it = 0; it < 80; ++it) {
                    const double m = 0.5 * (a + b), gm = g(m, p);
                    if ((gm < 0) == (ga < 0)) { a = m; ga = gm; } else b = m;
                }
                const double root = 0.5 * (a + b);
                bool minimal = true;
                for (std::size_t d = 1; d < p; ++d) if (p % d == 0 && std::abs(g(root, d)) < 1e-9) minimal = false;
                if (minimal) out.push_back({p, root, root});
            }
            prevR = r; prevG = gr;
        }
    }
    std::sort(out.begin(), out.end(), [](const Window& a, const Window& b) { return a.from < b.from; });
    return out;
}

bool followsUSequence(const std::vector<Window>& windows, const std::vector<Window>& u, std::size_t maxPeriod) {
    std::vector<std::size_t> seen;
    for (const auto& w : windows)
        if (w.period && w.period <= maxPeriod && (seen.empty() || seen.back() != w.period)) seen.push_back(w.period);
    std::size_t j = 0;
    for (const auto& w : u) if (j < seen.size() && w.period == seen[j]) ++j;
    return j == seen.size();
}

}  // namespace dynsyslab::core
