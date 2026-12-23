#include <dynsyslab/core/TorusSections.hpp>

#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kTwoPi = 6.283185307179586;

double angleDistance(double a, double b, double wrap) { return std::abs(a - b - wrap * std::round((a - b) / wrap)); }

// Distance of two states with the angle components compared modulo the wrap.
double stateDistance(const std::vector<double>& a, const std::vector<double>& b, const StroboscopicSettings& s, double wrap) {
    double sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const bool angle = std::find(s.angles.begin(), s.angles.end(), i) != s.angles.end();
        const double d = angle ? angleDistance(a[i], b[i], wrap) : a[i] - b[i];
        sum += d * d;
    }
    return std::sqrt(sum);
}

std::vector<double> wrapStart(std::vector<double> x, const StroboscopicSettings& s, double wrap) {
    for (const auto i : s.angles) if (i < x.size()) x[i] -= wrap * std::round(x[i] / wrap);
    return x;
}

// The orbit of the monodromy's real eigen-direction: the flow at x0 +- eps v over the orbit's periods, differenced.
SectionGrid directionField(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                           const std::vector<double>& x0, const std::vector<double>& v, std::size_t periods,
                           std::size_t phases, double wrap) {
    constexpr double eps = 1e-7;
    auto plus = x0, minus = x0;
    for (std::size_t i = 0; i < x0.size(); ++i) { plus[i] += eps * v[i]; minus[i] -= eps * v[i]; }
    auto a = recordSectionGrid(system, driver, settings, plus, 0, periods, phases, wrap);
    const auto b = recordSectionGrid(system, driver, settings, minus, 0, periods, phases, wrap);
    for (std::size_t i = 0; i < a.states.size(); ++i) a.states[i] = (a.states[i] - b.states[i]) / (2 * eps);
    a.angles.clear();   // a vector field, not a position: never wrapped
    return a;
}

// Real eigenvalue/eigenvector pairs (unit vectors) of the monodromy.
std::vector<std::pair<double, std::vector<double>>> realDirections(const ForcedOrbit& orbit) {
    const std::size_t n = orbit.points.front().size();
    const auto e = numerics::eigensystem(orbit.monodromy, n, true);
    std::vector<std::pair<double, std::vector<double>>> out;
    for (std::size_t j = 0; j < n; ++j) {
        if (std::abs(e.eigenvalues[j].imag()) > 1e-9 * (1 + std::abs(e.eigenvalues[j].real()))) continue;
        std::vector<double> column(n);
        double length = 0;
        for (std::size_t i = 0; i < n; ++i) { column[i] = e.rightEigenvectors[i * n + j].real(); length += column[i] * column[i]; }
        length = std::sqrt(length);
        if (!(length > 0)) continue;
        for (auto& c : column) c /= length;
        // M v = lambda v is a column eigenvector; the solver may return its transpose convention, so check the residual.
        double residual = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double mv = 0;
            for (std::size_t k = 0; k < n; ++k) mv += orbit.monodromy[i * n + k] * column[k];
            residual += std::pow(mv - e.eigenvalues[j].real() * column[i], 2);
        }
        if (std::sqrt(residual) > 1e-6 * (1 + std::abs(e.eigenvalues[j].real()))) {
            for (std::size_t i = 0; i < n; ++i) column[i] = e.rightEigenvectors[j * n + i].real();
            length = 0;
            for (const auto c : column) length += c * c;
            length = std::sqrt(length);
            if (!(length > 0)) continue;
            for (auto& c : column) c /= length;
        }
        out.emplace_back(e.eigenvalues[j].real(), std::move(column));
    }
    return out;
}

SectionOrbit describe(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                      ForcedOrbit orbit, bool attractor, const SectionOrbitOptions& options) {
    SectionOrbit out;
    const auto stability = orbitStability(orbit, 1e-5);   // nearer to the unit circle than that it is at a bifurcation
    out.stability = stability.type;
    out.attractor = attractor || stability.type == "sink";
    out.critical = criticalMultiplierKind(orbit.multipliers, options.criticalTolerance);
    out.instability = instabilityKind(orbit.multipliers);
    const auto& x0 = orbit.points.front();
    out.loop = recordSectionGrid(system, driver, settings, x0, 0, orbit.period, options.phases, options.wrap);
    for (auto& [multiplier, vector] : realDirections(orbit))
        out.directions.push_back({multiplier, directionField(system, driver, settings, x0, vector, orbit.period, options.phases, options.wrap)});
    out.orbit = std::move(orbit);
    return out;
}

bool sameOrbit(const ForcedOrbit& a, const ForcedOrbit& b, const StroboscopicSettings& s, double wrap) {
    return sameForcedOrbit(a, b, s, wrap);
}

}  // namespace

double orbitUncertainty(const ForcedOrbit& orbit, double tolerance) {
    double nearest = std::numeric_limits<double>::infinity();
    for (const auto& m : orbit.multipliers) nearest = std::min(nearest, std::abs(m - 1.0));
    return std::clamp(tolerance / std::max(nearest, 1e-300), 1e-5, 2e-3);
}

bool sameForcedOrbit(const ForcedOrbit& a, const ForcedOrbit& b, const StroboscopicSettings& s, double wrap, double tolerance) {
    if (a.period != b.period) return false;
    const double within = std::max(orbitUncertainty(a, tolerance), orbitUncertainty(b, tolerance));
    for (const auto& p : a.points) {
        double best = std::numeric_limits<double>::infinity();
        for (const auto& q : b.points) best = std::min(best, stateDistance(p, q, s, wrap));
        if (best > within) return false;
    }
    return true;
}

SectionGrid recordSectionGrid(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                              std::vector<double> start, std::size_t settlePeriods, std::size_t periods, std::size_t phases,
                              double wrap) {
    if (!periods || phases < 4) throw std::invalid_argument("section grid: need periods and at least 4 phases");
    for (std::size_t k = 0; k < settlePeriods; ++k) start = stroboscopicMap(system, driver, settings, start);
    start = wrapStart(std::move(start), settings, wrap);
    SectionGrid grid;
    grid.phases = phases;
    grid.dimension = start.size();
    grid.angles = settings.angles;
    grid.wrap = wrap;
    grid.states.reserve((periods * phases + 1) * start.size());
    std::vector<double> chunk, state = start;
    for (std::size_t k = 0; k < periods; ++k) {
        state = sampleStroboscopicPeriod(system, driver, settings, state, phases, chunk);
        grid.states.insert(grid.states.end(), chunk.begin(), chunk.end());
    }
    grid.states.insert(grid.states.end(), state.begin(), state.end());
    return grid;
}

SettledAttractor settleAttractor(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                                 std::vector<double> start, std::size_t maxPeriods, std::size_t maxPeriod, double wrap, double tolerance) {
    // The Taylor period map where the equations allow it (TaylorPeriodMap.hpp): several times faster at the same accuracy.
    auto quick = settings;
    if (quick.integrator != "taylor") { quick.integrator = "taylor"; quick.stepsPerPeriod = 48; }
    std::vector<double> x = wrapStart(std::move(start), settings, wrap);
    SettledAttractor out;
    try { (void)stroboscopicMap(system, driver, quick, x); } catch (const std::exception&) { quick = settings; }
    const std::size_t block = 2 * maxPeriod;
    std::vector<std::vector<double>> images{x};      // the last block
    int attempts = 0;
    while (out.periods < maxPeriods && !out.orbit) {
        if (images.size() > 1) images.assign(1, images.back());
        for (std::size_t k = 0; k < block; ++k)
            images.push_back(wrapStart(stroboscopicMap(system, driver, quick, images.back()), settings, wrap));
        out.periods += block;
        const auto last = images.size() - 1;
        std::vector<std::size_t> failed;             // a multiple of a period that failed recurs as well, and costs more
        for (std::size_t p = 1; p <= maxPeriod && attempts < 6; ++p) {
            if (std::any_of(failed.begin(), failed.end(), [&](std::size_t f) { return p % f == 0; })) continue;
            const double now = stateDistance(images[last], images[last - p], settings, wrap);
            // Recurring, and closing in: a chaotic orbit's chance return is seldom both.
            if (now > 2e-2 || now > stateDistance(images[p], images[0], settings, wrap) + 1e-9) continue;
            ++attempts;
            failed.push_back(p);
            try {
                // Newton on the quick map, then on the caller's: from there one or two steps are left.
                const std::vector<std::vector<double>> guess(images.end() - std::ptrdiff_t(p), images.end());
                auto orbit = forcedOrbitShooting(system, driver, settings, quick.integrator == settings.integrator ? guess
                    : forcedOrbitShooting(system, driver, quick, guess, p, tolerance).points, p, tolerance);
                if (const auto minimal = minimalPeriod(orbit, settings, 1e-6); minimal < p)
                    orbit = forcedOrbitShooting(system, driver, settings,
                        {orbit.points.begin(), orbit.points.begin() + std::ptrdiff_t(minimal)}, minimal, tolerance);
                double largest = 0, gap = std::numeric_limits<double>::infinity();
                for (const auto& m : orbit.multipliers) largest = std::max(largest, std::abs(m));
                for (const auto& q : orbit.points) gap = std::min(gap, stateDistance(images[last], q, settings, wrap));
                if (largest > 1 + 1e-5 || gap > 0.1) continue;   // Newton went to another orbit than the one approached
                out.orbit = std::move(orbit);
                break;
            } catch (const std::exception&) {}
        }
    }
    out.state = out.orbit ? out.orbit->points.front() : images.back();
    return out;
}

SectionGrid recordOrbitGrid(const ODESystem& system, const SinusoidalDriver& driver, const StroboscopicSettings& settings,
                            const ForcedOrbit& orbit, std::size_t periods, std::size_t phases, double wrap) {
    auto grid = recordSectionGrid(system, driver, settings, orbit.points.front(), 0, orbit.period, phases, wrap);
    const std::size_t n = grid.dimension, turn = orbit.period * phases * n;
    std::vector<double> drift(n, 0.0);               // whole turns of the angles over one period of the orbit
    for (const auto i : grid.angles) if (i < n) drift[i] = wrap * std::round((grid.states[turn + i] - grid.states[i]) / wrap);
    const std::size_t turns = (std::max(periods, orbit.period) + orbit.period - 1) / orbit.period;
    const std::vector<double> once(grid.states.begin(), grid.states.begin() + std::ptrdiff_t(turn));
    grid.states.clear();
    grid.states.reserve(turns * turn + n);
    for (std::size_t k = 0; k < turns; ++k)
        for (std::size_t i = 0; i < turn; ++i) grid.states.push_back(once[i] + double(k) * drift[i % n]);
    for (std::size_t i = 0; i < n; ++i) grid.states.push_back(once[i] + double(turns) * drift[i]);
    return grid;
}

std::string criticalMultiplierKind(const std::vector<std::complex<double>>& multipliers, double tolerance) {
    std::string kind;
    double best = tolerance;
    for (const auto& m : multipliers) {
        const bool real = std::abs(m.imag()) < 1e-9 * (1 + std::abs(m));
        if (real) {
            if (std::abs(m.real() + 1) < best) { best = std::abs(m.real() + 1); kind = "flip"; }
            if (std::abs(m.real() - 1) < best) { best = std::abs(m.real() - 1); kind = "fold"; }
        } else if (std::abs(std::abs(m) - 1) < best) { best = std::abs(std::abs(m) - 1); kind = "neimark-sacker"; }
    }
    return kind;
}

std::string instabilityKind(const std::vector<std::complex<double>>& multipliers) {
    std::string kind;
    double largest = 1 + 1e-9;
    for (const auto& m : multipliers) {
        if (!(std::abs(m) > largest)) continue;
        largest = std::abs(m);
        kind = std::abs(m.imag()) > 1e-9 * (1 + std::abs(m)) ? "neimark-sacker" : m.real() < 0 ? "flip" : "fold";
    }
    return kind;
}

std::vector<SectionOrbit> sectionOrbits(const ODESystem& system, const SinusoidalDriver& driver,
                                        const StroboscopicSettings& settings,
                                        const std::vector<std::vector<double>>& starts, const SectionOrbitOptions& options) {
    std::vector<SectionOrbit> result;
    const auto add = [&](ForcedOrbit orbit, bool attractor) {
        for (auto& existing : result)
            if (sameOrbit(existing.orbit, orbit, settings, options.wrap)) { existing.attractor = existing.attractor || attractor; return; }
        result.push_back(describe(system, driver, settings, std::move(orbit), attractor, options));
    };
    double rateLow = 0, rateHigh = 0;
    const std::size_t rate = !settings.angles.empty() && settings.angles[0] == 0 ? 1 : 0;
    const auto widen = [&](const std::vector<double>& x) {
        if (rate < x.size()) { rateLow = std::min(rateLow, x[rate]); rateHigh = std::max(rateHigh, x[rate]); }
    };
    for (const auto& orbit : options.known) {
        for (const auto& x : orbit.points) widen(x);
        add(orbit, true);
    }
    for (const auto& start : starts) {
        const auto settled = settleAttractor(system, driver, settings, start, options.settlePeriods, options.maxAttractorPeriod,
                                             options.wrap, options.tolerance);
        if (settled.orbit) {
            for (const auto& x : settled.orbit->points) widen(x);
            add(*settled.orbit, true);
            continue;
        }
        auto x = settled.state;                      // not periodic: its extent still sets the search box
        for (std::size_t k = 0; k < 2 * options.maxAttractorPeriod; ++k) {
            x = wrapStart(stroboscopicMap(system, driver, settings, x), settings, options.wrap);
            widen(x);
        }
    }
    for (const auto& orbit : options.partners)
        try {
            const auto before = result.size();
            const auto solved = forcedOrbitShooting(system, driver, settings, orbit.points, orbit.period, options.tolerance);
            add(solved, false);
            if (result.size() > before) result.back().partner = true;
        } catch (const std::exception&) {}
    if (options.search) {
        OrbitSearchOptions search;
        search.tolerance = options.tolerance;
        search.maxIterations = 14;
        const double high = std::max(rateHigh, 0.0) * options.rateMargin + 1.5, low = std::min(rateLow, 0.0) * options.rateMargin - 1.5;
        std::vector<std::vector<double>> seeds;
        for (std::size_t i = 0; i < options.seedAngles; ++i)
            for (std::size_t j = 0; j < options.seedRates; ++j) {
                std::vector<double> seed(system.descriptor().stateDimension, 0.0);
                if (seed.size() < 2) continue;
                const std::size_t angle = settings.angles.empty() ? 0 : settings.angles[0];
                seed[angle] = -options.wrap / 2 + options.wrap * (double(i) + .5) / double(options.seedAngles);
                seed[rate] = low + (high - low) * (double(j) + .5) / double(options.seedRates);
                seeds.push_back(std::move(seed));
            }
        // The seed search runs on the Taylor period map (about five times faster than DOP853 for elementary right-hand sides);
        // each cycle found is then polished with the caller's settings.
        auto quick = settings;
        quick.integrator = "taylor";
        quick.stepsPerPeriod = 48;
        for (std::size_t period = 1; period <= options.maxSearchPeriod; ++period) {
            std::vector<ForcedOrbit> found;
            try { found = findForcedOrbits(system, driver, quick, seeds, period, search); }
            catch (const std::exception&) { found = findForcedOrbits(system, driver, settings, seeds, period, search); }
            for (auto& orbit : found)
                try { add(forcedOrbitShooting(system, driver, settings, orbit.points, period, options.tolerance), false); }
                catch (const std::exception&) {}
        }
    }
    std::sort(result.begin(), result.end(), [](const SectionOrbit& a, const SectionOrbit& b) {
        return a.attractor != b.attractor ? a.attractor : a.orbit.period < b.orbit.period; });
    return result;
}

}  // namespace dynsyslab::core
