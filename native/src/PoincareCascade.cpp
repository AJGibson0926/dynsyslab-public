// Flip cascades of autonomous flows on a Poincare return map, and the return-time drift past a flip
// (core/PoincareCascade.hpp; Feigenbaum 1978, J. Stat. Phys. 19:25; Henon 1982, Physica D 5:412).
#include <dynsyslab/core/PoincareCascade.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include "FlipCascadeSupport.hpp"   // detail::flipDeterminant: chi = det(M + I), shared with flip_cascade (stream S2)

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kDelta = 4.669201609102990;

double maxNorm(const std::vector<double>& v) { double s = 0; for (const double x : v) s = std::max(s, std::abs(x)); return s; }
double scaleOf(const std::vector<double>& v) { return std::max(1.0, maxNorm(v)); }
double distance(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s = std::max(s, std::abs(a[i] - b[i]));
    return s;
}

// One map per parameter value; the last is kept, since the search asks for the same value many times running.
class MapCache {
public:
    MapCache(AutonomousFamily family, PoincareSection section, PoincareSettings settings)
        : family_(std::move(family)), section_(std::move(section)), settings_(settings) {}
    const PoincareReturnMap& at(double mu) {
        if (!map_ || !(mu == mu_)) { map_ = std::make_unique<PoincareReturnMap>(family_(mu), section_, settings_); mu_ = mu; }
        return *map_;
    }

private:
    AutonomousFamily family_;
    PoincareSection section_;
    PoincareSettings settings_;
    std::unique_ptr<PoincareReturnMap> map_;
    double mu_{std::numeric_limits<double>::quiet_NaN()};
};

double chiOf(const PoincareOrbit& o) { return detail::flipDeterminant(o.monodromy, o.points.front().size()); }

// Half-period splittings min and max (NaN for odd periods).
std::pair<double, double> splittings(const PoincareOrbit& o) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    if (o.period < 2 || o.period % 2) return {nan, nan};
    double lo = std::numeric_limits<double>::infinity(), hi = 0;
    for (std::size_t i = 0; i < o.period / 2; ++i) {
        const double d = distance(o.points[i], o.points[i + o.period / 2]);
        lo = std::min(lo, d);
        hi = std::max(hi, d);
    }
    return {lo, hi};
}

bool inStabilityWindow(const PoincareOrbit& o) {
    if (!(chiOf(o) > 0)) return false;
    for (const auto& m : o.multipliers) if (std::abs(m) > 1 + 1e-7) return false;
    return true;
}

// The real multiplier nearest -1 and its unit eigenvector at points[0].
double flipEigenvector(const PoincareOrbit& o, std::vector<double>* vector) {
    const std::size_t d = o.points.front().size();
    const auto es = numerics::eigensystem(o.monodromy, d, true);
    std::size_t best = d;
    for (std::size_t i = 0; i < d; ++i)
        if (std::abs(es.eigenvalues[i].imag()) < 1e-9 * (1 + std::abs(es.eigenvalues[i])) &&
            (best == d || std::abs(es.eigenvalues[i].real() + 1) < std::abs(es.eigenvalues[best].real() + 1)))
            best = i;
    if (best == d) return std::numeric_limits<double>::infinity();
    if (vector) {
        vector->assign(d, 0.0);
        double nn = 0;
        for (std::size_t r = 0; r < d; ++r) { (*vector)[r] = es.rightEigenvectors[r * d + best].real(); nn += (*vector)[r] * (*vector)[r]; }
        for (auto& x : *vector) x /= std::sqrt(nn);
    }
    return es.eigenvalues[best].real();
}

PoincareOrbit solve(const PoincareReturnMap& map, const std::vector<double>& guess, std::size_t period, const PoincareCascadeOptions& o) {
    return poincarePeriodicOrbit(map, guess, period, o.orbitTolerance, o.maxNewtonIterations, o.newtonCap);
}

// The attracting doubled cycle near the parent orbit's first point, seeded along the flip vector at growing amplitudes.
bool doubledOrbit(const PoincareReturnMap& map, const PoincareOrbit& parent, const std::vector<double>& v,
                  const PoincareCascadeOptions& o, PoincareOrbit& out) {
    const auto& y0 = parent.points.front();
    const double scale = scaleOf(y0);
    const std::size_t p = parent.period;
    for (const double a : {1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1}) {
        for (const double sign : {1.0, -1.0}) {
            std::vector<double> seed = y0;
            for (std::size_t j = 0; j < seed.size(); ++j) seed[j] += sign * a * scale * v[j];
            try {
                auto c = solve(map, seed, 2 * p, o);
                if (distance(c.points[0], c.points[p]) > 1e3 * o.orbitTolerance * scale && inStabilityWindow(c)) { out = c; return true; }
            } catch (const std::runtime_error&) {
            }
        }
    }
    // Fall back on the attractor: iterate from a small kick, then polish.
    try {
        std::vector<double> y = y0;
        for (std::size_t j = 0; j < y.size(); ++j) y[j] += 1e-3 * scale * v[j];
        for (std::size_t i = 0; i < 400 * p; ++i) y = map(y, false).point;
        auto c = solve(map, y, 2 * p, o);
        if (distance(c.points[0], c.points[p]) > 1e3 * o.orbitTolerance * scale && inStabilityWindow(c)) { out = c; return true; }
    } catch (const std::runtime_error&) {
    }
    return false;
}

PoincareFlip makeFlip(const PoincareReturnMap& map, const PoincareOrbit& orbit, double mu) {
    PoincareFlip f;
    f.period = orbit.period;
    f.parameter = mu;
    f.orbit = orbit;
    f.state = map.lift(orbit.points.front());
    flipEigenvector(orbit, &f.flipVector);
    const auto s = splittings(orbit);
    f.splittingMin = s.first;
    f.splittingMax = s.second;
    return f;
}

}  // namespace

PoincareCascadeReport poincareCascade(const AutonomousFamily& family, const PoincareSection& section, const PoincareSettings& settings,
                                      const std::vector<double>& initialState, const PoincareCascadeOptions& o) {
    if (o.levels < 1 || o.levels > 16) throw std::invalid_argument("poincare cascade: levels must lie in 1..16");
    if (!(o.parameterEnd != o.parameterStart)) throw std::invalid_argument("poincare cascade: empty parameter interval");
    MapCache maps(family, section, settings);
    const double sign = o.parameterEnd > o.parameterStart ? 1.0 : -1.0;
    PoincareCascadeReport report;
    double mu = o.parameterStart;

    // Settle onto the attractor and read its period.
    const auto& map0 = maps.at(mu);
    std::vector<double> y = map0.firstCrossing(initialState).point;
    for (std::size_t i = 0; i < o.settleReturns; ++i) y = map0(y, false).point;
    std::size_t p = 0;
    {
        std::vector<double> z = y;
        for (std::size_t q = 1; q <= o.maxBasePeriod; ++q) {
            z = map0(z, false).point;
            if (distance(z, y) <= o.periodTolerance * scaleOf(y)) { p = q; break; }
        }
    }
    if (!p) throw std::runtime_error("poincare cascade: no attracting cycle of at most max_base_period returns at the start");
    report.basePeriod = p;
    PoincareOrbit orbit = solve(map0, y, p, o), previous = orbit;
    double chiPrev = chiOf(orbit);
    double step = o.initialStep > 0 ? o.initialStep : std::abs(o.parameterEnd - o.parameterStart) / 200;
    const double minStep = 1e-6 * step;
    double lastFlip = std::numeric_limits<double>::quiet_NaN();

    auto stop = [&](const std::string& why) {
        report.stopReason = why;
        report.stoppedAt = mu;
        report.stoppedPeriod = p;
        return report;
    };

    for (std::size_t level = 1; level <= o.levels; ++level) {
        // March until chi changes sign; the step is halved on a failure and restored up to its nominal value after.
        const double nominal = step;
        double prevStep = step;
        for (;;) {
            const double next = mu + sign * step;
            if (sign * (next - o.parameterEnd) > 0) return stop("end of interval");
            std::vector<double> guess = orbit.points.front();
            if (previous.points.size() == orbit.points.size())
                for (std::size_t j = 0; j < guess.size(); ++j)
                    guess[j] += (orbit.points[0][j] - previous.points[0][j]) * std::min(1.0, step / prevStep);
            PoincareOrbit candidate;
            bool ok = false;
            try {
                candidate = solve(maps.at(next), guess, p, o);
                const auto split = splittings(orbit).first;
                ok = !(p > report.basePeriod) ||
                     (distance(candidate.points[0], orbit.points[0]) < 0.5 * split &&
                      distance(candidate.points[0], candidate.points[p / 2]) > 1e3 * o.orbitTolerance * scaleOf(guess));
            } catch (const std::runtime_error&) {
            }
            if (!ok) {
                step *= 0.5;
                if (step < minStep) return stop("lost the cycle");
                continue;
            }
            const double chi = chiOf(candidate);
            if (chi * chiPrev <= 0) {
                // Illinois on chi between mu (chiPrev) and next (chi).
                double a = mu, fa = chiPrev, b = next, fb = chi;
                PoincareOrbit at = candidate;
                for (int it = 0; it < 80 && std::abs(b - a) > o.parameterTolerance * std::max(1.0, std::abs(b)); ++it) {
                    const double c = (a * fb - b * fa) / (fb - fa);
                    at = solve(maps.at(c), at.points.front(), p, o);
                    const double fc = chiOf(at);
                    if (fc == 0) { a = b = c; break; }
                    if (fc * fb < 0) { a = b; fa = fb; } else { fa *= 0.5; }   // Illinois: halve the retained end
                    b = c; fb = fc;
                }
                const double flip = b;
                at = solve(maps.at(flip), at.points.front(), p, o);
                report.flips.push_back(makeFlip(maps.at(flip), at, flip));
                mu = flip;
                orbit = at;
                break;
            }
            previous = orbit;
            orbit = candidate;
            chiPrev = chi;
            prevStep = step;
            mu = next;
            step = std::min(step * 2, nominal);
        }
        if (level == o.levels) break;
        // Switch to the doubled cycle, a short step past the flip.
        const double flip = report.flips.back().parameter;
        const double expected = std::isfinite(lastFlip) ? std::abs(flip - lastFlip) / kDelta : step * o.stepsPerLevel;
        lastFlip = flip;
        step = expected / double(o.stepsPerLevel);
        PoincareOrbit doubled;
        bool found = false;
        for (int tries = 0; tries < 4 && !found; ++tries, step *= 0.5) {
            const double past = flip + sign * step;
            found = doubledOrbit(maps.at(past), orbit, report.flips.back().flipVector, o, doubled);
            if (found) mu = past;
        }
        if (!found) return stop("doubled cycle not found");
        orbit = doubled;
        previous = doubled;
        p *= 2;
        chiPrev = chiOf(orbit);
    }
    report.stopReason = "levels reached";
    report.stoppedAt = mu;
    report.stoppedPeriod = p;
    return report;
}

ReturnTimeDrift returnTimeDrift(const AutonomousFamily& family, const PoincareSection& section, const PoincareSettings& settings,
                                const PoincareFlip& flip, int direction, const std::vector<double>& offsets,
                                const PoincareCascadeOptions& o) {
    MapCache maps(family, section, settings);
    ReturnTimeDrift out;
    for (const double d : offsets) {
        if (!(d > 0)) throw std::invalid_argument("return time drift: offsets must be positive");
        ReturnTimeDriftRow r;
        r.offset = d;
        r.parameter = flip.parameter + double(direction) * d;
        const auto& map = maps.at(r.parameter);
        const auto parent = solve(map, flip.orbit.points.front(), flip.period, o);
        std::vector<double> v;
        r.multiplier = flipEigenvector(parent, &v);
        r.parentPeriod = parent.flowPeriod;
        r.sigma = std::log(std::abs(r.multiplier)) / r.parentPeriod;
        PoincareOrbit doubled;
        if (!(r.multiplier < -1) || !doubledOrbit(map, parent, v, o, doubled))
            throw std::runtime_error("return time drift: no doubled cycle at offset " + std::to_string(d));
        r.doubledPeriod = doubled.flowPeriod;
        r.drift = r.doubledPeriod / (2 * r.parentPeriod) - 1;
        r.ratio = -r.drift / r.sigma;
        r.splitting = distance(doubled.points[0], doubled.points[flip.period]);
        out.rows.push_back(r);
    }
    if (out.rows.size() >= 2) {
        auto rows = out.rows;
        std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) { return a.offset < b.offset; });
        const auto& a = rows[0];
        const auto& b = rows[1];
        out.limit = a.ratio - a.offset * (b.ratio - a.ratio) / (b.offset - a.offset);
    } else if (!out.rows.empty()) {
        out.limit = out.rows.front().ratio;
    }
    return out;
}

PlanarFamily poincarePlanarFamily(const AutonomousFamily& family, const PoincareSection& section, const PoincareSettings& settings) {
    auto cache = std::make_shared<MapCache>(family, section, settings);
    return [cache](double mu, double* z, double* j) {
        const auto& map = cache->at(mu);
        if (map.dimension() != 2) throw std::invalid_argument("poincare cascade: merges need a three-dimensional flow");
        const auto r = map({z[0], z[1]}, j != nullptr);
        z[0] = r.point[0];
        z[1] = r.point[1];
        if (j) for (std::size_t i = 0; i < 4; ++i) j[i] = r.jacobian[i];
    };
}

}  // namespace dynsyslab::core
