// Analytic query operation "forced_orbit": periodic orbits of any stability (sinks, saddles, sources) of a periodically driven
// system by multiple shooting, with Floquet multipliers, stability type and the crisis exponent of planar saddles
// (core/ForcedOrbitShooting.hpp); optionally continued in the amplitude, and, for the driven pendulum, proved with interval
// enclosures of the multipliers (core/CertifiedSaddle.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"forced_orbit",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//  "period":p, "angle_components":[0], "steps_per_period":256, "tolerance":1e-11,
//  "seeds":[[x, y], ...]            seed states, one Newton solve each (the orbit through x is guessed by iterating P), and/or
//  "orbit_guess":[[x, y], ...]      p guessed cycle points, and/or
//  "seed_grid":{"x":[lo, hi, n], "y":[lo, hi, n]}   a grid of seed states (planar systems),
//  "continuation":{"from_amplitude":A0, "max_step":dA}   the seeds are at A0; each orbit found there is continued to A,
//  "validated":{"omega":1, "amplitude_interval":[lo, hi], "damping":[lo, hi] or {"lo":..,"hi":..} or a number (N m s, as
//               damping_n_m_s; default the system's), "splits":0, "segments":1 (shooting segments per period),
//               "sensitivity":true, "steps_per_period":64, "taylor_order":18}}
//               pendulum only; one run proves the saddle over the whole (damping, amplitude) box, bisecting a failed cell up to
//               `splits` times, and encloses the damping derivatives of the multipliers and of r = ln|a_u| / |ln|a_s||
// Returns dynsyslab.forced-orbits/v1: per distinct cycle of minimal period p its points, multipliers, determinant, type,
// unstable dimension, real eigenvectors of D P^p at points[0], the GORY crisis exponent 1/2 + ln|a_u| / |ln|a_s|| of a planar
// saddle (Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365), and the continuation and certificate when asked.
// Numerical evidence except the certificate (Krawczyk 1969, Computing 4:187; Moore 1977, SIAM J. Numer. Anal. 14:611; Lohner
// 1987, Computer Arithmetic, Teubner), whose rigour is that of numerics/Interval.hpp.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"
#include "PeriodicCurveQuery.hpp"

#include <dynsyslab/core/CertifiedSaddle.hpp>
#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {

json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}
json::Value interval(Interval x) { return json::Value::Array{x.lo, x.hi}; }
json::Value intervalPair(const numerics::IVec2& x) { return json::Value::Array{interval(x[0]), interval(x[1])}; }
// A parameter interval as [lo, hi], {"lo": .., "hi": ..} or a number; `fallback` when absent.
std::pair<double, double> parameterRange(const json::Value& v, double fallback) {
    if (std::holds_alternative<json::Value::Array>(v.storage())) return {v.array().at(0).number(), v.array().at(1).number()};
    if (std::holds_alternative<json::Value::Object>(v.storage())) return {v.at("lo").number(), v.at("hi").number()};
    const double x = v.number(fallback);
    return {x, x};
}
json::Value sign(Interval x) { return x.lo > 0 ? "positive" : x.hi < 0 ? "negative" : "undetermined"; }
json::Value sensitivity(const c::SaddleSensitivity& s) {
    json::Value::Object out{{"proved", s.proved}};
    if (!s.proved) return out;
    out["orbit_shift"] = intervalPair(s.orbitShift);
    out["trace"] = interval(s.trace);
    out["unstable_multiplier"] = interval(s.unstable);
    out["stable_multiplier"] = interval(s.stable);
    out["log_unstable"] = interval(s.logUnstable);
    out["ratio"] = interval(s.ratio);
    out["ratio_derivative"] = interval(s.ratioDerivative);
    out["ratio_derivative_sign"] = sign(s.ratioDerivative);
    return out;
}
std::vector<double> vectorOf(const json::Value& v) {
    std::vector<double> out;
    for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}

// Real eigenvectors of the monodromy, as {multiplier, vector} (column convention M v = l v).
json::Value eigenvectors(const c::ForcedOrbit& o) {
    const std::size_t n = o.points.front().size();
    const auto e = numerics::eigensystem(o.monodromy, n, true);
    json::Value::Array out;
    for (std::size_t j = 0; j < n; ++j) {
        if (std::abs(e.eigenvalues[j].imag()) > 1e-9 * (1 + std::abs(e.eigenvalues[j].real()))) continue;
        std::vector<double> column(n), row(n);
        for (std::size_t i = 0; i < n; ++i) { column[i] = e.rightEigenvectors[i * n + j].real(); row[i] = e.rightEigenvectors[j * n + i].real(); }
        auto misfit = [&](const std::vector<double>& v) {
            double s = 0, l = 0;
            for (std::size_t i = 0; i < n; ++i) {
                double mv = 0;
                for (std::size_t k = 0; k < n; ++k) mv += o.monodromy[i * n + k] * v[k];
                s += std::pow(mv - e.eigenvalues[j].real() * v[i], 2);
                l += v[i] * v[i];
            }
            return std::sqrt(s / std::max(l, 1e-300));
        };
        auto v = misfit(column) <= misfit(row) ? column : row;
        double l = 0;
        for (const double x : v) l += x * x;
        for (auto& x : v) x /= std::sqrt(l);
        out.push_back(json::Value::Object{{"multiplier", e.eigenvalues[j].real()}, {"vector", numbers(v)}});
    }
    return out;
}

// P(x_i) = x_{i+1} + 2 pi w_i in angle component 0.
std::vector<int> windings(const c::ODESystem& system, const c::SinusoidalDriver& d, const c::StroboscopicSettings& s,
                          const c::ForcedOrbit& o) {
    std::vector<int> w;
    const std::size_t p = o.points.size();
    for (std::size_t i = 0; i < p; ++i) {
        const auto y = c::stroboscopicMap(system, d, s, o.points[i]);
        w.push_back(int(std::lround((y[0] - o.points[(i + 1) % p][0]) / (2 * 3.141592653589793))));
    }
    return w;
}

json::Value certificate(const json::Value& spec, const c::SystemConfiguration& config, const c::SinusoidalDriver& drive,
                        const c::ODESystem& system,
                        const c::StroboscopicSettings& settings, const c::ForcedOrbit& o) {
    if (config.identifier != "nonlinear_pendulum") throw std::invalid_argument("forced_orbit: validated needs nonlinear_pendulum");
    if (o.points.front().size() != 2) throw std::invalid_argument("forced_orbit: validated needs a planar orbit");
    const double L = config.parameters.at("length_m"), m = config.parameters.at("mass_kg"), inertia = m * L * L;
    c::DrivenSineOscillator osc;
    const auto [dampingLo, dampingHi] = parameterRange(spec.at("damping"), config.parameters.at("damping_n_m_s"));
    if (!(dampingLo <= dampingHi) || !(dampingLo >= 0)) throw std::invalid_argument("forced_orbit: validated damping must be [lo, hi], 0 <= lo <= hi");
    // A thin damping keeps the exact quotient; an interval is divided with outward rounding.
    osc.beta = dampingLo == dampingHi ? Interval(dampingLo / inertia)
                                      : Interval(numerics::roundDown(dampingLo / inertia), numerics::roundUp(dampingHi / inertia));
    osc.a = config.parameters.at("gravity_m_s2") / L;
    osc.kappa = 1 / inertia;
    if (const auto b = config.parameters.find("bias_torque_n_m"); b != config.parameters.end()) osc.bias = b->second / inertia;
    osc.omega = spec.at("omega").number(1.0);
    if (std::abs(osc.omega / (2 * 3.141592653589793) - drive.frequencyHz) > 1e-12 * osc.omega)
        throw std::invalid_argument("forced_orbit: validated omega must equal 2 pi times the driver frequency");
    osc.phase = drive.phaseRadians;
    osc.stepsPerPeriod = std::size_t(spec.at("steps_per_period").number(jobDefault("forced-orbit.steps_per_period")));
    osc.order = std::size_t(spec.at("taylor_order").number(jobDefault("forced-orbit.taylor_order")));
    const auto& range = spec.at("amplitude_interval");
    osc.amplitude = std::holds_alternative<json::Value::Array>(range.storage())
                        ? Interval(range.array().at(0).number(), range.array().at(1).number())
                        : Interval(drive.amplitude);
    std::vector<std::array<double, 2>> seed;
    for (const auto& q : o.points) seed.push_back({q[0], q[1]});
    c::SaddleBoxOptions options;
    options.splits = int(spec.at("splits").number(0));
    if (options.splits < 0 || options.splits > 12) throw std::invalid_argument("forced_orbit: validated splits must be 0..12");
    options.sensitivity = spec.at("sensitivity").boolean(true);
    const double segments = spec.at("segments").number(1);
    if (!(segments >= 1 && segments <= 64) || segments != std::floor(segments))
        throw std::invalid_argument("forced_orbit: validated segments must be 1..64");
    options.segments = std::size_t(segments);
    const auto cert = c::certifySaddleOverBox(osc, seed, windings(system, drive, settings, o), options);
    json::Value::Object out{{"amplitude_interval", interval(osc.amplitude)},
                            {"damping_interval", json::Value::Array{dampingLo, dampingHi}},
                            {"beta_interval", interval(osc.beta)},
                            {"orbit_proved", cert.orbitProved},
                            {"saddle_proved", cert.saddleProved},
                            {"box_radius", cert.radius}};
    if (cert.orbitProved) { out["trace"] = interval(cert.trace); out["determinant"] = interval(cert.determinant); }
    if (cert.saddleProved) {
        out["unstable_multiplier"] = interval(cert.unstable);
        out["stable_multiplier"] = interval(cert.stable);
        out["crisis_exponent"] = interval(cert.crisisExponent);
        if (options.sensitivity) out["beta_derivatives"] = sensitivity(cert.sensitivity);
    }
    if (cert.cells.size() > 1) {
        json::Value::Array cells;
        for (const auto& k : cert.cells) {
            json::Value::Object row{{"beta_interval", interval(k.beta)}, {"amplitude_interval", interval(k.amplitude)},
                                    {"orbit_proved", k.orbitProved}, {"saddle_proved", k.saddleProved}, {"box_radius", k.radius}};
            if (k.saddleProved) {
                row["unstable_multiplier"] = interval(k.unstable);
                row["stable_multiplier"] = interval(k.stable);
                row["crisis_exponent"] = interval(k.crisisExponent);
                if (options.sensitivity) row["beta_derivatives"] = sensitivity(k.sensitivity);
            }
            cells.push_back(row);
        }
        out["cells"] = cells;
    }
    return out;
}

}  // namespace

json::Value evaluateForcedOrbitQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    // The query's driver is integrated by the stroboscopic map; the system is built undriven (as in flip_cascade).
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(),
                                    driver.at("phase_radians").number(0)};
    const auto system = c::createSystem(config);
    const std::size_t n = system->descriptor().stateDimension;

    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("forced-orbit.steps_per_period_2")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    const auto period = std::size_t(request.at("period").number(1));
    if (period < 1 || period * n > 4096) throw std::invalid_argument("forced_orbit: period out of range");
    c::OrbitSearchOptions options;
    options.tolerance = request.at("tolerance").number(jobDefault("forced-orbit.tolerance"));
    options.distinctRadius = request.at("distinct_radius").number(jobDefault("forced-orbit.distinct_radius"));

    std::vector<std::vector<double>> seeds;
    for (const auto& x : request.at("seeds").array()) seeds.push_back(vectorOf(x));
    const auto& grid = request.at("seed_grid");
    if (std::holds_alternative<json::Value::Object>(grid.storage())) {
        if (n != 2) throw std::invalid_argument("forced_orbit: seed_grid needs a planar system");
        const auto gx = vectorOf(grid.at("x")), gy = vectorOf(grid.at("y"));
        if (gx.size() != 3 || gy.size() != 3 || gx[2] < 1 || gy[2] < 1 || gx[2] * gy[2] > 10000)
            throw std::invalid_argument("forced_orbit: seed_grid axes are [lo, hi, n] with at most 10000 seeds");
        for (std::size_t j = 0; j < std::size_t(gy[2]); ++j)
            for (std::size_t i = 0; i < std::size_t(gx[2]); ++i)
                seeds.push_back({gx[0] + (gx[2] > 1 ? (gx[1] - gx[0]) * double(i) / (gx[2] - 1) : 0.0),
                                 gy[0] + (gy[2] > 1 ? (gy[1] - gy[0]) * double(j) / (gy[2] - 1) : 0.0)});
    }
    for (const auto& s : seeds) if (s.size() != n) throw std::invalid_argument("forced_orbit: seed dimension");

    const auto& cont = request.at("continuation");
    const bool continuing = std::holds_alternative<json::Value::Object>(cont.storage());
    c::SinusoidalDriver seedDriver = drive;
    if (continuing) seedDriver.amplitude = cont.at("from_amplitude").number();
    auto orbits = c::findForcedOrbits(*system, seedDriver, settings, seeds, period, options);
    const auto& guess = request.at("orbit_guess");
    if (std::holds_alternative<json::Value::Array>(guess.storage()) && !guess.array().empty()) {
        std::vector<std::vector<double>> points;
        for (const auto& q : guess.array()) points.push_back(vectorOf(q));
        orbits.insert(orbits.begin(), c::forcedOrbitShooting(*system, seedDriver, settings, points, period, options.tolerance));
    }

    json::Value::Array rows;
    for (auto& orbit : orbits) {
        json::Value::Object row;
        if (continuing) {
            const auto r = c::continueForcedOrbit(*system, drive, settings, orbit, seedDriver.amplitude, drive.amplitude,
                                                  cont.at("max_step").number(jobDefault("forced-orbit.max_step")), options.tolerance);
            row["continuation"] = json::Value::Object{{"reached", r.reached}, {"steps", double(r.steps)},
                                                      {"complete", r.complete}, {"stop_reason", r.stopReason}};
            orbit = r.orbit;
            if (!r.complete) { row["amplitude"] = r.reached; rows.push_back(row); continue; }
        }
        json::Value::Array points, multipliers;
        for (const auto& q : orbit.points) points.push_back(numbers(q));
        std::complex<double> det = 1;
        for (const auto& m : orbit.multipliers) { multipliers.push_back(json::Value::Array{m.real(), m.imag()}); det *= m; }
        const auto stability = c::orbitStability(orbit);
        row["amplitude"] = drive.amplitude;
        row["period"] = double(orbit.period);
        row["points"] = points;
        row["multipliers"] = multipliers;
        row["determinant"] = det.real();
        row["type"] = stability.type;
        row["unstable_dimension"] = double(stability.unstable);
        if (std::isfinite(stability.crisisExponent)) row["crisis_exponent"] = stability.crisisExponent;
        row["eigenvectors"] = eigenvectors(orbit);
        row["residual"] = orbit.residual;
        const auto& validated = request.at("validated");
        if (std::holds_alternative<json::Value::Object>(validated.storage()))
            row["certificate"] = certificate(validated, config, drive, *system, settings, orbit);
        rows.push_back(row);
    }
    return json::Value::Object{{"schema", "dynsyslab.forced-orbits/v1"},
                               {"system", system->descriptor().identifier},
                               {"amplitude", drive.amplitude},
                               {"period", double(period)},
                               {"seeds", double(seeds.size())},
                               {"orbits", rows},
                               {"note", "multiple shooting; numerical except the certificate"}};
}

json::Value evaluatePeriodicCurvesRange(const json::Value& request, const core::ExecutionContext* execution) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& parameter : spec.at("parameters").object())
        config.parameters[parameter.first] = parameter.second.number();
    const auto& driver = spec.at("driver");
    c::SinusoidalDriver drive{0.0, driver.at("frequency_hz").number(),
        driver.at("phase_radians").number(driver.at("phase_rad").number())};
    const auto system = c::createSystem(config);
    const auto dimension = system->descriptor().stateDimension;
    const auto missing = std::numeric_limits<double>::quiet_NaN();
    const double first = request.at("first").number(missing), last = request.at("last").number(missing);
    const double seedAt = request.at("seed_at").number(first);
    const double scale = request.at("amplitude_scale").number(1), wrap = request.at("wrap_period").number(0);
    const double count = request.at("points").number(jobDefault("forced-orbit.points")), periodValue = request.at("period").number(1);
    const double componentValue = request.at("value_component").number(0);
    const auto& seeds = request.at("seeds").array();
    const auto& angles = request.at("angle_components").array();
    if (!std::isfinite(first * scale) || !std::isfinite(last * scale) || !std::isfinite(last - first)
        || first == last || !(seedAt >= std::min(first,last) && seedAt <= std::max(first,last))
        || !(scale > 0) || !std::isfinite(wrap) || wrap < 0 || !(drive.frequencyHz > 0)
        || !(count >= 2 && count <= 2048) || count != std::floor(count)
        || !(periodValue >= 1 && periodValue <= 32) || periodValue != std::floor(periodValue)
        || !(componentValue >= 0 && componentValue < dimension) || componentValue != std::floor(componentValue)
        || seeds.empty() || seeds.size() > 16 || count * periodValue * seeds.size() > 65536)
        throw std::invalid_argument("periodic_curves needs a finite amplitude interval, component, and bounded seeds and period");
    const auto period = static_cast<std::size_t>(periodValue), component = static_cast<std::size_t>(componentValue);
    const auto k = static_cast<std::size_t>(count);
    c::StroboscopicSettings settings;
    for (const auto& angle : angles) {
        const double axis = angle.number(missing);
        if (!(axis >= 0 && axis < dimension) || axis != std::floor(axis))
            throw std::invalid_argument("periodic_curves angle component is outside the system state");
        settings.angles.push_back(static_cast<std::size_t>(axis));
    }
    std::vector<double> x;
    for (std::size_t i = 0; i < k; ++i)
        x.push_back(i + 1 == k ? last : first + (last - first) * (double(i) / (k - 1)));
    auto seedLocation = std::lower_bound(x.begin(), x.end(), seedAt,
        [&](double a, double b) { return first < last ? a < b : a > b; });
    const auto samePoint = [&](double parameter) {
        const auto magnitude = std::max(std::abs(parameter), std::abs(seedAt));
        return std::abs(parameter - seedAt) <= 2 * std::numeric_limits<double>::epsilon() * magnitude;
    };
    if ((seedLocation == x.end() || !samePoint(*seedLocation)) &&
        seedLocation != x.begin() && samePoint(*(seedLocation - 1))) --seedLocation;
    const auto anchor = std::distance(x.begin(), seedLocation);
    if (seedLocation == x.end() || !samePoint(*seedLocation)) x.insert(seedLocation, seedAt);
    else *seedLocation = seedAt;

    std::vector<std::vector<double>> starts;
    for (const auto& seed : seeds) {
        auto point = vectorOf(seed);
        if (point.size() != dimension || !std::all_of(point.begin(), point.end(), [](double v) { return std::isfinite(v); }))
            throw std::invalid_argument("periodic_curves needs finite seed states matching the system dimension");
        starts.push_back(std::move(point));
    }
    drive.amplitude = seedAt * scale;
    if (execution) execution->report({"periodic", "Solving a period-" + std::to_string(period) + " orbit seed"});
    const auto initial = c::findForcedOrbits(*system, drive, settings, starts, period);
    json::Value::Array curves;
    for (std::size_t seed = 0; seed < initial.size(); ++seed) {
        std::vector<json::Value::Array> values(period), radius(period);
        for (std::size_t phase = 0; phase < period; ++phase) {
            values[phase].resize(x.size());
            radius[phase].resize(x.size());
        }
        const auto store = [&](std::size_t i, const c::ForcedOrbit& orbit) {
            double spectralRadius = 0.0;
            for (const auto multiplier : orbit.multipliers) spectralRadius = std::max(spectralRadius, std::abs(multiplier));
            for (std::size_t phase = 0; phase < period; ++phase) {
                const auto value = orbit.points[phase][component];
                values[phase][i] = wrap > 0.0 ? std::remainder(value, wrap) : value;
                radius[phase][i] = spectralRadius;
            }
        };
        store(static_cast<std::size_t>(anchor), initial[seed]);
        std::size_t traced = 1;
        std::size_t attempted = 0;
        for (const int direction : {-1, 1}) {
            auto orbit = initial[seed];
            auto previous = seedAt * scale;
            for (auto pos = anchor + direction; pos >= 0 && pos < static_cast<std::ptrdiff_t>(x.size()); pos += direction) {
                const auto i = static_cast<std::size_t>(pos);
                const auto target = x[i] * scale;
                const auto step = std::abs(target - previous);
                if (!(step > 0.0)) break;
                if (execution) execution->report({"periodic", "Tracing period-" + std::to_string(period)
                    + " branch · amplitude step " + std::to_string(attempted + 1) + "/" + std::to_string(x.size() - 1),
                    double(attempted) / double(x.size() - 1), attempted, x.size() - 1});
                ++attempted;
                try {
                    auto next = c::continueForcedOrbit(*system, drive, settings, orbit, previous, target, step);
                    if (!next.complete || c::minimalPeriod(next.orbit, settings) != period) break;
                    orbit = std::move(next.orbit);
                    previous = target;
                    store(i, orbit);
                    ++traced;
                } catch (const std::exception&) { break; }
            }
        }
        if (traced < 2) continue;
        for (std::size_t phase = 0; phase < period; ++phase) {
            curves.emplace_back(json::Value::Object{
                {"label", "P" + std::to_string(period) + " branch " + std::to_string(seed + 1)
                    + " phase " + std::to_string(phase + 1)},
                {"period", periodValue},
                {"y", std::move(values[phase])}, {"spectral_radius", std::move(radius[phase])}});
        }
    }
    json::Value::Array axis;
    for (const auto v : x) axis.emplace_back(v);
    return json::Value::Object{{"schema", "dynsyslab.sweep-curves/v1"}, {"settings_key", request.at("settings_key")}, {"kind", "periodic_curves"},
        {"system", spec}, {"value_component", componentValue}, {"wrap_period", wrap}, {"amplitude_scale", scale},
        {"x", std::move(axis)}, {"curves", std::move(curves)}};
}

json::Value evaluatePeriodicCurvesQuery(const json::Value& request) {
    if (request.at("branches").isNull()) return evaluatePeriodicCurvesRange(request);
    const auto& branches = request.at("branches").array();
    if (branches.empty() || branches.size() > 24) throw std::invalid_argument("Specify 1 to 24 periodic branch searches");
    auto shared = request.object();
    shared.erase("branches");
    json::Value result;
    json::Value::Array curves, searches;
    for (const auto& branch : branches) {
        auto input = shared;
        for (const char* field : {"first", "last", "points", "seed_at", "period", "seeds"})
            if (!branch.at(field).isNull()) input[field] = branch.at(field);
        auto fitted = evaluatePeriodicCurvesRange(std::move(input));
        if (result.isNull()) result = fitted;
        const auto name = branch.at("label").string();
        for (auto& curve : fitted.at("curves").array()) {
            curve.at("x") = fitted.at("x");
            if (!name.empty()) curve.at("label") = name + " · " + curve.at("label").string();
            curves.push_back(std::move(curve));
        }
        searches.emplace_back(json::Value::Object{{"label", name}, {"period", branch.at("period")},
            {"series", double(fitted.at("curves").array().size())}});
    }
    result.object().erase("x");
    result.at("curves") = std::move(curves);
    result.at("searches") = std::move(searches);
    return result;
}

}  // namespace dynsyslab::workflow
