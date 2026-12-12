// Analytic query operation "flip_cascade": the period-doubling cascade of a periodically driven system, located by Newton's
// method on the stroboscopic map with its monodromy (core/ForcedPeriodicOrbits.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A0, "frequency_hz":f, "phase_radians":phi}},
//  "initial_state":[...], "angle_components":[0], "steps_per_period":256,
//  "amplitude_range":[A0, A1], "initial_step":dA, "levels":10, "settle_periods":2000, "parameter_tolerance":1e-13,
//  "orbit_tolerance":1e-11, "start_period":1, "shooting":"single", "max_newton_iterations":40}
// The driver amplitude is the bifurcation parameter, followed from amplitude_range[0] toward amplitude_range[1] (downward
// when the second is smaller). start_period > 1 follows a window's attracting orbit and its cascade; "shooting":"multiple"
// solves orbits by multiple shooting (ForcedOrbitShooting.hpp), which keeps deep levels accurate. Levels found are kept when
// a deeper one fails; "stop" gives the reason, amplitude and period where the search ended. Returns dynsyslab.flip-cascade/v1: per flip the period that loses
// stability, the amplitude A_k, the multipliers and the determinant of D P^p (check: e^{p T tr} for constant divergence),
// the Newton residual and the orbit's splittings, the smallest and largest |x_i - x_{i+p/2}| (p >= 2); then the ratios
// delta_k = (A_k - A_{k-1}) / (A_{k+1} - A_k) and of successive splittings. In a cascade of the unimodal class delta_k ->
// 4.6692; the largest splitting (beside the fold) scales by |alpha| = 2.5029 and the smallest (beside its image) by alpha^2
// (Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch
// 1981, J. Stat. Phys. 25:1). Numerical evidence, not a certificate.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {

json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}

// The smallest (largest) distance between a cycle point and its half-period partner.
double splitting(const c::ForcedOrbit& o, const c::StroboscopicSettings& s, bool largest) {
    if (o.period < 2 || o.period % 2) return std::numeric_limits<double>::quiet_NaN();
    double best = largest ? 0.0 : std::numeric_limits<double>::infinity();
    const std::size_t half = o.period / 2;
    for (std::size_t i = 0; i < half; ++i) {
        double sum = 0;
        for (std::size_t j = 0; j < o.points[i].size(); ++j) {
            double d = o.points[i + half][j] - o.points[i][j];
            for (const auto a : s.angles) if (a == j) d -= 2 * 3.141592653589793 * std::round(d / (2 * 3.141592653589793));
            sum += d * d;
        }
        best = largest ? std::max(best, std::sqrt(sum)) : std::min(best, std::sqrt(sum));
    }
    return best;
}

}  // namespace

json::Value evaluateFlipCascadeQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    // The query's driver is integrated in model time and model input (ForcedPeriodicOrbits.hpp). The system is built
    // undriven, so its rhs() and jacobian() are the autonomous field and no configured physical driver leaks in.
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(),
                                    driver.at("phase_radians").number(0)};
    const auto system = c::createSystem(config);

    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(256));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    std::vector<double> start;
    for (const auto& x : request.at("initial_state").array()) start.push_back(x.number());
    if (start.size() != system->descriptor().stateDimension) throw std::invalid_argument("flip_cascade: initial_state dimension");

    const auto& range = request.at("amplitude_range").array();
    if (range.size() != 2) throw std::invalid_argument("flip_cascade: amplitude_range must be [start, end]");
    c::FlipCascadeOptions options;
    options.amplitudeStart = range[0].number();
    options.amplitudeEnd = range[1].number();
    options.initialStep = request.at("initial_step").number(0);
    options.levels = std::size_t(request.at("levels").number(8));
    options.settlePeriods = std::size_t(request.at("settle_periods").number(2000));
    options.parameterTolerance = request.at("parameter_tolerance").number(1e-13);
    options.orbitTolerance = request.at("orbit_tolerance").number(1e-11);
    options.startPeriod = std::size_t(request.at("start_period").number(1));
    options.maxNewtonIterations = std::size_t(request.at("max_newton_iterations").number(40));
    const auto shooting = request.at("shooting").string("single");
    if (shooting != "single" && shooting != "multiple") throw std::invalid_argument("flip_cascade: shooting is single or multiple");
    options.multipleShooting = shooting == "multiple";
    if (options.startPeriod < 1 || options.startPeriod > 4096) throw std::invalid_argument("flip_cascade: start_period out of range");
    if (options.levels < 1 || options.levels > 16) throw std::invalid_argument("flip_cascade: levels must lie in 1..16");

    const auto report = c::flipCascadeReport(*system, drive, settings, start, options);
    const auto& flips = report.flips;
    json::Value::Array out, deltas, alphas, alphasMax;
    std::vector<double> split, splitMax;
    for (const auto& f : flips) {
        json::Value::Array multipliers;
        std::complex<double> det = 1;
        for (const auto& m : f.orbit.multipliers) { multipliers.push_back(json::Value::Array{m.real(), m.imag()}); det *= m; }
        split.push_back(splitting(f.orbit, settings, false));
        splitMax.push_back(splitting(f.orbit, settings, true));
        json::Value::Object row{{"period", double(f.period)},
                                {"amplitude", f.amplitude},
                                {"multipliers", multipliers},
                                {"determinant", det.real()},
                                {"residual", f.orbit.residual},
                                {"newton_iterations", double(f.orbit.iterations)},
                                {"state", numbers(f.orbit.points.front())},
                                {"flip_vector", numbers(f.flipVector)}};
        if (std::isfinite(split.back())) { row["splitting_min"] = split.back(); row["splitting_max"] = splitMax.back(); }
        out.push_back(row);
    }
    for (std::size_t k = 1; k + 1 < flips.size(); ++k)
        deltas.emplace_back((flips[k].amplitude - flips[k - 1].amplitude) / (flips[k + 1].amplitude - flips[k].amplitude));
    for (std::size_t k = 0; k + 1 < split.size(); ++k)
        if (std::isfinite(split[k]) && std::isfinite(split[k + 1])) {
            alphas.emplace_back(split[k] / split[k + 1]);
            alphasMax.emplace_back(splitMax[k] / splitMax[k + 1]);
        }
    json::Value::Object stop;
    stop["reason"] = report.stopReason;
    stop["amplitude"] = report.stoppedAt;
    stop["period"] = double(report.stoppedPeriod);
    return json::Value::Object{{"schema", "dynsyslab.flip-cascade/v1"},
                               {"system", system->descriptor().identifier},
                               {"steps_per_period", double(settings.stepsPerPeriod)},
                               {"flips", out},
                               {"delta_ratios", deltas},
                               {"splitting_min_ratios", alphas},
                               {"splitting_max_ratios", alphasMax},
                               {"start_period", double(options.startPeriod)},
                               {"stop", stop},
                               {"note", "numerical continuation, not a certificate"}};
}

}  // namespace dynsyslab::workflow
