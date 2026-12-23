// Analytic query operation "flip_cascade": the period-doubling cascade of a periodically driven system, located by Newton's
// method on the stroboscopic map with its monodromy (core/ForcedPeriodicOrbits.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A0, "frequency_hz":f, "phase_radians":phi}},
//  "initial_state":[...], "angle_components":[0], "steps_per_period":256,
//  "amplitude_range":[A0, A1], "initial_step":dA, "levels":10, "settle_periods":2000, "parameter_tolerance":1e-13,
//  "orbit_tolerance":1e-11, "start_period":1, "shooting":"single", "max_newton_iterations":40, "integrator":"dop853"|"taylor",
//  "taylor_order":16}
// The driver amplitude is the bifurcation parameter, followed from amplitude_range[0] toward amplitude_range[1] (downward
// when the second is smaller). "parameter":"<name>" makes a system parameter the bifurcation parameter instead (the system is
// rebuilt at each value; e.g. the pendulum's bias_torque_n_m, a Josephson junction's bias current), its interval given as
// "parameter_range" (or amplitude_range) and the driver amplitude held fixed; each flip then reports "parameter_value" and
// no "amplitude". start_period > 1 follows a window's attracting orbit and its cascade; "shooting":"multiple"
// solves orbits by multiple shooting (ForcedOrbitShooting.hpp), which keeps deep levels accurate. Levels found are kept when
// a deeper one fails; "stop" gives the reason, amplitude and period where the search ended. Returns dynsyslab.flip-cascade/v1: per flip the period that loses
// stability, the amplitude A_k, the multipliers and the determinant of D P^p (check: e^{p T tr} for constant divergence),
// the Newton residual and the orbit's splittings, the smallest and largest |x_i - x_{i+p/2}| (p >= 2); then the ratios
// delta_k = (A_k - A_{k-1}) / (A_{k+1} - A_k) and of successive splittings. In a cascade of the unimodal class delta_k ->
// 4.6692; the largest splitting (beside the fold) scales by |alpha| = 2.5029 and the smallest (beside its image) by alpha^2
// (Feigenbaum 1978, J. Stat. Phys. 19:25; Collet, Eckmann & Koch
// 1981, J. Stat. Phys. 25:1). Numerical evidence, not a certificate.
//
// "multiplier_slope":true adds to every flip d m / d mu of the multiplier through -1 (the transversality of the crossing; the
// eigenvalue of the linearized Koopman operator of the cycle) as "multiplier_slope" with "multiplier_slope_tolerance" (Richardson
// over the steps h and h/2, h = "slope_step_fraction" (0.01) of the gap to the previous flip), each cycle re-solved by multiple
// shooting (core/FlipSlopes.hpp; docs/architecture/SPECTRAL_ENTRY.md).
//
// Flips are bracketed on the sign of chi = det(DP^p + I) ("bracket":"determinant", the default; "multiplier" is the earlier
// rule on the real multiplier nearest -1), and single-shooting Newton steps are capped at "newton_step_cap" (default 0.02;
// 0 = undamped). Each flip reports "log_det" = ln |det DP^p| summed along its orbit and "shrink_s" = -log_det, the area shrink
// per orbit period; "crossover" lists per ratio delta_m (m = log2 of the middle flip's period over start_period) its s_m, the
// input of the crossover_curve and cascade_corrections operations (CascadeAnalysisQuery.cpp; Zisook 1981, Phys. Rev. A
// 24:1640; van der Weele et al. 1986, Physica A 135).
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/FlipSlopes.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {

json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}

// The orbit's points in time order (the input of a bifurcation prediction, core/BifurcationPrediction.hpp).
json::Value cycle(const c::ForcedOrbit& o) {
    json::Value::Array a;
    for (const auto& point : o.points) a.push_back(numbers(point));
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
    const std::shared_ptr<const c::ODESystem> system = c::createSystem(config);

    c::StroboscopicSettings settings;
    // "integrator":"taylor" uses the Taylor-series period map (TaylorPeriodMap.hpp; Moore 1966; Jorba & Zou 2005), order
    // "taylor_order" (16) with 40 steps per period by default; "dop853" (the default) keeps 256.
    settings.integrator = request.at("integrator").string("dop853");
    settings.taylorOrder = std::size_t(request.at("taylor_order").number(jobDefault("flip-cascade.taylor_order")));
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(settings.integrator == "taylor" ? 40 : 256));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    std::vector<double> start;
    for (const auto& x : request.at("initial_state").array()) start.push_back(x.number());
    if (start.size() != system->descriptor().stateDimension) throw std::invalid_argument("flip_cascade: initial_state dimension");

    // The bifurcation parameter: the driver amplitude (default) or a named system parameter.
    const std::string parameter = request.at("parameter").string("driver_amplitude");
    const bool amplitude = parameter == "driver_amplitude";
    const auto& range = (request.at("parameter_range").isNull() ? request.at("amplitude_range") : request.at("parameter_range")).array();
    if (range.size() != 2) throw std::invalid_argument("flip_cascade: parameter_range (amplitude_range) must be [start, end]");
    c::DrivenFamily family;
    if (amplitude) {
        family = [system, drive](double a) { auto d = drive; d.amplitude = a; return std::make_pair(system, d); };
    } else {
        // One system per parameter value; the last is kept, since the search asks for the same value many times running.
        auto last = std::make_shared<std::pair<double, std::shared_ptr<const c::ODESystem>>>(std::numeric_limits<double>::quiet_NaN(), nullptr);
        family = [config, parameter, drive, last](double mu) {
            if (!(last->first == mu)) {
                auto at = config;
                at.parameters[parameter] = mu;
                *last = {mu, std::shared_ptr<const c::ODESystem>(c::createSystem(at))};
            }
            return std::make_pair(last->second, drive);
        };
        // A name the system does not use would leave the field unchanged: refuse it rather than report no flips.
        std::vector<double> f0(start.size()), f1(start.size());
        family(range[0].number()).first->rhs(0.0, start.data(), f0.data());
        family(range[1].number()).first->rhs(0.0, start.data(), f1.data());
        if (f0 == f1) throw std::invalid_argument("flip_cascade: the field does not depend on parameter " + parameter);
    }
    c::FlipCascadeOptions options;
    options.amplitudeStart = range[0].number();
    options.amplitudeEnd = range[1].number();
    options.initialStep = request.at("initial_step").number(0);
    options.levels = std::size_t(request.at("levels").number(jobDefault("flip-cascade.levels")));
    options.settlePeriods = std::size_t(request.at("settle_periods").number(jobDefault("flip-cascade.settle_periods")));
    options.parameterTolerance = request.at("parameter_tolerance").number(jobDefault("flip-cascade.parameter_tolerance"));
    options.orbitTolerance = request.at("orbit_tolerance").number(jobDefault("flip-cascade.orbit_tolerance"));
    options.startPeriod = std::size_t(request.at("start_period").number(1));
    options.maxNewtonIterations = std::size_t(request.at("max_newton_iterations").number(jobDefault("flip-cascade.max_newton_iterations")));
    const auto shooting = request.at("shooting").string("single");
    if (shooting != "single" && shooting != "multiple") throw std::invalid_argument("flip_cascade: shooting is single or multiple");
    options.multipleShooting = shooting == "multiple";
    const auto bracket = request.at("bracket").string("determinant");
    if (bracket != "determinant" && bracket != "multiplier") throw std::invalid_argument("flip_cascade: bracket is determinant or multiplier");
    options.determinantBracket = bracket == "determinant";
    options.newtonStepCap = request.at("newton_step_cap").number(jobDefault("flip-cascade.newton_step_cap"));
    if (!(options.newtonStepCap >= 0)) throw std::invalid_argument("flip_cascade: newton_step_cap must be >= 0");
    if (options.startPeriod < 1 || options.startPeriod > 4096) throw std::invalid_argument("flip_cascade: start_period out of range");
    if (options.levels < 1 || options.levels > 16) throw std::invalid_argument("flip_cascade: levels must lie in 1..16");

    const auto report = c::flipCascadeReport(family, settings, start, options);
    const auto& flips = report.flips;
    json::Value::Array out, deltas, alphas, alphasMax;
    std::vector<double> split, splitMax;
    const bool wantSlope = request.at("multiplier_slope").boolean(false);
    const double slopeFraction = request.at("slope_step_fraction").number(jobDefault("flip-cascade.slope_step_fraction"));
    for (std::size_t index = 0; index < flips.size(); ++index) {
        const auto& f = flips[index];
        json::Value::Array multipliers;
        std::complex<double> det = 1;
        for (const auto& m : f.orbit.multipliers) { multipliers.push_back(json::Value::Array{m.real(), m.imag()}); det *= m; }
        split.push_back(splitting(f.orbit, settings, false));
        splitMax.push_back(splitting(f.orbit, settings, true));
        json::Value::Object row{{"period", double(f.period)},
                                {"parameter_value", f.amplitude},
                                {"multipliers", multipliers},
                                {"determinant", det.real()},
                                {"residual", f.orbit.residual},
                                {"newton_iterations", double(f.orbit.iterations)},
                                {"state", numbers(f.orbit.points.front())},
                                {"cycle", cycle(f.orbit)},
                                {"flip_vector", numbers(f.flipVector)},
                                {"log_det", f.logDet},
                                {"shrink_s", -f.logDet}};
        if (amplitude) row["amplitude"] = f.amplitude;
        if (wantSlope) {
            // d m / d mu of the multiplier through -1 (core/FlipSlopes.hpp), the step a fraction of the gap to a neighbour flip.
            const double gap = index > 0 ? std::abs(f.amplitude - flips[index - 1].amplitude)
                                         : (flips.size() > 1 ? std::abs(flips[1].amplitude - f.amplitude) : 1e-3 * std::abs(f.amplitude));
            const auto slope = c::flipMultiplierSlope(family, settings, f, slopeFraction * gap, options.orbitTolerance);
            if (slope.ok) { row["multiplier_slope"] = slope.slope; row["multiplier_slope_tolerance"] = slope.tolerance; }
            else row["multiplier_slope_error"] = slope.note;
        }
        if (std::isfinite(split.back())) { row["splitting_min"] = split.back(); row["splitting_max"] = splitMax.back(); }
        out.push_back(row);
    }
    json::Value::Array crossover;
    for (std::size_t k = 1; k + 1 < flips.size(); ++k) {
        const double d = (flips[k].amplitude - flips[k - 1].amplitude) / (flips[k + 1].amplitude - flips[k].amplitude);
        deltas.emplace_back(d);
        crossover.push_back(json::Value::Object{{"m", std::log2(double(flips[k].period) / double(options.startPeriod))},
                                                {"period", double(flips[k].period)}, {"delta", d}, {"s", -flips[k].logDet}});
    }
    for (std::size_t k = 0; k + 1 < split.size(); ++k)
        if (std::isfinite(split[k]) && std::isfinite(split[k + 1])) {
            alphas.emplace_back(split[k] / split[k + 1]);
            alphasMax.emplace_back(splitMax[k] / splitMax[k + 1]);
        }
    json::Value::Object stop;
    stop["reason"] = report.stopReason;
    stop[amplitude ? "amplitude" : "parameter_value"] = report.stoppedAt;
    stop["period"] = double(report.stoppedPeriod);
    return json::Value::Object{{"schema", "dynsyslab.flip-cascade/v1"},
                               {"system", system->descriptor().identifier},
                               {"parameter", parameter},
                               {"steps_per_period", double(settings.stepsPerPeriod)}, {"integrator", settings.integrator},
                               {"flips", out},
                               {"delta_ratios", deltas},
                               {"crossover", crossover},
                               {"bracket", bracket},
                               {"splitting_min_ratios", alphas},
                               {"splitting_max_ratios", alphasMax},
                               {"start_period", double(options.startPeriod)},
                               {"stop", stop},
                               {"note", "numerical continuation, not a certificate"}};
}

}  // namespace dynsyslab::workflow
