// Analytic query operation "poincare_cascade": period-doubling cascades of an autonomous flow on a Poincare section, with
// the return-time drift past a flip and band merges located as homoclinic tangencies of the return map (to O(b_k))
// (core/PoincareCascade.hpp; docs/architecture/POINCARE_CASCADES.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"poincare_cascade",
//  "system":{"name":"rossler","parameters":{"a":0.2,"b":0.2,"c":2.5}}, "parameter":"c", "parameter_range":[2.5,4.3],
//  "section":{"component":1,"value":0,"direction":-1} | {"normal":[...],"offset":c,"direction":d},
//  "initial_state":[1,1,0], "step":0.02, "levels":5, "initial_step":0.02,
//  "switching_planes":[{"component":0,"value":1},{"component":0,"value":-1}],     // optional: kinks of a piecewise field
//  "return_time_drift":{"level":1,"offsets":[0.02,0.01,0.005]},                  // optional
//  "merges":{"levels":2,"starts":[...],"segment":s0,"samples":400,"max_images":24}} // optional; three-dimensional flows
// Returns dynsyslab.poincare-cascade/v1: per flip the period in returns, the parameter, the multipliers, log_det (the sum
// of ln |det DP| over the cycle), log_det_flow (the divergence integral over the flow period; the two agree up to the
// integration error), shrink_s = -log_det, the flow period and the cycle; delta_ratios and the crossover table
// (m, period, delta, s) that crossover_curve and cascade_corrections read (CascadeAnalysisQuery.cpp).
// Merges: the merge of 2^k bands into 2^(k-1) is located as a homoclinic tangency of the cycle Q left behind by flip k
// (Grebogi, Ott & Yorke 1983): the merge to O(b_k), b_k the Jacobian of the level map; exactly, it is the heteroclinic
// tangency of W^u(P_k) with W^s(Q) (heteroclinicTangency, core/HomoclinicTangency.hpp). Searched from the
// merge predicted by the flips (predictMerges, which needs four flips) or from "starts".
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/PoincareCascade.hpp>

#include <cmath>
#include <complex>
#include <limits>
#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
namespace {

std::vector<double> numbers(const json::Value& v) {
    std::vector<double> out;
    if (!v.isNull()) for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}
json::Value array(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}

c::PoincareSection sectionOf(const json::Value& s, std::size_t n) {
    c::PoincareSection out;
    if (s.isNull()) throw std::invalid_argument("poincare_cascade: give a section");
    out.direction = int(s.at("direction").number(-1));
    if (out.direction < -1 || out.direction > 1) throw std::invalid_argument("poincare_cascade: section direction is -1, 0 or 1");
    if (!s.at("normal").isNull()) {
        out.normal = numbers(s.at("normal"));
        out.offset = s.at("offset").number(0);
    } else {
        const auto k = std::size_t(s.at("component").number(-1));
        if (k >= n) throw std::invalid_argument("poincare_cascade: section component out of range");
        out.normal.assign(n, 0.0);
        out.normal[k] = 1;
        out.offset = s.at("value").number(0);
    }
    return out;
}

json::Value orbitRow(const c::PoincareFlip& f, std::size_t level) {
    json::Value::Array multipliers, cycle;
    std::complex<double> det = 1;
    for (const auto& m : f.orbit.multipliers) { multipliers.push_back(json::Value::Array{m.real(), m.imag()}); det *= m; }
    for (const auto& y : f.orbit.points) cycle.push_back(array(y));
    json::Value::Object row{{"level", double(level)}, {"period", double(f.period)}, {"parameter_value", f.parameter},
        {"multipliers", multipliers}, {"determinant", det.real()}, {"log_det", f.orbit.logDet},
        {"log_det_flow", f.orbit.divergence}, {"shrink_s", -f.orbit.logDet}, {"flow_period", f.orbit.flowPeriod},
        {"return_times", array(f.orbit.returnTimes)}, {"residual", f.orbit.residual},
        {"newton_iterations", double(f.orbit.iterations)}, {"state", array(f.state)}, {"section_point", array(f.orbit.points.front())},
        {"cycle", cycle}, {"flip_vector", array(f.flipVector)}};
    if (std::isfinite(f.splittingMin)) { row["splitting_min"] = f.splittingMin; row["splitting_max"] = f.splittingMax; }
    return row;
}

json::Value merges(const json::Value& spec, const c::AutonomousFamily& family, const c::PoincareSection& section,
                   const c::PoincareSettings& settings, const c::PoincareCascadeReport& report, std::size_t n) {
    json::Value::Object out;
    std::vector<double> flips;
    for (const auto& f : report.flips) flips.push_back(f.parameter);
    auto starts = numbers(spec.at("starts"));
    const auto levels = std::size_t(spec.at("levels").number(double(starts.size() ? starts.size() : 1)));
    if (levels > report.flips.size()) throw std::invalid_argument("poincare_cascade: merges.levels exceeds the flips found");
    double accumulation = std::numeric_limits<double>::quiet_NaN();
    if (flips.size() >= 4) {
        const auto prediction = c::predictMerges(flips, std::max<std::size_t>(levels, 1));
        accumulation = prediction.accumulation;
        out["prediction"] = json::Value::Object{{"accumulation", prediction.accumulation}, {"scale", prediction.scale},
            {"curvature", prediction.curvature}, {"irrelevant", prediction.irrelevant}, {"merges", array(prediction.merges)}};
        if (starts.empty()) starts = prediction.merges;
    }
    if (starts.size() < levels) throw std::invalid_argument("poincare_cascade: merges need four flips for the prediction, or \"starts\"");
    if (n != 3) throw std::invalid_argument("poincare_cascade: merges need a three-dimensional flow (a planar return map)");
    const auto map = c::poincarePlanarFamily(family, section, settings);
    json::Value::Array rows;
    for (std::size_t k = 0; k < levels; ++k) {
        const auto& f = report.flips[k];
        c::HomoclinicTangencyOptions o;
        o.period = f.period;
        o.saddleParameter = f.parameter;
        o.saddleGuess = f.orbit.points.front();
        o.start = starts[k];
        const double toward = std::isfinite(accumulation) ? starts[k] - accumulation : starts[k] - f.parameter;
        o.second = starts[k] + 1e-3 * toward;
        o.segment = spec.at("segment").number(0.005 * std::pow(2.5029, -double(k)));
        o.samples = std::size_t(spec.at("samples").number(double(o.samples)));
        o.maxImages = std::size_t(spec.at("max_images").number(double(o.maxImages)));
        json::Value::Object row{{"level", double(k + 1)}, {"period", double(f.period)}, {"start", starts[k]}};
        try {
            const auto t = c::homoclinicTangency(map, o);
            row["parameter"] = t.parameter;
            row["refinement"] = t.refinement;
            row["saddle"] = array(t.saddle);
            row["unstable_multiplier"] = t.unstable;
            row["stable_multiplier"] = t.stable;
            row["images"] = double(t.images);
            row["residual"] = t.residual;
            row["homoclinic_exponent"] = t.homoclinicExponent;
            if (std::isfinite(accumulation) && k + 1 < flips.size())
                row["rho"] = std::abs(t.parameter - accumulation) / std::abs(accumulation - flips[k + 1]);
        } catch (const std::runtime_error& e) {
            row["error"] = std::string(e.what());
        }
        rows.push_back(row);
    }
    out["merges"] = rows;
    return out;
}

}  // namespace

json::Value evaluatePoincareCascadeQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const std::string parameter = request.at("parameter").string();
    if (parameter.empty()) throw std::invalid_argument("poincare_cascade: name the bifurcation parameter");
    const auto range = numbers(request.at("parameter_range"));
    if (range.size() != 2) throw std::invalid_argument("poincare_cascade: parameter_range must be [start, end]");
    const c::AutonomousFamily family = [config, parameter](double mu) {
        auto at = config;
        at.parameters[parameter] = mu;
        return std::shared_ptr<const c::ODESystem>(c::createSystem(at));
    };
    const auto start = numbers(request.at("initial_state"));
    const auto probe = family(range[0]);
    const std::size_t n = probe->descriptor().stateDimension;
    if (start.size() != n) throw std::invalid_argument("poincare_cascade: initial_state dimension");
    {   // A name the field does not use would leave it unchanged: refuse it rather than report no flips.
        const auto other = family(range[1]);
        std::vector<double> f0(n), f1(n);
        probe->rhs(0.0, start.data(), f0.data());
        other->rhs(0.0, start.data(), f1.data());
        if (f0 == f1 && probe->jacobian(0.0, start.data()) == other->jacobian(0.0, start.data())) throw std::invalid_argument("poincare_cascade: the field does not depend on parameter " + parameter);
    }
    const auto section = sectionOf(request.at("section"), n);
    c::PoincareSettings settings;
    settings.step = request.at("step").number(jobDefault("poincare-cascade.step"));
    settings.maxReturnTime = request.at("max_return_time").number(jobDefault("poincare-cascade.max_return_time"));
    settings.henonSubsteps = std::size_t(request.at("henon_substeps").number(1));
    if (const auto& planes = request.at("switching_planes"); !planes.isNull())
        for (const auto& p : planes.array()) settings.switchingPlanes.push_back(sectionOf(p, n));
    c::PoincareCascadeOptions o;
    o.parameterStart = range[0];
    o.parameterEnd = range[1];
    o.initialStep = request.at("initial_step").number(0);
    o.levels = std::size_t(request.at("levels").number(jobDefault("poincare-cascade.levels")));
    o.settleReturns = std::size_t(request.at("settle_returns").number(jobDefault("poincare-cascade.settle_returns")));
    o.maxBasePeriod = std::size_t(request.at("max_base_period").number(jobDefault("poincare-cascade.max_base_period")));
    o.periodTolerance = request.at("period_tolerance").number(o.periodTolerance);
    o.parameterTolerance = request.at("parameter_tolerance").number(o.parameterTolerance);
    o.orbitTolerance = request.at("orbit_tolerance").number(o.orbitTolerance);
    o.maxNewtonIterations = std::size_t(request.at("max_newton_iterations").number(jobDefault("poincare-cascade.max_newton_iterations")));
    o.newtonCap = request.at("newton_cap").number(o.newtonCap);
    o.stepsPerLevel = std::size_t(request.at("steps_per_level").number(jobDefault("poincare-cascade.steps_per_level")));

    const auto report = c::poincareCascade(family, section, settings, start, o);
    const auto& flips = report.flips;
    json::Value::Array rows, deltas, crossover, alphas;
    for (std::size_t k = 0; k < flips.size(); ++k) rows.push_back(orbitRow(flips[k], k + 1));
    for (std::size_t k = 1; k + 1 < flips.size(); ++k) {
        const double d = (flips[k].parameter - flips[k - 1].parameter) / (flips[k + 1].parameter - flips[k].parameter);
        deltas.emplace_back(d);
        crossover.push_back(json::Value::Object{{"m", std::log2(double(flips[k].period) / double(report.basePeriod))},
                                                {"period", double(flips[k].period)}, {"delta", d}, {"s", -flips[k].orbit.logDet}});
    }
    for (std::size_t k = 0; k + 1 < flips.size(); ++k)
        if (std::isfinite(flips[k].splittingMax) && std::isfinite(flips[k + 1].splittingMax))
            alphas.emplace_back(flips[k].splittingMax / flips[k + 1].splittingMax);
    json::Value::Object out{{"schema", "dynsyslab.poincare-cascade/v1"}, {"system", probe->descriptor().identifier},
        {"parameter", parameter}, {"section", json::Value::Object{{"normal", array(section.normal)}, {"offset", section.offset},
                                                                 {"direction", double(section.direction)}}},
        {"step", settings.step}, {"base_period", double(report.basePeriod)}, {"flips", rows}, {"delta_ratios", deltas},
        {"crossover", crossover}, {"splitting_max_ratios", alphas},
        {"stop", json::Value::Object{{"reason", report.stopReason}, {"parameter_value", report.stoppedAt},
                                      {"period", double(report.stoppedPeriod)}}},
        {"note", "numerical continuation, not a certificate"}};
    if (flips.size() >= 3) {
        const double a = flips[flips.size() - 3].parameter, b = flips[flips.size() - 2].parameter, z = flips.back().parameter;
        out["accumulation_aitken"] = z - (z - b) * (z - b) / ((z - b) - (b - a));
    }
    if (const auto& drift = request.at("return_time_drift"); !drift.isNull()) {
        const auto level = std::size_t(drift.at("level").number(1));
        if (level < 1 || level > flips.size()) throw std::invalid_argument("poincare_cascade: return_time_drift.level out of range");
        const int direction = range[1] > range[0] ? 1 : -1;
        const auto d = c::returnTimeDrift(family, section, settings, flips[level - 1], direction, numbers(drift.at("offsets")), o);
        json::Value::Array dr;
        for (const auto& r : d.rows)
            dr.push_back(json::Value::Object{{"offset", r.offset}, {"parameter_value", r.parameter}, {"parent_period", r.parentPeriod},
                {"multiplier", r.multiplier}, {"sigma", r.sigma}, {"doubled_period", r.doubledPeriod}, {"drift", r.drift},
                {"ratio", r.ratio}, {"splitting", r.splitting}});
        out["return_time_drift"] = json::Value::Object{{"level", double(level)}, {"rows", dr}, {"ratio_limit", d.limit}};
    }
    if (const auto& m = request.at("merges"); !m.isNull()) out["band_merges"] = merges(m, family, section, settings, report, n);
    return out;
}

}  // namespace dynsyslab::workflow
