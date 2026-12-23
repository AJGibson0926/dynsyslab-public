// Analytic query operation "spectral_entry": the entry of a period-doubling family into the renormalization box read from its
// flip lattice (core/FlipLattice.hpp, core/FlipSlopes.hpp; docs/architecture/SPECTRAL_ENTRY.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"spectral_entry",
//  "cascade":<a flip_cascade result, with "multiplier_slope":true for the slopes>,
//  "window":{"first":2,"last":9},                     levels used for the limits (default: all)
//  "reference":{"label":..., "slope":L_ref, "mu":mu_ref | "cascade":<flip_cascade result>,"level":k, "mu_inf":mu_inf_ref},
//        chart calibration of u_E = L_ref |mu_ref - mu_inf_ref| at a certified level (mu_ref the flip of index k of the cascade)
//  "box_radius":3.8e-3, "thin_bound":5.44e-12, "delta":4.6692016091,
//  "regularity":{"system":{...as flip_cascade...}, "integrator":"taylor", "steps_per_period":40, "angle_components":[],
//                "epsilon":0.1, "max_L":10, "lambda":0, "first_level":1, "last_level":6}}
//   -> dynsyslab.spectral-entry/v1: the flip lattice (ratios, mu_inf, a_flip = delta^k |mu_k - mu_inf|, multiplier slopes and
//      Theta_k = |m'_k| |mu_inf - mu_k|, the Jacobian determinant of each cycle against b^(2^k)), the predicted Part A
//      numbers of the Huberman-Rudnick upper bound (research/theory-compendium/HR-UPPER-BOUND-STATEMENT-2026-12-21.md) each with
//      its status ("spectral (first-order)", "needs remainder bound", "needs chart certificate"), and, with "regularity", the
//      finite-time regularity of the returns of the cycles (Yang, arXiv 2411.08317, section 2.5) at the thresholds given.
// Numerical evidence, not a certificate.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/FlipLattice.hpp>
#include <dynsyslab/core/FlipSlopes.hpp>

#include <cmath>
#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {

json::Value number(double v) { return std::isfinite(v) ? json::Value(v) : json::Value(); }

json::Value statusRow(const std::string& item, const std::string& what, double value, const std::string& status, const std::string& note) {
    return json::Value::Object{{"item", item}, {"quantity", what}, {"value", number(value)}, {"status", status}, {"note", note}};
}

json::Value regularity(const json::Value& spec, const json::Value& flips, const std::string& parameter, double startPeriod) {
    const auto& sys = spec.at("system");
    c::SystemConfiguration config;
    config.identifier = sys.at("name").string(sys.at("identifier").string());
    config.preset = sys.at("preset").string();
    for (const auto& p : sys.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = sys.at("driver");
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number(0)};
    c::StroboscopicSettings settings;
    settings.integrator = spec.at("integrator").string("dop853");
    settings.taylorOrder = std::size_t(spec.at("taylor_order").number(jobDefault("spectral-entry.taylor_order")));
    settings.stepsPerPeriod = std::size_t(spec.at("steps_per_period").number(settings.integrator == "taylor" ? 40 : 256));
    for (const auto& a : spec.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    c::RegularityOptions options;
    options.lambda = spec.at("lambda").number(0);
    options.epsilon = spec.at("epsilon").number(jobDefault("spectral-entry.epsilon"));
    options.maxL = spec.at("max_L").number(jobDefault("spectral-entry.max_L"));
    const std::size_t first = std::size_t(spec.at("first_level").number(1)), last = std::size_t(spec.at("last_level").number(jobDefault("spectral-entry.last_level")));
    json::Value::Array rows;
    const bool byAmplitude = parameter == "driver_amplitude";
    for (std::size_t k = 0; k < flips.array().size(); ++k) {
        if (k < first || k > last) continue;
        const auto& f = flips.array()[k];
        c::FlipBifurcation flip;
        flip.period = std::size_t(f.at("period").number());
        flip.amplitude = f.at("parameter_value").number();
        for (const auto& pt : f.at("cycle").array()) {
            std::vector<double> x;
            for (const auto& v : pt.array()) x.push_back(v.number());
            flip.orbit.points.push_back(x);
        }
        for (const auto& v : f.at("flip_vector").array()) flip.flipVector.push_back(v.number());
        auto at = config;
        auto d = drive;
        if (byAmplitude) d.amplitude = flip.amplitude; else at.parameters[parameter] = flip.amplitude;
        const std::shared_ptr<const c::ODESystem> system = c::createSystem(at);
        const auto rep = c::regularityOfReturns(*system, d, settings, flip, options);
        rows.push_back(json::Value::Object{{"level", double(k)}, {"period", double(rep.period)}, {"lambda", rep.lambda},
            {"min_L_contraction", rep.minL0}, {"min_L_domination", rep.minL1}, {"contraction_rate", rep.contractionRate},
            {"domination_rate", rep.dominationRate}, {"angle_radians", rep.angle}, {"regular", rep.regular}});
    }
    (void)startPeriod;
    return json::Value::Object{{"epsilon", options.epsilon}, {"max_L", options.maxL}, {"rows", rows},
        {"scope", "forward regularity along the contracting direction at every cycle point and the angle to the neutral direction; "
                  "the backward condition at the critical value and the explicit constants of Yang's Theorem B are not computed"}};
}

}  // namespace

json::Value evaluateSpectralEntryQuery(const json::Value& request) {
    const auto& cascade = request.at("cascade");
    const auto& flips = cascade.at("flips");
    if (flips.array().size() < 3) throw std::invalid_argument("spectral_entry: the cascade needs at least three flips");
    const std::string parameter = cascade.at("parameter").string("driver_amplitude");
    std::vector<c::FlipLatticeEntry> entries;
    for (std::size_t k = 0; k < flips.array().size(); ++k) {
        const auto& f = flips.array()[k];
        c::FlipLatticeEntry e;
        e.level = k;
        e.mu = f.at("parameter_value").isNull() ? f.at("parameter").number() : f.at("parameter_value").number();  // flip_cascade or map_cascade
        if (!f.at("multiplier_slope").isNull()) {
            e.slope = f.at("multiplier_slope").number();
            e.slopeTolerance = f.at("multiplier_slope_tolerance").number();
        }
        if (!f.at("log_det").isNull()) e.logDet = f.at("log_det").number();
        e.period = f.at("period").number();
        entries.push_back(e);
    }
    c::FlipLatticeOptions options;
    options.delta = request.at("delta").number(c::kFeigenbaumDelta);
    options.windowFirst = std::size_t(request.at("window").at("first").number(0));
    options.windowLast = std::size_t(request.at("window").at("last").number(jobDefault("spectral-entry.last")));
    options.boxRadius = request.at("box_radius").number(jobDefault("spectral-entry.box_radius"));
    options.thinBound = request.at("thin_bound").number(jobDefault("spectral-entry.thin_bound"));
    const auto& ref = request.at("reference");
    if (!ref.at("slope").isNull()) {
        options.referenceSlope = ref.at("slope").number();
        // The reference level's flip is read from another flip_cascade result when "cascade" and "level" are given.
        if (!ref.at("cascade").isNull()) {
            const auto& rf = ref.at("cascade").at("flips").array();
            const auto level = std::size_t(ref.at("level").number());
            if (level >= rf.size()) throw std::invalid_argument("spectral_entry: reference level beyond the reference cascade");
            options.referenceMu = rf[level].at("parameter_value").number();
        } else {
            options.referenceMu = ref.at("mu").number();
        }
        options.referenceMuInf = ref.at("mu_inf").number();
    }
    const auto a = c::analyzeFlipLattice(entries, options);

    json::Value::Array rows;
    for (const auto& r : a.rows)
        rows.push_back(json::Value::Object{{"level", double(r.level)}, {"mu", r.mu}, {"ratio", number(r.ratio)},
            {"mu_inf_from_delta", number(r.muInfFromDelta)}, {"mu_inf_from_ratio", number(r.muInfFromRatio)}, {"a_flip", number(r.aFlip)},
            {"multiplier_slope", number(r.slope)}, {"slope_ratio", number(r.slopeRatio)}, {"theta", number(r.theta)},
            {"log_det_per_map", number(r.logDetPerMap)}, {"determinant", number(r.predictedThin)},
            {"predicted_chart_slope_u", number(r.predictedSlopeU)}, {"predicted_box_half_width", number(r.predictedBoxHalfWidth)}});
    const double lnB = request.at("ln_b").isNull() ? std::numeric_limits<double>::quiet_NaN() : request.at("ln_b").number();
    json::Value::Array part;
    part.push_back(statusRow("A3", "unstable-coordinate slope L_u(k) = u_E / |mu_k - mu_inf| at the deepest level",
                             a.rows.back().predictedSlopeU, "spectral (first-order)",
                             "needs the calibration u_E; correction O(rho^k) in the stable eigenvalues and O(C_0 - 1)"));
    part.push_back(statusRow("A2", "depth offset ln(u_E / r_1) / ln delta: in u the box edge lies where the lattice would have index k + offset",
                             a.boxDepthOffset, "spectral (first-order)",
                             "u at the flip is the same at every level; the stable part N(w) is not included; the half-width of J is at most r_1 / L_k"));
    part.push_back(statusRow("A2", "first level with |det DP^p| <= b_0 (transverse size e(F))",
                             a.firstThinLevel == std::numeric_limits<std::size_t>::max() ? std::numeric_limits<double>::quiet_NaN() : double(a.firstThinLevel),
                             "spectral (first-order)", "the determinant of the cycle is exact; the chart identifies it with e(F) up to a level-independent constant"));
    part.push_back(statusRow("A3", "stable-coordinate slope L_s", std::numeric_limits<double>::quiet_NaN(), "needs chart certificate",
                             "L_s / L_u = O((nu/delta)^k) but the prefactor is the stable part of d G / d mu in the chart"));
    part.push_back(statusRow("A2", "box margin m = r_1 - N(w)", std::numeric_limits<double>::quiet_NaN(), "needs remainder bound",
                             "N(w) is the nonlinear remainder of the level map in the stable directions"));
    part.push_back(statusRow("A4", "sign change of u - h(s) on J", std::numeric_limits<double>::quiet_NaN(), "needs remainder bound",
                             "the sign of d u / d mu is spectral (the sign of the multiplier slope); the width of J needs N(w)"));
    part.push_back(statusRow("A5", "arithmetic constant C_0", std::numeric_limits<double>::quiet_NaN(), "needs remainder bound",
                             "exponentiated nonlinear remainder of the unstable eigenfunction"));
    json::Value::Object out{{"schema", "dynsyslab.spectral-entry/v1"}, {"system", cascade.at("system")}, {"parameter", parameter},
        {"delta", options.delta}, {"rows", rows},
        {"summary", json::Value::Object{{"mu_inf", a.muInf}, {"mu_inf_spread", number(a.muInfSpread)}, {"a_flip", a.aFlip},
            {"a_flip_spread", number(a.aFlipSpread)}, {"theta", number(a.theta)}, {"theta_spread", number(a.thetaSpread)},
            {"u_E", number(a.uE)}, {"u_E_over_box_radius", number(a.uEOverBox)}, {"box_depth_offset", number(a.boxDepthOffset)}, {"jacobian_per_map", number(a.jacobianPerMap)},
            {"jacobian_per_map_spread", number(a.jacobianSpread)}, {"ln_b_given", number(lnB)}}},
        {"part_a", part}, {"note", "first-order spectral prediction from the flip lattice, not a certificate"}};
    if (!request.at("regularity").isNull())
        out["regularity"] = regularity(request.at("regularity"), flips, parameter, cascade.at("start_period").number(1));
    return out;
}

}  // namespace dynsyslab::workflow
