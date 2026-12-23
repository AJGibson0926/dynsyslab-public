// family_certificate design: the level frames and the automatic tilt (core/LevelFrames.hpp; docs/architecture/CERTIFICATE_COVER.md,
// "Level frames and the tilt"). Thin conversion between the request and the core; floating point design values only.
//
// "level_frames":{"flips":[gamma_0, gamma_1, ...] | a flip_cascade report's "flips" (objects with "amplitude" = kappa gamma or
//                 "parameter_value"), "max_level":5, "steps":2048, "start":[x, v], "angle":true, "window":0, "seeds":40,
//                 "reach":2.5, "disc_radius":1.2,
//                 "level":k0 (use that row whatever the rule says)}
//   -> rows like levels_wu.py (n, N, b_N, Lambda, frame, distances), the level chosen by "level_rule", and the chart's frame
//      and periods. Without "amplitude.center" the target is the Aitken-type limit of the last flips (ratio delta),
//      refined by core::refineAccumulation ("refine":true, "refine_step":1e-9) and reported as "gamma_refinement".
// "tilt":"auto" | {"candidates":[...],"y":[...],"s_real":12,"s_imag":6,"n_real":25,"n_imag":7} -> the tilt with the largest
//   sampled min |dX/ds| (tilt_scores lists every candidate).
#include "LevelFrameQuery.hpp"
#include "JobDefaults.hpp"

#include <cmath>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
json::Value numbers(const std::vector<double>& v) { json::Value::Array a; for (double x : v) a.push_back(x); return a; }
json::Value pair(const std::array<double, 2>& v) { return numbers({v[0], v[1]}); }
}  // namespace

std::vector<double> flipParameters(const json::Value& flips, double kappa) {
    std::vector<double> out;
    for (const auto& f : flips.array()) {
        if (std::holds_alternative<double>(f.storage())) out.push_back(f.number());
        else if (!f.at("amplitude").isNull()) out.push_back(f.at("amplitude").number() / kappa);
        else out.push_back(f.at("parameter_value").number());
    }
    return out;
}

LevelFrameResult designLevelFrames(const json::Value& spec, const c::ChartOracle& map, const json::Value& amplitudeCenter,
                                   const json::Value& rule) {
    c::LevelFrameOptions o;
    o.flips = flipParameters(spec.at("flips"), map.kappa == 0 ? 1 : map.kappa);
    o.maxLevel = int(spec.at("max_level").number(jobDefault("level-frame.max_level")));
    o.steps = int(spec.at("steps").number(o.steps));
    o.angle = spec.at("angle").boolean(map.a != 0);
    o.window = spec.at("window").number(0);
    o.seeds = int(spec.at("seeds").number(jobDefault("level-frame.seeds")));
    o.reach = spec.at("reach").number(jobDefault("level-frame.reach"));
    o.discRadius = spec.at("disc_radius").number(jobDefault("level-frame.disc_radius"));
    if (!spec.at("transversal_degree").isNull()) { o.transversalDegree = int(spec.at("transversal_degree").number()); o.autoDegree = false; }
    o.nodes = int(spec.at("nodes").number(o.nodes));
    if (!spec.at("start").isNull()) o.start = {spec.at("start").array().at(0).number(), spec.at("start").array().at(1).number()};
    else if (!spec.at("flips").array().empty() && !std::holds_alternative<double>(spec.at("flips").array()[0].storage())
             && !spec.at("flips").array()[0].at("state").isNull()) {   // flip_cascade's first orbit point
        const auto& st = spec.at("flips").array()[0].at("state").array();
        o.start = {st.at(0).number(), st.at(1).number()};
    }
    LevelFrameResult r;
    if (std::holds_alternative<double>(amplitudeCenter.storage())) r.gamma = amplitudeCenter.number();
    else {   // gamma_inf ~ g_k + (g_k - g_{k-1}) / (d - 1), d the last ratio of flip gaps
        const auto& f = o.flips;
        if (f.size() < 3) throw std::invalid_argument("level_frames: give amplitude.center or at least three flips");
        const std::size_t k = f.size() - 1;
        const double d = (f[k - 1] - f[k - 2]) / (f[k] - f[k - 1]);
        const double extrapolated = f[k] + (f[k] - f[k - 1]) / (d - 1);
        r.gamma = extrapolated;
        if (spec.at("refine").boolean(true)) {
            auto refined = c::refineAccumulation(map, extrapolated, spec.at("refine_step").number(jobDefault("level-frame.refine_step")), o, &r.stopped);
            r.gamma = refined.gamma;
            r.rows = std::move(refined.rows);
            r.refinement = json::Value::Object{{"extrapolated", extrapolated}, {"level", double(refined.level)}, {"steps", numbers(refined.steps)},
                                               {"gamma", refined.gamma}};
        }
    }
    if (r.rows.empty()) r.rows = c::levelFrames(map, r.gamma, o, &r.stopped);
    std::vector<c::LevelCandidate> cands;
    for (const auto& row : r.rows) if (row.n > 0) cands.push_back({row.n, row.jacobian, row.discConjugate});
    r.choice = c::chooseLevel(cands, rule.at("c2sharp").number(jobDefault("level-frame.c2sharp")), rule.at("r1").number(jobDefault("level-frame.r1")), rule.at("b0").number(jobDefault("level-frame.b0")));
    if (!spec.at("level").isNull()) {   // a fixed level (the k0 mode: "max_level" = "level" = k0); the rule's verdict is kept
        const int n = int(spec.at("level").number());
        if (n < 1 || std::size_t(n) >= r.rows.size()) throw std::invalid_argument("level_frames: no row for the requested level");
        r.choice = c::LevelChoice{n, "level " + std::to_string(n) + " as requested; rule: " + r.choice.reason};
    }
    // Default R: the level-5 pendulum's 2e-8 (FAMILY certificate, December 2026), scaled to this family. gamma_k - gamma_inf
    // ~ C delta^-k with a family constant C, and the level-n map moves with (gamma - gamma_inf) delta^n / C, so R scales
    // with |gamma_3 - gamma_inf| (1.6192e-4 for the pendulum) and by delta^(5 - n) for another level.
    if (r.choice.level > 0 && o.flips.size() >= 4)
        r.radius = 2e-8 * std::abs(o.flips[3] - r.gamma) / 1.6192e-4 * std::pow(4.669201609102990, 5 - r.choice.level);
    json::Value::Array rows;
    for (const auto& row : r.rows)
        rows.push_back(json::Value::Object{
            {"n", double(row.n)}, {"N", double(row.N)}, {"b_N", row.jacobian}, {"a_u", row.unstableMultiplier}, {"anchor", pair(row.anchor)},
            {"critical_point", pair(row.frame.critical)}, {"frame_o", pair(row.frame.origin)}, {"frame_u", pair(row.frame.u)},
            {"frame_e", pair(row.frame.e)}, {"Lambda", row.frame.lambda}, {"pi_c", row.frame.piC},
            {"d_raw", std::isfinite(row.distanceRaw) ? json::Value(row.distanceRaw) : json::Value()},
            {"d_conj", std::isfinite(row.distanceConjugate) ? json::Value(row.distanceConjugate) : json::Value()},
            {"disc_conj", std::isfinite(row.discConjugate) ? json::Value(row.discConjugate) : json::Value()},
            {"multiplier", std::isfinite(row.fixedPointMultiplier) ? json::Value(row.fixedPointMultiplier) : json::Value()},
            {"h", numbers(row.conjugacy)}, {"f_nodes_pi", numbers(row.nodesPi)}, {"f_nodes_val", numbers(row.nodesValue)}, {"branch_points", double(row.branchPoints)}, {"transversal_degree", double(row.transversalDegree)}});
    r.json = rows;
    return r;
}

c::TiltChoice designTilt(const json::Value& spec, const c::ChartOracle& oracle, double gamma) {
    c::TiltOptions t;
    if (std::holds_alternative<json::Value::Object>(spec.storage())) {
        if (!spec.at("candidates").isNull()) for (const auto& x : spec.at("candidates").array()) t.candidates.push_back(x.number());
        if (!spec.at("y").isNull()) { t.y.clear(); for (const auto& x : spec.at("y").array()) t.y.push_back(x.number()); }
        t.sReal = spec.at("s_real").number(t.sReal); t.sImag = spec.at("s_imag").number(t.sImag);
        t.nReal = int(spec.at("n_real").number(t.nReal)); t.nImag = int(spec.at("n_imag").number(t.nImag));
    }
    return c::chooseTilt(oracle, gamma, t);
}

}  // namespace dynsyslab::workflow
