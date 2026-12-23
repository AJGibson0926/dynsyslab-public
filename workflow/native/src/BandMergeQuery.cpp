// Analytic query operation "band_merges": band merges and crises located as tangencies of invariant manifolds of a planar
// family, and merges predicted from the flips (core/HomoclinicTangency.hpp; Grebogi, Ott & Yorke 1983; Grebogi, Ott,
// Romeiras & Yorke 1987; Takahasi 2012 for the heteroclinic picture).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"band_merges",
//  "map":{"kind":"forced"|"half_period"|"henon", "b":0.3},   // forced: the stroboscopic map; the parameter is the driver amplitude
//  "system":{"name":..., "parameters":{...}, "driver":{"frequency_hz":f, "phase_radians":phi}},   // forced, half_period
//  "angle_components":[0], "steps_per_period":256, "reflection":[-1,-1], "integrator":"dop853" (or "taylor", forced only),
//  "merges":[{"period":q, "saddle_parameter":a0, "saddle_guess":[x,y], "start":a, "second":a',
//             "segment":0.02, "samples":400, "max_images":24,
//             "source":{"period":p, "guess":[x,y], "parameter":a1, "target_point":j},          // optional: heteroclinic
//             "contacts":8 (1 without "source"), "compare_homoclinic":false}, ...],             // optional
//  "flips":[a_1,...,a_n], "predict":K,                                                            // optional
//  "cascade":<dynsyslab.flip-cascade/v1 report>, "levels":L,                                       // optional
//  "tangency":"homoclinic"|"heteroclinic"|"both"}                                                 // optional, for "cascade"
// Without "source" a merge is the homoclinic tangency of the saddle Q of period q: within O(b_k) of the merge, b_k the
// Jacobian of the level map. With "source" it is the tangency of W^u(P) (P of period p, continued from "guess" at
// "parameter", default saddle_parameter) with W^s(Q): for merge k, P of period 2^k and Q of period 2^(k-1), the exact planar
// merge (research/theory-compendium/REFEREE-CLOSURE2.md, Part C). "contacts" folds are followed and the tangency met first
// coming from the side of "start" away from "second" is kept; all are listed in "contacts". "compare_homoclinic" also runs
// the one-fold homoclinic search of earlier releases and reports "homoclinic_parameter" and "homoclinic_gap" (homoclinic
// minus heteroclinic).
// "cascade" chains the two operations: its flips are used for the prediction, and merges 1..L (default 1) are located from the
// orbit each flip leaves behind, starting at the predicted parameter, so no guess has to be copied by hand. "tangency" picks
// the kind for these (default homoclinic; heteroclinic and both take P from the next flip of the report).
// Returns dynsyslab.band-merges/v1. A merge that fails carries "error" and the others are still computed. "clock" holds
// flips, merges (located, else predicted) and the accumulation point in the form `sweep clock` reads.
#include "OrbitCensusCommon.hpp"
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/HalfPeriodMap.hpp>
#include <dynsyslab/core/HomoclinicTangency.hpp>

#include <algorithm>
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

c::PlanarFamily family(const json::Value& request) {
    const auto& map = request.at("map");
    const auto kind = map.at("kind").string("forced");
    if (kind == "henon") {
        const double b = map.at("b").number();
        return [b](double a, double* z, double* j) {
            if (j) { j[0] = -2 * a * z[0]; j[1] = 1; j[2] = b; j[3] = 0; }
            const double x = 1 - a * z[0] * z[0] + z[1];
            z[1] = b * z[0]; z[0] = x;
        };
    }
    if (kind != "forced" && kind != "half_period") throw std::invalid_argument("band_merges: map kind must be forced, half_period or henon");
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const c::SinusoidalDriver drive{0.0, spec.at("driver").at("frequency_hz").number(), spec.at("driver").at("phase_radians").number(0)};
    const std::shared_ptr<const c::ODESystem> system = c::createSystem(config);
    if (system->descriptor().stateDimension != 2) throw std::invalid_argument("band_merges: the system must have two state components");
    c::HalfPeriodSettings half;
    half.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("band-merge.steps_per_period")));
    half.reflection = numbers(request.at("reflection"));
    auto full = census::stroboscopicSettings(request);   // "integrator":"taylor" for the forced map (TaylorPeriodMap.hpp)
    full.angles.clear();                                   // the tangency wraps angles itself
    const bool isHalf = kind == "half_period";
    return [=](double amplitude, double* z, double* j) {
        auto driver = drive;
        driver.amplitude = amplitude;
        std::vector<double> jacobian;
        const std::vector<double> x{z[0], z[1]};
        const auto y = isHalf ? c::halfPeriodMap(*system, driver, half, x, j ? &jacobian : nullptr)
                              : c::stroboscopicMap(*system, driver, full, x, j ? &jacobian : nullptr);
        z[0] = y[0]; z[1] = y[1];
        if (j) for (std::size_t i = 0; i < 4; ++i) j[i] = jacobian[i];
    };
}

json::Value merge(const c::PlanarFamily& map, const json::Value& m, const std::vector<std::size_t>& angles) {
    c::HomoclinicTangencyOptions o;
    o.period = std::size_t(m.at("period").number(1));
    o.saddleParameter = m.at("saddle_parameter").number();
    o.saddleGuess = numbers(m.at("saddle_guess"));
    o.start = m.at("start").number();
    o.second = m.at("second").number();
    o.segment = m.at("segment").number(o.segment);
    o.samples = std::size_t(m.at("samples").number(double(o.samples)));
    o.maxImages = std::size_t(m.at("max_images").number(double(o.maxImages)));
    o.angles = angles;
    const auto& source = m.at("source");
    o.contacts = std::size_t(m.at("contacts").number(source.isNull() ? 1 : 8));
    json::Value::Object out{{"period", double(o.period)}};
    try {
        c::HomoclinicTangency t;
        if (source.isNull()) {
            out["tangency"] = std::string("homoclinic");
            t = c::homoclinicTangency(map, o);
        } else {
            c::HeteroclinicTangencyOptions h;
            h.target = o;
            h.sourcePeriod = std::size_t(source.at("period").number());
            h.sourceGuess = numbers(source.at("guess"));
            h.sourceParameter = source.at("parameter").number(o.saddleParameter);
            if (!source.at("target_point").isNull()) h.targetPoint = std::size_t(source.at("target_point").number());
            const auto het = c::heteroclinicTangency(map, h);
            t = het.tangency;
            out["tangency"] = std::string("heteroclinic");
            out["source"] = array(het.source);
            out["source_period"] = double(het.sourcePeriod);
            out["source_unstable_multiplier"] = het.sourceUnstable;
            out["source_stable_multiplier"] = het.sourceStable;
            out["target_point"] = double(het.targetPoint);
            out["step"] = double(het.step);
            if (m.at("compare_homoclinic").boolean(false)) {
                try {   // the fixed-generation search of earlier releases: one candidate fold
                    auto one = o;
                    one.contacts = 1;
                    const auto hom = c::homoclinicTangency(map, one);
                    out["homoclinic_parameter"] = hom.parameter;
                    out["homoclinic_refinement"] = hom.refinement;
                    out["homoclinic_gap"] = hom.parameter - t.parameter;
                } catch (const std::runtime_error& e) {
                    out["homoclinic_error"] = std::string(e.what());
                }
            }
        }
        out["parameter"] = t.parameter;
        out["refinement"] = t.refinement;
        out["saddle"] = array(t.saddle);
        out["unstable_multiplier"] = t.unstable;
        out["stable_multiplier"] = t.stable;
        out["fold"] = t.fold;
        out["images"] = double(t.images);
        out["residual"] = t.residual;
        out["homoclinic_exponent"] = t.homoclinicExponent;
        out["heteroclinic_exponent"] = t.heteroclinicExponent;
        out["contacts"] = array(t.contacts);
    } catch (const std::runtime_error& e) {
        out["error"] = std::string(e.what());
    }
    return out;
}
}  // namespace

json::Value evaluateBandMergesQuery(const json::Value& request) {
    json::Value::Object out{{"schema", "dynsyslab.band-merges/v1"}, {"note", "numerical evidence, not a certificate"}};
    const auto& cascade = request.at("cascade");
    auto flips = numbers(request.at("flips"));
    json::Value::Array wanted, chained;
    if (!request.at("merges").isNull()) wanted = request.at("merges").array();
    if (!cascade.isNull()) {
        if (cascade.at("schema").string() != "dynsyslab.flip-cascade/v1")
            throw std::invalid_argument("band_merges: cascade must be a dynsyslab.flip-cascade/v1 report");
        if (flips.empty()) for (const auto& f : cascade.at("flips").array()) flips.push_back(f.at("amplitude").number());
    }
    const auto predict = std::size_t(request.at("predict").number(flips.size() >= 4 ? 4 : 0));
    const auto levels = cascade.isNull() ? std::size_t{0} : std::size_t(request.at("levels").number(1));
    c::MergePrediction prediction;
    if (!flips.empty() && (predict || levels)) prediction = c::predictMerges(flips, std::max(predict, levels));
    if (levels) {
        const auto& rows = cascade.at("flips").array();
        const auto kind = request.at("tangency").string("homoclinic");
        if (kind != "homoclinic" && kind != "heteroclinic" && kind != "both")
            throw std::invalid_argument("band_merges: tangency must be homoclinic, heteroclinic or both");
        const bool hetero = kind != "homoclinic";
        if (levels + (hetero ? 1 : 0) > rows.size())
            throw std::invalid_argument("band_merges: levels exceeds the flips of the cascade report (heteroclinic needs one more)");
        for (std::size_t k = 0; k < levels; ++k) {
            const double start = prediction.merges[k];
            json::Value::Object row{{"period", rows[k].at("period")}, {"saddle_parameter", rows[k].at("amplitude")},
                {"saddle_guess", rows[k].at("state")}, {"start", start},
                {"second", start + 1e-3 * (start - prediction.accumulation)}};
            if (hetero) {   // P_k is the orbit that flip k + 1 destabilizes
                row["source"] = json::Value::Object{{"period", rows[k + 1].at("period")}, {"guess", rows[k + 1].at("state")},
                    {"parameter", rows[k + 1].at("amplitude")}};
                row["compare_homoclinic"] = kind == "both";
            }
            chained.push_back(row);
        }
    }
    std::vector<double> clock = prediction.merges;
    if (!wanted.empty() || !chained.empty()) {
        const auto map = family(request);
        std::vector<std::size_t> angles;
        for (const double a : numbers(request.at("angle_components"))) angles.push_back(std::size_t(a));
        json::Value::Array rows;
        for (std::size_t k = 0; k < chained.size(); ++k) {
            rows.push_back(merge(map, chained[k], angles));
            if (!rows.back().at("parameter").isNull()) clock[k] = rows.back().at("parameter").number();
        }
        for (const auto& m : wanted) {
            rows.push_back(merge(map, m, angles));
            // Without a prediction the located merges are all there is to mark.
            if (prediction.merges.empty() && !rows.back().at("parameter").isNull()) clock.push_back(rows.back().at("parameter").number());
        }
        out["merges"] = rows;
    }
    json::Value::Object marks{{"flips", array(flips)}, {"merges", array(clock)}};
    if (!prediction.merges.empty()) {
        out["prediction"] = json::Value::Object{{"accumulation", prediction.accumulation}, {"scale", prediction.scale},
            {"curvature", prediction.curvature}, {"irrelevant", prediction.irrelevant}, {"merges", array(prediction.merges)}};
        marks["accumulation"] = prediction.accumulation;
    }
    out["clock"] = marks;
    return out;
}

}  // namespace dynsyslab::workflow
