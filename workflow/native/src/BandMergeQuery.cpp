// Analytic query operation "band_merges": band merges and crises located as homoclinic tangencies of a planar family, and
// merges predicted from the flips (core/HomoclinicTangency.hpp; Grebogi, Ott & Yorke 1983, 1987).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"band_merges",
//  "map":{"kind":"forced"|"half_period"|"henon", "b":0.3},   // forced: the stroboscopic map; the parameter is the driver amplitude
//  "system":{"name":..., "parameters":{...}, "driver":{"frequency_hz":f, "phase_radians":phi}},   // forced, half_period
//  "angle_components":[0], "steps_per_period":256, "reflection":[-1,-1],
//  "merges":[{"period":q, "saddle_parameter":a0, "saddle_guess":[x,y], "start":a, "second":a',
//             "segment":0.02, "samples":400, "max_images":24}, ...],                              // optional
//  "flips":[a_1,...,a_n], "predict":K,                                                            // optional
//  "cascade":<dynsyslab.flip-cascade/v1 report>, "levels":L}                                       // optional
// "cascade" chains the two operations: its flips are used for the prediction, and merges 1..L (default 1) are located from the
// orbit each flip leaves behind, starting at the predicted parameter, so no guess has to be copied by hand.
// Returns dynsyslab.band-merges/v1. A merge that fails carries "error" and the others are still computed. "clock" holds
// flips, merges (located, else predicted) and the accumulation point in the form `sweep clock` reads.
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
    half.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(256));
    half.reflection = numbers(request.at("reflection"));
    c::StroboscopicSettings full;
    full.stepsPerPeriod = half.stepsPerPeriod;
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
    json::Value::Object out{{"period", double(o.period)}};
    try {
        const auto t = c::homoclinicTangency(map, o);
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
        if (levels > rows.size()) throw std::invalid_argument("band_merges: levels exceeds the flips of the cascade report");
        for (std::size_t k = 0; k < levels; ++k) {
            const double start = prediction.merges[k];
            chained.push_back(json::Value::Object{{"period", rows[k].at("period")}, {"saddle_parameter", rows[k].at("amplitude")},
                {"saddle_guess", rows[k].at("state")}, {"start", start},
                {"second", start + 1e-3 * (start - prediction.accumulation)}});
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
