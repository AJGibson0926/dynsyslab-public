// Analytic query operation "map_cascade": period-doubling cascades of one-parameter families of maps in double-double
// arithmetic (core/MapCascade.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
//  "system":{"name":"henon_map"|"standard_dissipative_map"|"logistic_map"|"sine_map","preset":..,"parameters":{..}} (a library map; replaces "family"),
//  "family":{"name":"logistic"|"quadratic"|"sine"|"quartic_quadratic"|"henon"|"henon_variable"|"standard_dissipative",
//            "epsilon":0, "b":0},
//  "parameter_start":2.9, "parameter_step":0.01, "levels":16, "merges":10, "start_state":[x, y]}
//   -> dynsyslab.map-cascade/v1: per flip the period, a_k (double and [hi, lo]), the orbit point and the other multiplier;
//      the Aitken accumulation a_inf; delta_k = (a_k - a_{k-1})/(a_{k+1} - a_k); the rescaled positions
//      s_k = (a_inf - a_k) delta^(k-1) / (a_inf - a_1); per merge (1D families) m_k, the landing point and the multiplier of
//      the period-2^(k-1) orbit it lands on; rho_k = (m_k - a_inf)/(a_inf - a_{k+1}) (core/MapCascade.hpp). Planar
//      families add per flip "log_det" (sum of ln |det Df| along the orbit) and "shrink_s" = -log_det, and "crossover":
//      per ratio delta_m (m = log2 of the middle flip's period) its s_m, the input of crossover_curve (Zisook 1981;
//      van der Weele et al. 1986). "henon" accepts b < 0 (orientation preserving; b = -1 is area preserving, where the
//      ratios tend to 8.7211: Benettin et al. 1980; Greene, MacKay, Vivaldi & Feigenbaum 1981, Physica D 3:468).
// Numerical evidence, not a certificate.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/core/MapCascade.hpp>

#include <cmath>
#include <stdexcept>
#include <cstddef>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using DD = dynsyslab::numerics::DoubleDouble;

namespace {
json::Value pair(DD v) { return json::Value::Array{v.hi, v.lo}; }

// "system": {"name": a library map id, "preset", "parameters"} replaces "family": the family and its fixed parameters are read
// from the library system, and the cascade runs in its parameter a (r for the logistic map). Same system entry as map solves.
json::Value familySpecOf(const json::Value& request) {
    const auto& system = request.at("system");
    if (system.isNull()) return request.at("family");
    c::SystemConfiguration requested;
    requested.identifier = system.at("name").string();
    requested.preset = system.at("preset").string();
    if (const auto* object = std::get_if<json::Value::Object>(&system.at("parameters").storage()))
        for (const auto& [key, value] : *object) requested.parameters[key] = value.number();
    const auto& id = requested.identifier;
    if (id == "logistic_map" || id == "sine_map") return json::Value::Object{{"name", id == "logistic_map" ? "logistic" : "sine"}};
    if (!c::isDiscreteMap(id)) throw std::invalid_argument("map_cascade: system " + id + " has no cascade family");
    const auto r = c::resolveDiscreteMapSystem(requested).parameters;
    if (id == "henon_map")
        return r.at("epsilon") == 0 ? json::Value::Object{{"name", "henon"}, {"b", r.at("b")}}
                                    : json::Value::Object{{"name", "henon_variable"}, {"b", -r.at("b")}, {"epsilon", r.at("epsilon")}};
    if (id == "standard_dissipative_map") return json::Value::Object{{"name", "standard_dissipative"}, {"b", r.at("b")}};
    throw std::invalid_argument("map_cascade: no cascade family for " + id + " (its dimension exceeds the cascade code's)");
}

c::MapFamily familyOf(const json::Value& spec) {
    c::MapFamily f;
    f.kind = c::mapFamilyKind(spec.at("name").string());
    f.epsilon = spec.at("epsilon").number(0);
    f.b = spec.at("b").number(0);
    return f;
}
}  // namespace

json::Value evaluateMapCascadeQuery(const json::Value& request) {
    const auto familySpec = familySpecOf(request);
    const auto family = familyOf(familySpec);
    c::MapCascadeOptions o;
    o.parameterStart = request.at("parameter_start").number();
    o.parameterStep = request.at("parameter_step").number();
    o.levels = std::size_t(request.at("levels").number(jobDefault("map-cascade.levels")));
    o.merges = std::size_t(request.at("merges").number(0));
    for (const auto& v : request.at("start_state").array()) o.startState.push_back(v.number());
    const auto r = c::mapCascade(family, o);
    const DD delta = c::feigenbaumDelta();
    json::Value::Array flips, merges, deltas, s, rho, crossover;
    for (const auto& f : r.flips) {
        json::Value::Array point;
        for (const auto& v : f.point) point.emplace_back(v.toDouble());
        json::Value::Object row{{"period", double(f.period)}, {"parameter", f.parameter.toDouble()},
                                {"parameter_dd", pair(f.parameter)}, {"point", point}, {"residual", f.residual}};
        if (std::isfinite(f.otherMultiplier)) row["other_multiplier"] = f.otherMultiplier;
        if (family.dimension() == 2) { row["log_det"] = f.logDet; row["shrink_s"] = -f.logDet; }
        flips.push_back(row);
    }
    const std::size_t n = r.flips.size();
    for (std::size_t k = 1; k + 1 < n; ++k) {
        const DD d = (r.flips[k].parameter - r.flips[k - 1].parameter) / (r.flips[k + 1].parameter - r.flips[k].parameter);
        deltas.push_back(json::Value::Object{{"value", d.toDouble()}, {"minus_delta", (d - delta).toDouble()}});
        crossover.push_back(json::Value::Object{{"m", std::log2(double(r.flips[k].period))}, {"period", double(r.flips[k].period)},
                                                {"delta", d.toDouble()}, {"s", -r.flips[k].logDet}});
    }
    if (n >= 3) {
        DD scale(1);
        for (std::size_t k = 0; k < n; ++k) {
            s.emplace_back(((r.accumulation - r.flips[k].parameter) * scale / (r.accumulation - r.flips[0].parameter)).toDouble());
            scale *= delta;
        }
    }
    for (std::size_t k = 0; k < r.merges.size(); ++k) {
        const auto& m = r.merges[k];
        merges.push_back(json::Value::Object{{"bands", double(m.bands)}, {"parameter", m.parameter.toDouble()},
                                             {"parameter_dd", pair(m.parameter)}, {"landing", m.landing.toDouble()},
                                             {"orbit_multiplier", m.orbitMultiplier}, {"residual", m.residual}});
        if (k + 1 < n) rho.emplace_back(((m.parameter - r.accumulation) / (r.accumulation - r.flips[k + 1].parameter)).toDouble());
    }
    return json::Value::Object{{"schema", "dynsyslab.map-cascade/v1"},
                               {"family", familySpec},
                               {"flips", flips},
                               {"accumulation", r.accumulation.toDouble()},
                               {"accumulation_dd", pair(r.accumulation)},
                               {"delta_ratios", deltas},
                               {"s", s},
                               {"merges", merges},
                               {"rho", rho},
                               {"crossover", crossover},
                               {"note", "double-double Newton continuation, not a certificate"}};
}

}  // namespace dynsyslab::workflow
