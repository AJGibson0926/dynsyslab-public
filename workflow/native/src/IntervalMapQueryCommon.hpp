#pragma once
// Shared parsing and output of the one-dimensional map queries (IntervalMapQueries.cpp, InvariantDensityQuery.cpp;
// core/IntervalMaps.hpp, core/IntervalErgodicTheory.hpp; docs/architecture/ERGODIC_THEORY.md).
#include <dynsyslab/core/IntervalErgodicTheory.hpp>
#include <dynsyslab/core/IntervalMaps.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>

namespace dynsyslab::workflow::detail {

inline json::Value numberOrNull(std::optional<double> value) {
    return value && std::isfinite(*value) ? json::Value(*value) : json::Value();
}

inline json::Value numberArray(const std::vector<double>& values) {
    json::Value::Array out;
    out.reserve(values.size());
    for (const double x : values) out.push_back(std::isfinite(x) ? json::Value(x) : json::Value());
    return json::Value(std::move(out));
}

// {"map":{"name":"logistic_map" (or "logistic"), "parameters":{"r":3.9}}}; a value overrides one parameter (diagrams).
inline core::IntervalMap intervalMapFrom(const json::Value& request, const std::string& operation,
                                         const std::string& override = {}, double value = 0) {
    const auto& spec = request.at("map");
    std::string name = spec.at("name").string("logistic_map");
    if (!core::isIntervalMap(name) && core::isIntervalMap(name + "_map")) name += "_map";
    if (!core::isIntervalMap(name)) throw std::invalid_argument(operation + ": unknown map " + name);
    std::map<std::string, double> parameters;
    if (const auto* object = std::get_if<json::Value::Object>(&spec.at("parameters").storage()))
        for (const auto& [key, item] : *object) parameters[key] = item.number(NAN);
    if (!override.empty()) parameters[override] = value;
    return core::IntervalMap(name, parameters);
}

inline double startFrom(const json::Value& request, const core::IntervalMap& map) {
    const double fallback = core::intervalMapDescriptor(map.identifier()).defaultStart;
    const double start = request.at("start").number(fallback);
    if (!std::isfinite(start) || start < map.lower() || start > map.upper()) throw std::invalid_argument("start must lie in the map's domain");
    return start;
}

inline std::size_t countFrom(const json::Value& request, const char* key, double fallback, double maximum) {
    const double n = request.at(key).number(fallback);
    if (!std::isfinite(n) || n < 0 || n > maximum) throw std::invalid_argument(std::string(key) + " must lie in [0, " + std::to_string(maximum) + "]");
    return static_cast<std::size_t>(n);
}

// The map, its parameters and what is known about it exactly.
inline json::Value mapDescription(const core::IntervalMap& map) {
    const auto& d = core::intervalMapDescriptor(map.identifier());
    const auto facts = map.facts();
    json::Value::Object parameters;
    for (const auto& [key, value] : map.parameters()) parameters[key] = value;
    json::Value::Array cuts;
    for (const double c : map.cuts()) cuts.emplace_back(c);
    return json::Value::Object{
        {"name", map.identifier()}, {"label", d.label}, {"formula", d.formula}, {"reference", d.reference},
        {"parameters", json::Value(std::move(parameters))},
        {"domain", json::Value(json::Value::Array{map.lower(), map.upper()})}, {"circle", map.circle()},
        {"cuts", json::Value(std::move(cuts))},
        {"exact", json::Value(json::Value::Object{
            {"density_formula", facts.densityFormula}, {"lyapunov", numberOrNull(facts.lyapunov)},
            {"topological_entropy", numberOrNull(facts.topologicalEntropy)},
            {"topological_entropy_infinite", facts.topologicalEntropy && std::isinf(*facts.topologicalEntropy)},
            {"source", facts.source}})}};
}

// The graph of f on `points` points, broken (null) where it jumps.
inline json::Value mapGraph(const core::IntervalMap& map, std::size_t points = 801) {
    std::vector<double> x, y;
    const auto cuts = map.cuts();
    const double span = map.upper() - map.lower();
    double previous = NAN;
    for (std::size_t i = 0; i < points; ++i) {
        const double t = map.lower() + span * (double(i) / double(points - 1));
        const double u = map.circle() && i + 1 == points ? map.upper() - 1e-12 * span : t;
        const double v = map.identifier() == "gauss_map" && u <= 0 ? NAN : map.apply(u);
        if (std::isfinite(previous) && std::isfinite(v) && std::abs(v - previous) > 0.5 * span) { x.push_back(NAN); y.push_back(NAN); }
        x.push_back(u); y.push_back(v);
        previous = v;
    }
    return json::Value::Object{{"x", numberArray(x)}, {"y", numberArray(y)}};
}

inline json::Value birkhoffJson(const core::BirkhoffAverage& b) {
    std::vector<double> checkpoints(b.checkpoints.begin(), b.checkpoints.end());
    return json::Value::Object{{"mean", b.mean}, {"standard_error", b.standardError}, {"half_difference", b.halfDifference},
                               {"converged", b.converged}, {"count", double(b.count)},
                               {"checkpoints", numberArray(checkpoints)}, {"running", numberArray(b.running)}};
}

}  // namespace dynsyslab::workflow::detail
