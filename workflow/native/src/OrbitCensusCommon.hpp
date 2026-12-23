#pragma once
// Shared request parsing for the period-map statistics operations (OrbitCensusQuery.cpp, MergeStatisticsQuery.cpp) and the
// "integrator" option of the stroboscopic queries: the system with its driver, the Taylor period map (core/TaylorPeriodMap.hpp)
// and an optional parameter line.
//   "system":{"name":..., "preset":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//   "angle_components":[0], "taylor_order":16, "steps_per_period":40,
//   "parameter":{"name":"amplitude" | <system parameter>, "values":[...]}      (optional; default: the driver amplitude)
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/AttractorCensus.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/TaylorPeriodMap.hpp>

#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace dynsyslab::workflow::census {
namespace c = dynsyslab::core;

inline std::vector<double> numbers(const json::Value& v) {
    std::vector<double> out;
    if (!v.isNull()) for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}
inline std::vector<std::vector<double>> states(const json::Value& v) {
    std::vector<std::vector<double>> out;
    if (!v.isNull()) for (const auto& x : v.array()) out.push_back(numbers(x));
    return out;
}
inline json::Value array(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}
inline json::Value arrays(const std::vector<std::vector<double>>& v) {
    json::Value::Array a;
    for (const auto& x : v) a.push_back(array(x));
    return a;
}
inline std::size_t count(const json::Value& request, const char* key, double fallback, double max = 1e12) {
    const double v = request.at(key).number(fallback);
    if (!(v >= 0) || v > max || v != double(std::size_t(v))) throw std::invalid_argument(std::string(key) + " must be a non-negative integer");
    return std::size_t(v);
}
// At most half the hardware threads (the house rule for interactive runs).
inline std::size_t threads(const json::Value& request) {
    const std::size_t cap = std::max<std::size_t>(1, std::thread::hardware_concurrency() / 2);
    return std::max<std::size_t>(1, std::min<std::size_t>(cap, count(request, "threads", 1, 1024)));
}

// "integrator":"taylor" (with "taylor_order") or "dop853" for the existing stroboscopic queries; steps default 40 / 256.
inline c::StroboscopicSettings stroboscopicSettings(const json::Value& request) {
    c::StroboscopicSettings s;
    s.integrator = request.at("integrator").string("dop853");
    s.taylorOrder = count(request, "taylor_order", 16, 60);
    s.stepsPerPeriod = count(request, "steps_per_period", s.integrator == "taylor" ? 40 : 256, 1e6);
    for (const auto& a : numbers(request.at("angle_components"))) s.angles.push_back(std::size_t(a));
    return s;
}

// The system and driver of the request, with one parameter changed when `name` is given ("amplitude" changes the driver).
struct ForcedSystem {
    std::shared_ptr<const c::ODESystem> system;
    c::SinusoidalDriver driver;
    c::TaylorSettings settings;
    [[nodiscard]] std::unique_ptr<c::TaylorPeriodMap> map() const { return std::make_unique<c::TaylorPeriodMap>(*system, driver, settings); }
};
inline ForcedSystem forcedSystem(const json::Value& request, const std::string& name = {}, double value = 0) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& d = spec.at("driver");
    ForcedSystem out;
    out.driver = {d.at("amplitude").number(), d.at("frequency_hz").number(), d.at("phase_radians").number(0)};
    if (name == "amplitude") out.driver.amplitude = value;
    else if (!name.empty()) config.parameters[name] = value;
    out.system = c::createSystem(config);
    out.settings.order = count(request, "taylor_order", 16, 60);
    out.settings.stepsPerPeriod = count(request, "steps_per_period", 40, 1e5);
    for (const auto& a : numbers(request.at("angle_components"))) out.settings.angles.push_back(std::size_t(a));
    return out;
}
// The parameter line: name and values (default: the driver amplitude, one value).
struct ParameterLine { std::string name; std::vector<double> values; };
inline ParameterLine parameterLine(const json::Value& request) {
    const auto& p = request.at("parameter");
    if (p.isNull()) return {"amplitude", {request.at("system").at("driver").at("amplitude").number()}};
    ParameterLine line{p.at("name").string("amplitude"), numbers(p.at("values"))};
    if (line.values.empty()) throw std::invalid_argument("parameter.values must list at least one value");
    return line;
}
// Start states: "starts" as given, else "random_starts":{"count","low","high","seed"}.
inline std::vector<std::vector<double>> startStates(const json::Value& request, std::uint64_t seed, std::size_t fallbackCount) {
    if (!request.at("starts").isNull()) return states(request.at("starts"));
    const auto& r = request.at("random_starts");
    if (r.isNull()) throw std::invalid_argument("give starts or random_starts {count, low, high}");
    return c::randomStates(numbers(r.at("low")), numbers(r.at("high")), count(r, "count", double(fallbackCount)),
                           std::uint64_t(r.at("seed").number(double(seed))));
}

}  // namespace dynsyslab::workflow::census
