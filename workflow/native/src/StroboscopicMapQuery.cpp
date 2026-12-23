// Analytic query operation "stroboscopic_map": P^N and, when asked, its Jacobian DP^N at a batch of points, in one process
// (core::stroboscopicPowers, ForcedPeriodicOrbits.hpp: fixed-step DOP853 with the variational equation, Hairer, Norsett &
// Wanner 1993, sec. II.5; the stroboscopic map of Guckenheimer & Holmes 1983, sec. 1.5).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"stroboscopic_map",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//  "points":[[x...], ...], "periods":N, "monodromy":false,
//  "angle_components":[0], "steps_per_period":256, "threads":1,
//  "integrator":"dop853"}     // or "taylor" with "taylor_order":16 and steps_per_period default 40 (TaylorPeriodMap.hpp)
// Returns dynsyslab.stroboscopic-map/v1: "images" (P^N per point, angles on the branch nearest the start's) and, with
// "monodromy":true, "monodromies" (row-major DP^N per point). "threads" is capped at half the hardware threads and at the
// number of points. Numerical integration, not a certificate.
#include "OrbitCensusCommon.hpp"
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}
}  // namespace

json::Value evaluateStroboscopicMapQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    // As in half_period_map: the map applies the driver in model time; the system itself is built undriven.
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(),
                                    driver.at("phase_radians").number(0)};

    std::vector<std::vector<double>> points;
    for (const auto& p : request.at("points").array()) {
        std::vector<double> x;
        for (const auto& v : p.array()) x.push_back(v.number());
        points.push_back(std::move(x));
    }
    const double periods = request.at("periods").number(1);
    if (!(periods >= 1) || periods > 1e7 || periods != double(std::size_t(periods)))
        throw std::invalid_argument("stroboscopic_map: periods must be a positive integer");
    const bool monodromy = request.at("monodromy").boolean(false);

    const auto settings = census::stroboscopicSettings(request);   // "integrator":"dop853" (default) or "taylor"

    const std::size_t cap = std::max<std::size_t>(1, std::thread::hardware_concurrency() / 2);
    const auto asked = std::size_t(std::max(1.0, request.at("threads").number(1)));
    const std::size_t threads = std::max<std::size_t>(1, std::min({asked, cap, points.size()}));
    std::vector<std::unique_ptr<c::ODESystem>> systems;
    std::vector<const c::ODESystem*> workers;
    for (std::size_t i = 0; i < threads; ++i) {
        systems.push_back(c::createSystem(config));
        workers.push_back(systems.back().get());
    }
    const auto result = c::stroboscopicPowers(workers, drive, settings, points, std::size_t(periods), monodromy);

    json::Value::Array images, monodromies;
    for (const auto& y : result.images) images.push_back(numbers(y));
    for (const auto& m : result.monodromies) monodromies.push_back(numbers(m));
    json::Value::Object out{{"schema", "dynsyslab.stroboscopic-map/v1"},
                            {"system", systems.front()->descriptor().identifier},
                            {"amplitude", drive.amplitude},
                            {"periods", periods},
                            {"steps_per_period", double(settings.stepsPerPeriod)},
                            {"integrator", settings.integrator},
                            {"threads", double(threads)},
                            {"dimension", double(systems.front()->descriptor().stateDimension)},
                            {"images", images},
                            {"note", "numerical integration, not a certificate"}};
    if (monodromy) out["monodromies"] = monodromies;
    return out;
}

}  // namespace dynsyslab::workflow
