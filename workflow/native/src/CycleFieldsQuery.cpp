// Analytic query operation "cycle_fields": the cyclic index and the slow principal eigenfunction of an attracting forced
// cycle on a grid of start states (core::forcedCycleField, ForcedPeriodicOrbits.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"cycle_fields",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//  "orbit_guess":[...], "period":p, "angle_components":[0], "steps_per_period":256,
//  "grid":{"x":[lo, hi, n], "y":[lo, hi, n]}, "max_periods":2000, "capture_radius":1e-3}
// The grid spans state components 0 and 1 (planar systems). Returns dynsyslab.cycle-fields/v1: the orbit, its multipliers, the
// left eigenvector, and per grid point (row-major, x fastest) the index (-1: not captured), psi and the capture time.
// Across a flip at A*, sgn(psi) below A* and the half-cycle bit of the period-2p index above it label the same regions
// (Kvalheim & Revzen 2021 for psi; Guckenheimer & Holmes 1983, sec. 3.5, for the flip).
// "shooting":"multiple" solves the orbit by multiple shooting (ForcedOrbitShooting.hpp). A cycle that is not attracting (a
// saddle, say) has no basin: the result then carries the orbit, its multipliers, its type and, for a planar saddle, the
// crisis exponent, with "fields" null (operation forced_orbit searches, continues and certifies such orbits).
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/ForcedOrbitShooting.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

json::Value evaluateCycleFieldsQuery(const json::Value& request) {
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
    const auto system = c::createSystem(config);
    if (system->descriptor().stateDimension != 2) throw std::invalid_argument("cycle_fields: planar systems only");

    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("cycle-fields.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    std::vector<double> guess;
    for (const auto& x : request.at("orbit_guess").array()) guess.push_back(x.number());
    const auto period = std::size_t(request.at("period").number(1));
    const auto shooting = request.at("shooting").string("single");
    const auto orbit = shooting == "multiple" ? c::forcedOrbitShooting(*system, drive, settings, {guess}, period)
                                              : c::forcedPeriodicOrbit(*system, drive, settings, guess, period);
    const auto stability = c::orbitStability(orbit);
    if (stability.type != "sink") {
        json::Value::Array points, multipliers;
        for (const auto& q : orbit.points) points.push_back(json::Value::Array{q[0], q[1]});
        for (const auto& m : orbit.multipliers) multipliers.push_back(json::Value::Array{m.real(), m.imag()});
        json::Value::Object out;
        out["schema"] = "dynsyslab.cycle-fields/v1";
        out["amplitude"] = drive.amplitude;
        out["period"] = double(period);
        out["orbit"] = points;
        out["multipliers"] = multipliers;
        out["type"] = stability.type;
        out["fields"] = json::Value();
        out["note"] = "the cycle is not attracting: no basin fields";
        if (std::isfinite(stability.crisisExponent)) out["crisis_exponent"] = stability.crisisExponent;
        return out;
    }

    const auto& gx = request.at("grid").at("x").array();
    const auto& gy = request.at("grid").at("y").array();
    if (gx.size() != 3 || gy.size() != 3) throw std::invalid_argument("cycle_fields: grid axes are [lo, hi, n]");
    const auto nx = std::size_t(gx[2].number()), ny = std::size_t(gy[2].number());
    if (nx < 2 || ny < 2 || nx * ny > 1000000) throw std::invalid_argument("cycle_fields: grid size");
    std::vector<std::vector<double>> starts;
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
            starts.push_back({gx[0].number() + (gx[1].number() - gx[0].number()) * double(i) / double(nx - 1),
                              gy[0].number() + (gy[1].number() - gy[0].number()) * double(j) / double(ny - 1)});
    const auto field = c::forcedCycleField(*system, drive, settings, orbit, starts,
                                           std::size_t(request.at("max_periods").number(jobDefault("cycle-fields.max_periods"))),
                                           request.at("capture_radius").number(jobDefault("cycle-fields.capture_radius")));
    json::Value::Array points, index, psi, steps;
    for (const auto& q : orbit.points) points.push_back(json::Value::Array{q[0], q[1]});
    for (std::size_t k = 0; k < starts.size(); ++k) {
        index.emplace_back(double(field.index[k]));
        psi.emplace_back(field.principal[k]);
        steps.emplace_back(field.steps[k]);
    }
    return json::Value::Object{{"schema", "dynsyslab.cycle-fields/v1"},
                               {"amplitude", drive.amplitude},
                               {"period", double(period)},
                               {"orbit", points},
                               {"slow_multiplier", field.slow},
                               {"fast_multiplier", field.fast},
                               {"left_vector", json::Value::Array{field.left[0], field.left[1]}},
                               {"grid", json::Value::Object{{"x", json::Value::Array{gx[0].number(), gx[1].number(), double(nx)}},
                                                            {"y", json::Value::Array{gy[0].number(), gy[1].number(), double(ny)}}}},
                               {"index", index},
                               {"psi", psi},
                               {"capture_periods", steps}};
}

}  // namespace dynsyslab::workflow
