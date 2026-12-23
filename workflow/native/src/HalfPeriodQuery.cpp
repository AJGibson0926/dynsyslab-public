// Analytic query operation "half_period_map": the half-period map Q = S phi_{0 -> T/2} of a driven system with the
// symmetry x(t) -> S x(t + T/2), Q o Q = P (core/HalfPeriodMap.hpp; Swift & Wiesenfeld 1984, Phys. Rev. Lett. 52:705).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"half_period_map",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//  "angle_components":[0], "steps_per_period":256, "reflection":[-1,-1],
//  "points":[[x...], ...],                                 // optional: Q(x), Q(Q(x)), P(x) and |Q(Q(x)) - P(x)| per point
//  "orbit":{"guess":[...], "half_periods":p},              // optional: Newton on Q^p(x) = x, with the multipliers of DQ^p
//  "iterate":{"start":[...], "settle":N, "count":M}}       // optional: M states of the Q-orbit after N steps
// Returns dynsyslab.half-period-map/v1 with the sections asked for. A symmetric orbit of P is a fixed point of an odd power
// of Q; an asymmetric one and its mirror twin Q(orbit) are exchanged by Q. Numerical evidence, not a certificate.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/HalfPeriodMap.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (const double x : v) a.emplace_back(x);
    return a;
}
std::vector<double> vectorOf(const json::Value& v) {
    std::vector<double> out;
    if (v.isNull()) return out;
    for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}
}  // namespace

json::Value evaluateHalfPeriodMapQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    // As in cycle_fields: the driver is applied by the map in model time; the system itself is built undriven.
    const c::SinusoidalDriver drive{driver.at("amplitude").number(), driver.at("frequency_hz").number(),
                                    driver.at("phase_radians").number(0)};
    const auto system = c::createSystem(config);
    const std::size_t n = system->descriptor().stateDimension;

    c::HalfPeriodSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("half-period.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    settings.reflection = vectorOf(request.at("reflection"));
    // Q needs the field's symmetry S f(x, u) = f(S x, -u), which a constant term such as the pendulum's bias torque breaks:
    // check it at a few states rather than return a map that does not square to P.
    if (settings.reflection.size() == n)
        for (const double u : {0.0, 0.7}) for (int k = 1; k <= 3; ++k) {
            std::vector<double> x(n), sx(n), f(n), g(n);
            for (std::size_t i = 0; i < n; ++i) { x[i] = 0.1 * k + 0.13 * double(i + 1); sx[i] = settings.reflection[i] * x[i]; }
            system->rhsWithInput(0.0, x.data(), u, f.data());
            system->rhsWithInput(0.0, sx.data(), -u, g.data());
            for (std::size_t i = 0; i < n; ++i)
                if (!(std::abs(settings.reflection[i] * f[i] - g[i]) <= 1e-9 * (1 + std::abs(f[i]))))
                    throw std::invalid_argument("half_period_map: the field is not symmetric under the reflection (S f(x, u) != f(S x, -u))");
        }

    json::Value::Object out{{"schema", "dynsyslab.half-period-map/v1"},
                            {"system", system->descriptor().identifier},
                            {"amplitude", drive.amplitude},
                            {"steps_per_period", double(settings.stepsPerPeriod)},
                            {"note", "numerical integration, not a certificate"}};
    if (!request.at("points").isNull()) {
        json::Value::Array rows;
        for (const auto& p : request.at("points").array()) {
            const auto x = vectorOf(p);
            if (x.size() != n) throw std::invalid_argument("half_period_map: point dimension");
            const auto q = c::halfPeriodMap(*system, drive, settings, x);
            const auto qq = c::halfPeriodMap(*system, drive, settings, q);
            c::StroboscopicSettings strobe;
            strobe.stepsPerPeriod = settings.stepsPerPeriod;
            strobe.angles = settings.angles;
            const auto px = c::stroboscopicMap(*system, drive, strobe, x);
            rows.push_back(json::Value::Object{{"state", numbers(x)}, {"q", numbers(q)}, {"qq", numbers(qq)},
                                               {"p", numbers(px)},
                                               {"defect", c::halfPeriodDefect(*system, drive, settings, x)}});
        }
        out["points"] = rows;
    }
    if (!request.at("orbit").isNull()) {
        const auto& o = request.at("orbit");
        const auto p = std::size_t(o.at("half_periods").number(1));
        const auto orbit = c::halfPeriodOrbit(*system, drive, settings, vectorOf(o.at("guess")), p,
                                              o.at("tolerance").number(jobDefault("half-period.tolerance")));
        json::Value::Array points, multipliers;
        for (const auto& q : orbit.points) points.push_back(numbers(q));
        for (const auto& m : orbit.multipliers) multipliers.push_back(json::Value::Array{m.real(), m.imag()});
        out["orbit"] = json::Value::Object{{"half_periods", double(p)},
                                           {"points", points},
                                           {"multipliers", multipliers},
                                           {"monodromy", numbers(orbit.monodromy)},
                                           {"residual", orbit.residual},
                                           {"symmetric_orbit_of_P", p % 2 == 1},
                                           {"newton_iterations", double(orbit.iterations)}};
    }
    if (!request.at("iterate").isNull()) {
        const auto& it = request.at("iterate");
        const auto count = std::size_t(it.at("count").number(jobDefault("half-period.count")));
        if (count > 2000000) throw std::invalid_argument("half_period_map: iterate count at most 2000000");
        const auto start = vectorOf(it.at("start"));
        if (start.size() != n) throw std::invalid_argument("half_period_map: start dimension");
        const auto states = c::halfPeriodIterates(*system, drive, settings, start, std::size_t(it.at("settle").number(0)), count);
        json::Value::Array flat;   // row-major (step, component)
        for (const auto& s : states) for (const double v : s) flat.emplace_back(v);
        out["iterate"] = json::Value::Object{{"dimension", double(n)}, {"count", double(count)}, {"states", flat}};
    }
    return out;
}

}  // namespace dynsyslab::workflow
