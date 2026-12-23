// Analytic query operation "bubble_twist": proof that the period of the undamped bubble grows with its energy (core/BubbleTwist.hpp;
// docs/architecture/BUBBLE_TWIST.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"bubble_twist","kappa":"4/3","c":"1450/9767"}
// kappa: polytropic exponent; c = 2 sigma / (R0 p) with p the ambient pressure less the vapour pressure. Either c, or
// "surface_tension", "radius" and "pressure" in SI units. A text ("4/3", "0.0725") stands for that rational number; a JSON number
// for the double it is stored as. Optional: "centre", "reach", "boxes", "threads".
#include <dynsyslab/core/BubbleTwist.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include "JobDefaults.hpp"

#include <chrono>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
using numerics::Interval;
Interval quantity(const json::Value& request, const char* name) {
    const auto& value = request.at(name);
    if (std::holds_alternative<std::string>(value.storage())) return core::rationalInterval(value.string());
    if (std::holds_alternative<double>(value.storage())) return Interval(value.number());
    throw std::invalid_argument(std::string("bubble_twist needs ") + name + ", a number or a fraction such as \"4/3\"");
}
json::Value pair(Interval x) { return json::Value::Array{x.lo, x.hi}; }
}  // namespace

json::Value evaluateBubbleTwistQuery(const json::Value& request) {
    const auto kappa = quantity(request, "kappa");
    const auto c = request.at("c").isNull()
        ? Interval(2) * quantity(request, "surface_tension") / (quantity(request, "radius") * quantity(request, "pressure"))
        : quantity(request, "c");
    core::BubbleTwistSettings settings;
    settings.centre = request.at("centre").number(jobDefault("bubble-twist.centre"));
    settings.reach = request.at("reach").number(jobDefault("bubble-twist.reach"));
    const double boxes = request.at("boxes").number(jobDefault("bubble-twist.boxes")), threads = request.at("threads").number(0);
    if (!(boxes >= 1 && boxes <= 1e7) || !(threads >= 0 && threads <= 256)) throw std::invalid_argument("bubble_twist: boxes or threads out of range");
    settings.boxes = std::size_t(boxes);
    settings.threads = std::size_t(threads);
    const auto start = std::chrono::steady_clock::now();
    const auto r = core::certifyBubbleTwist(kappa, c, settings);
    json::Value::Object out{{"schema", "dynsyslab.bubble-twist/v1"}, {"proved", r.proved},
        {"statement", "the period of the undamped bubble increases with its energy, for every kappa and c in the intervals given"},
        {"kappa", pair(kappa)}, {"c", pair(c)},
        {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()}};
    if (!r.proved) { out["failure"] = r.failure; return out; }
    out["centre"] = json::Value::Object{{"half_width", settings.centre}, {"margin", r.centreMargin}, {"energy_covered", r.centreEnergy}};
    out["middle"] = json::Value::Object{{"radii", json::Value::Array{r.middleFrom, settings.reach}}, {"boxes", double(r.middleBoxes)}, {"margin", r.middleMargin}};
    out["tail"] = json::Value::Object{{"partner_below", r.tailPartner}, {"left", r.tailLeft}, {"right", r.tailRight}};
    return out;
}
}  // namespace dynsyslab::workflow
