// Analytic query operations of one-dimensional maps (core/IntervalMaps.hpp, core/IntervalErgodicTheory.hpp;
// docs/architecture/ERGODIC_THEORY.md):
//
// "interval_map_orbit": an orbit, its cobweb, the running Birkhoff average and the Lyapunov exponent, and a recurrence plot.
// {"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_orbit",
//  "map":{"name":"logistic_map","parameters":{"r":3.9}}, "start":0.2, "transient":0, "count":2000,
//  "cobweb_steps":60, "recurrence":{"size":600, "epsilon":0 (0: 2 % of the domain), "min_line":2, "cells":300}}
// -> dynsyslab.interval-map-orbit/v1
//
// "interval_map_diagram": the orbit (bifurcation) diagram over one parameter, with the Lyapunov exponent, the topological
// entropy (kneading series for unimodal maps, lap counting otherwise) and, for circle maps, the rotation number per column.
// {"operation":"interval_map_diagram", "map":{...}, "parameter":"r", "first":2.8, "last":4, "points":600,
//  "start":0.2, "transient":1000, "samples":200, "lyapunov_iterates":4000, "lap_iterates":24, "entropy":true}
// -> dynsyslab.interval-map-diagram/v1
#include "IntervalMapQueryCommon.hpp"

#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <algorithm>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using namespace detail;

namespace {
const json::Value kReferences = json::Value(json::Value::Array{
    "Birkhoff 1931, Proc. Natl. Acad. Sci. 17:656", "Eckmann, Kamphorst & Ruelle 1987, Europhys. Lett. 4:973",
    "Marwan, Romano, Thiel & Kurths 2007, Phys. Rep. 438:237", "Milnor & Thurston 1988, Lecture Notes in Math. 1342:465",
    "Misiurewicz & Szlenk 1980, Studia Math. 67:45", "Arnold 1961, Izv. Akad. Nauk SSSR Ser. Mat. 25:21"});
}  // namespace

json::Value evaluateIntervalMapOrbitQuery(const json::Value& request) {
    const std::string op = "interval_map_orbit";
    const auto map = intervalMapFrom(request, op);
    const double start = startFrom(request, map);
    const auto transient = countFrom(request, "transient", 0, 1e8);
    const auto count = std::max<std::size_t>(2, countFrom(request, "count", 2000, 2e6));
    const auto points = c::intervalMapPoints(map, start, transient, count);
    std::vector<double> orbit;
    orbit.reserve(points.size());
    for (const auto& p : points) orbit.push_back(p.x);
    const auto steps = std::min(countFrom(request, "cobweb_steps", 60, 5000), count - 1);
    // The cobweb: (x0, x0) -> (x0, x1) -> (x1, x1) -> (x1, x2) ...
    std::vector<double> cx{orbit[0]}, cy{orbit[0]};
    for (std::size_t n = 0; n < steps; ++n) {
        cx.push_back(orbit[n]); cy.push_back(orbit[n + 1]);
        cx.push_back(orbit[n + 1]); cy.push_back(orbit[n + 1]);
    }
    const auto& rec = request.at("recurrence");
    const double span = map.upper() - map.lower();
    double epsilon = rec.at("epsilon").number(0.0);
    if (!(epsilon > 0)) epsilon = 0.02 * span;
    const auto plot = c::recurrencePlot(orbit, std::min<std::size_t>(countFrom(rec, "size", 600, 5000), orbit.size()), epsilon,
                                        std::max<std::size_t>(2, countFrom(rec, "min_line", 2, 1000)), countFrom(rec, "cells", 300, 600));
    const auto lyapunov = c::lyapunovExponent(map, points);
    json::Value::Object out{
        {"schema", "dynsyslab.interval-map-orbit/v1"}, {"map", mapDescription(map)}, {"graph", mapGraph(map)},
        {"start", start}, {"transient", double(transient)}, {"orbit", numberArray(orbit)},
        {"cobweb", json::Value(json::Value::Object{{"x", numberArray(cx)}, {"y", numberArray(cy)}})},
        {"birkhoff", birkhoffJson(c::birkhoffAverage(orbit))},
        {"lyapunov", birkhoffJson(lyapunov)},
        {"recurrence", json::Value(json::Value::Object{
            {"size", double(plot.size)}, {"cells", double(plot.cells)}, {"epsilon", plot.epsilon},
            {"image", numberArray(plot.image)}, {"recurrence_rate", plot.recurrenceRate}, {"determinism", plot.determinism},
            {"mean_diagonal", plot.meanDiagonal}, {"longest_diagonal", plot.longestDiagonal},
            {"diagonal_entropy", plot.diagonalEntropy}})},
        {"references", kReferences}};
    if (map.circle() && map.identifier() == "circle_map")
        out["rotation_number"] = c::rotationNumber(map, start, transient, count);
    return json::Value(std::move(out));
}

json::Value evaluateIntervalMapDiagramQuery(const json::Value& request) {
    const std::string op = "interval_map_diagram";
    const auto base = intervalMapFrom(request, op);
    const auto& descriptor = c::intervalMapDescriptor(base.identifier());
    std::string parameter = request.at("parameter").string(descriptor.parameters.empty() ? "" : descriptor.parameters.front().name);
    const auto found = std::find_if(descriptor.parameters.begin(), descriptor.parameters.end(),
                                    [&](const auto& p) { return p.name == parameter; });
    if (found == descriptor.parameters.end()) throw std::invalid_argument(op + ": " + base.identifier() + " has no parameter " + parameter);
    const double first = request.at("first").number(found->minimum), last = request.at("last").number(found->maximum);
    const auto columns = std::max<std::size_t>(2, countFrom(request, "points", 600, 20000));
    const auto transient = countFrom(request, "transient", 1000, 1e7);
    const auto samples = std::max<std::size_t>(1, countFrom(request, "samples", 200, 5000));
    const auto lyapunovIterates = countFrom(request, "lyapunov_iterates", 4000, 1e7);
    const auto lapIterates = countFrom(request, "lap_iterates", 24, 60);
    const bool entropy = request.at("entropy").boolean(true);
    const double start = startFrom(request, base);
    json::Value::Array orbits;
    std::vector<double> values, lyapunov, exactLyapunov, topological, exactEntropy, rotation;
    json::Value::Array itineraries;
    std::string method;
    for (std::size_t i = 0; i < columns; ++i) {
        const double value = first + (last - first) * double(i) / double(columns - 1);
        const auto map = intervalMapFrom(request, op, parameter, std::clamp(value, found->minimum, found->maximum));
        values.push_back(value);
        const auto points = c::intervalMapPoints(map, start, transient, std::max(samples, lyapunovIterates));
        std::vector<double> column;
        for (std::size_t n = 0; n < samples; ++n) column.push_back(points[n].x);
        orbits.push_back(numberArray(column));
        lyapunov.push_back(c::lyapunovExponent(map, points).mean);
        const auto facts = map.facts();
        exactLyapunov.push_back(facts.lyapunov.value_or(NAN));
        exactEntropy.push_back(facts.topologicalEntropy.value_or(NAN));
        if (entropy) {
            if (map.turningPoint()) {
                const auto k = c::kneading(map);
                topological.push_back(k.entropy);
                itineraries.emplace_back(k.itinerary.substr(0, 32));
                method = "kneading";
            } else if (map.finitelyManyLaps()) {
                topological.push_back(c::lapCounts(map, lapIterates, 20000).entropy);
                method = "laps";
            } else topological.push_back(NAN);
        }
        if (map.identifier() == "circle_map") rotation.push_back(c::rotationNumber(map, start, transient, lyapunovIterates));
    }
    json::Value::Object out{
        {"schema", "dynsyslab.interval-map-diagram/v1"}, {"map", mapDescription(base)}, {"parameter", parameter},
        {"parameter_description", found->description}, {"values", numberArray(values)}, {"orbits", json::Value(std::move(orbits))},
        {"start", start}, {"transient", double(transient)}, {"samples", double(samples)},
        {"lyapunov", numberArray(lyapunov)}, {"exact_lyapunov", numberArray(exactLyapunov)},
        {"exact_entropy", numberArray(exactEntropy)}, {"references", kReferences}};
    if (entropy) {
        out["topological_entropy"] = numberArray(topological);
        out["entropy_method"] = method;
        if (!itineraries.empty()) out["kneading"] = json::Value(std::move(itineraries));
    }
    if (!rotation.empty()) out["rotation_number"] = numberArray(rotation);
    return json::Value(std::move(out));
}

}  // namespace dynsyslab::workflow
