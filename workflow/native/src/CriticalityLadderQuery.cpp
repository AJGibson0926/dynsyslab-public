// Analytic query operation "criticality_ladder": the fixed points g_z of renormalization in the class of maps
// Phi(x^z) (z = 2, 4, 6), their certified constants and unstable spectrum, the float heteroclinic connections
// g_6 -> g_4 -> g_2, and the crossover cascades of the quartic families (core/criticality/CriticalityLadder.hpp;
// docs/architecture/CRITICALITY_LADDER.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"criticality_ladder","task":"fixed_point","z":4}
//   optional "terms", "c", "rho", "count_radius" (default: the settings of defaultSettings(z))
// {"task":"connection","source":4,"target":2,"t":1e-3,"levels":20}
// {"task":"quartic","eps":1e-3,"levels":10}      the 1-D family mu - eps x^2 - x^4
// {"task":"planar","eps":0,"b":1e-5,"levels":10}  the Henon-like family (mu - eps x^2 - x^4 - b y, x)
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/criticality/CriticalityLadder.hpp>

#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace {
namespace cr = core::criticality;
json::Value enclosure(const core::Enclosure& e) { return json::Value::Object{{"lo", e.lo}, {"hi", e.hi}, {"text", e.text}}; }

json::Value fixedPoint(const json::Value& request) {
    const int z = int(request.at("z").number(jobDefault("criticality-ladder.z")));
    cr::LadderSettings s = cr::defaultSettings(z);
    s.terms = std::size_t(request.at("terms").number(double(s.terms)));
    s.c = request.at("c").number(s.c);
    s.rho = request.at("rho").number(s.rho);
    s.countRadius = request.at("count_radius").number(s.countRadius);
    const auto g = cr::certifyCriticalFixedPoint(z, s);
    json::Value::Array low, coordinate, discs;
    for (const auto& e : g.lowOrder) low.push_back(enclosure(e));
    for (const auto& e : g.coordinate) coordinate.push_back(enclosure(e));
    for (const auto& d : g.count.discs) discs.push_back(json::Value::Object{{"centre", d.centre}, {"radius", d.radius}});
    return json::Value::Object{
        {"schema", "dynsyslab.criticality-fixed-point/v1"}, {"z", double(z)}, {"terms", double(s.terms)}, {"c", s.c}, {"rho", s.rho},
        {"radius", g.radius}, {"Y", g.Y}, {"Z", g.Z}, {"alpha", enclosure(g.alpha)}, {"delta", enclosure(g.delta)},
        {"leading", enclosure(g.leading)}, {"derivative_at_one", enclosure(g.derivativeAtOne)}, {"alpha_power", enclosure(g.alphaPower)},
        {"low_order_multipliers", low}, {"coordinate_multipliers", coordinate},
        {"count", json::Value::Object{{"proved", g.count.proved}, {"rho", g.count.rho}, {"discs", discs},
                                      {"stable_block_norm", g.count.stableNorm}, {"note", g.count.note}}},
        {"seconds", g.seconds}};
}

json::Value connection(const json::Value& request) {
    const auto r = cr::shootConnection(int(request.at("source").number(jobDefault("criticality-ladder.source"))), int(request.at("target").number(jobDefault("criticality-ladder.target"))),
                                       request.at("t").number(jobDefault("criticality-ladder.t")), int(request.at("levels").number(jobDefault("criticality-ladder.levels"))), cr::LadderSettings{});
    json::Value::Array steps;
    for (const auto& st : r.steps)
        steps.push_back(json::Value::Object{{"level", double(st.level)}, {"a2", st.a2}, {"a4", st.a4}, {"alpha", st.alpha},
                                            {"multiplier", st.multiplier}, {"distance_source", st.distanceSource},
                                            {"distance_target", st.distanceTarget}, {"correction", st.correction}, {"ratio", st.ratio}});
    return json::Value::Object{{"schema", "dynsyslab.criticality-connection/v1"}, {"source", double(r.source)}, {"target", double(r.target)},
                               {"lambda", r.lambda}, {"delta_source", r.deltaSource}, {"delta_target", r.deltaTarget}, {"theta", r.theta},
                               {"t", r.start}, {"shift", r.shift}, {"steps", steps}, {"note", r.note}, {"rigour", "float (double-double)"}};
}

json::Value cascade(const json::Value& request, bool planar) {
    const double eps = request.at("eps").number(0);
    const int levels = int(request.at("levels").number(jobDefault("criticality-ladder.levels_2")));
    const auto c = planar ? cr::planarQuarticCascade(eps, request.at("b").number(jobDefault("criticality-ladder.b")), levels) : cr::quarticCascade(eps, levels);
    json::Value::Array mu, ratio;
    for (double x : c.mu) mu.push_back(x);
    for (double x : c.ratio) ratio.push_back(x);
    return json::Value::Object{{"schema", "dynsyslab.criticality-cascade/v1"}, {"family", planar ? "planar" : "quartic"}, {"eps", eps},
                               {"b", c.b}, {"mu", mu}, {"ratio", ratio}, {"mu_infinity", c.muInfinity}};
}
}  // namespace

json::Value evaluateCriticalityLadderQuery(const json::Value& request) {
    const std::string task = request.at("task").string();
    if (task == "fixed_point") return fixedPoint(request);
    if (task == "connection") return connection(request);
    if (task == "quartic") return cascade(request, false);
    if (task == "planar") return cascade(request, true);
    throw std::invalid_argument("criticality_ladder: task is fixed_point, connection, quartic or planar");
}

}  // namespace dynsyslab::workflow
