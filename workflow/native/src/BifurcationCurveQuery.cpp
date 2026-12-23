// Analytic query operation "bifurcation_curve": two-parameter continuation of fold (+1), pitchfork (+1 of P as -1 of the
// half-period map G) and flip (-1) curves of forced periodic orbits on the Taylor period map, with tips (extrema of the first
// parameter) located on the curve (core/BifurcationCurves.hpp; Keller 1977; Kuznetsov 2004, sections 10.2-10.3; Govaerts 2000).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"bifurcation_curve",
//  "system":{...,"driver":{...}}, "angle_components":[0], "taylor_order":12, "steps_per_period":24,   (OrbitCensusCommon.hpp)
//  "parameters":{"p0":{"name":"damping_n_m_s","scale":1,"label":"beta"},"p1":{"name":"amplitude","scale":2.25,"label":"gamma"}},
//  "reflection":[-1,-1],                                       (S of the half-period map; default -I)
//  "curves":[{"label":"flip period 1","test":"flip"|"fold"|"pitchfork","map":"P"|"G","iterate":1,
//             "start":{"p0":b,"p1":g,"state":[x,v]}                         (a point near the curve), or
//             "scan":{"p0":b,"p1":[from,to,steps],"state":[x,v],"settle":200} (follow the cycle in p1 at fixed p0 to the first
//                                                                              sign change of the test function),
//             "p0_range":[lo,hi],"p1_range":[lo,hi],"max_points":2000,"initial_step":1e-3,"max_step":0.02,"min_step":1e-7,
//             "both_directions":true,"tolerance":1e-10,"difference_step":1e-6}],
//  "threads":2, "include_states":true,
//  "certify":{"emit":true,"run":false,"validated_steps_per_period":64,"taylor_order":18,"segments":8,"margin":0.02}}
// "pitchfork" is the flip test on G with an odd iterate (a symmetric cycle of P losing its symmetry); "fold" on G is a fold of a
// symmetric cycle. Each curve is evaluated in its own thread (at most 2). Returns dynsyslab.bifurcation-curves/v1: per curve the
// start, each branch's points (p0, p1, the cycle point, trace and determinant of the monodromy), why it stopped, the extrema
// ("p0_max" are the bubble tips of the pendulum atlas), a polyline for plotting and the timing. With "certify", each flip curve
// of P of period 2^(L-1) yields one certify_flip_curves request (FlipCurvesQuery.cpp) per p0-monotone section, shrunk by
// `margin` of its width away from the tips; "run":true evaluates them (expensive: hours per section).
// Numerical evidence, not a certificate (except the optional certify_flip_curves results).
#include "OrbitCensusCommon.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/BifurcationCurves.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow {
json::Value evaluateFlipCurvesQuery(const json::Value& request);  // FlipCurvesQuery.cpp
using namespace census;

namespace {
struct ParameterAxis { std::string name, label; double scale{1}; };
ParameterAxis axis(const json::Value& v, const char* name, const char* label, double scale) {
    if (v.isNull()) return {name, label, scale};
    return {v.at("name").string(name), v.at("label").string(label), v.at("scale").number(scale)};
}
json::Value pointJson(const c::CurvePoint& p, bool states) {
    json::Value::Object o{{"p0", p.p0}, {"p1", p.p1}, {"trace", p.trace}, {"determinant", p.determinant},
                          {"residual", p.residual}, {"arclength", p.arclength}};
    if (states) o["state"] = array(p.x);
    return o;
}
bool isPowerOfTwo(std::size_t k) { return k > 0 && (k & (k - 1)) == 0; }
std::size_t levelOf(std::size_t k) { std::size_t l = 1; while (k > 1) { k >>= 1; ++l; } return l; }

json::Value runCurve(const json::Value& request, const json::Value& spec, const ParameterAxis& a0, const ParameterAxis& a1) {
    const auto t0 = std::chrono::steady_clock::now();
    const ForcedSystem fs = forcedSystem(request);
    c::TaylorFamily family;
    const auto& sys = request.at("system");
    family.configuration.identifier = sys.at("name").string(sys.at("identifier").string());
    family.configuration.preset = sys.at("preset").string();
    for (const auto& p : sys.at("parameters").object()) family.configuration.parameters[p.first] = p.second.number();
    family.driver = fs.driver;
    family.settings = fs.settings;
    family.settings.angles.clear();   // the map is lifted; the windings are fixed by the continuation
    family.p0Name = a0.name; family.p1Name = a1.name; family.p0Scale = a0.scale; family.p1Scale = a1.scale;
    family.reflection = numbers(request.at("reflection"));
    std::string test = spec.at("test").string("flip");
    std::string mapName = spec.at("map").string(test == "pitchfork" ? "G" : "P");
    const std::size_t iterate = count(spec, "iterate", 1, 4096);
    if (iterate < 1) throw std::invalid_argument("bifurcation_curve: iterate must be at least 1");
    if (test == "pitchfork") {
        if (mapName != "G" || iterate % 2 == 0) throw std::invalid_argument("bifurcation_curve: a pitchfork is a flip of G with an odd iterate");
        test = "flip";
    }
    if (mapName == "P") family.periods = iterate;
    else if (mapName == "G") family.halfPeriods = iterate;
    else throw std::invalid_argument("bifurcation_curve: map is P or G");
    const auto map = c::taylorFamilyMap(family);

    c::CurveSettings s;
    s.test = test;
    s.angles = fs.settings.angles;
    s.initialStep = spec.at("initial_step").number(s.initialStep);
    s.maxStep = spec.at("max_step").number(s.maxStep);
    s.minStep = spec.at("min_step").number(s.minStep);
    s.maxPoints = count(spec, "max_points", double(s.maxPoints), 1e6);
    s.tolerance = spec.at("tolerance").number(s.tolerance);
    s.differenceStep = spec.at("difference_step").number(s.differenceStep);
    s.bothDirections = spec.at("both_directions").boolean(true);
    if (!spec.at("p0_range").isNull()) s.p0Range = numbers(spec.at("p0_range"));
    if (!spec.at("p1_range").isNull()) s.p1Range = numbers(spec.at("p1_range"));
    if (iterate % 2 == 0) {   // stop where the cycle collapses onto half its period
        c::TaylorFamily half = family;
        if (mapName == "P") half.periods = iterate / 2; else half.halfPeriods = iterate / 2;
        s.halfMap = c::taylorFamilyMap(half);
    }
    std::size_t evaluations = 0;
    c::CurvePoint start;
    if (!spec.at("start").isNull()) {
        const auto& st = spec.at("start");
        start = c::bifurcationStart(map, s, numbers(st.at("state")), st.at("p0").number(), st.at("p1").number(), &evaluations);
    } else if (!spec.at("scan").isNull()) {
        const auto& sc = spec.at("scan");
        const auto range = numbers(sc.at("p1"));
        if (range.size() != 3) throw std::invalid_argument("bifurcation_curve: scan.p1 is [from, to, steps]");
        start = c::bracketBifurcation(map, s, numbers(sc.at("state")), sc.at("p0").number(), range[0], range[1],
                                      std::size_t(range[2]), count(sc, "settle", 0), &evaluations);
    } else {
        throw std::invalid_argument("bifurcation_curve: each curve needs start or scan");
    }
    const auto res = c::continueBifurcationCurve(map, s, start);
    const bool states = request.at("include_states").boolean(true);

    json::Value::Array branches, polyline, extrema;
    for (const auto& b : res.branches) {
        json::Value::Array pts;
        for (const auto& p : b.points) pts.push_back(pointJson(p, states));
        branches.push_back(json::Value::Object{{"points", pts}, {"stop", b.stop}, {"count", double(b.points.size())}});
    }
    // polyline: the second branch reversed, the start, the first branch
    if (res.branches.size() > 1)
        for (auto it = res.branches[1].points.rbegin(); it != res.branches[1].points.rend(); ++it) polyline.push_back(json::Value::Array{it->p0, it->p1});
    polyline.push_back(json::Value::Array{start.p0, start.p1});
    if (!res.branches.empty()) for (const auto& p : res.branches[0].points) polyline.push_back(json::Value::Array{p.p0, p.p1});
    for (const auto& e : res.extrema) {
        json::Value::Object o{{"kind", e.kind}, {"branch", double(e.branch)}, {"index", double(e.index)}};
        o["point"] = pointJson(e.point, true);
        extrema.push_back(std::move(o));
    }
    json::Value::Object out{{"label", spec.at("label").string(test + " " + mapName + "^" + std::to_string(iterate))},
                            {"test", spec.at("test").string("flip")}, {"map", mapName}, {"iterate", double(iterate)},
                            {"start", pointJson(start, true)}, {"branches", branches}, {"extrema", extrema},
                            {"polyline", polyline}, {"closed", res.closed},
                            {"evaluations", double(res.evaluations + evaluations)}};

    // Certified mode: certify_flip_curves requests on the p0-monotone sections of a flip curve of P of period 2^(L-1).
    const auto& cert = request.at("certify");
    if (!cert.isNull() && test == "flip" && mapName == "P" && isPowerOfTwo(iterate) && a0.name == "damping_n_m_s" &&
        a1.name == "amplitude") {
        std::vector<c::CurvePoint> ordered;
        if (res.branches.size() > 1) for (auto it = res.branches[1].points.rbegin(); it != res.branches[1].points.rend(); ++it) ordered.push_back(*it);
        ordered.push_back(start);
        if (!res.branches.empty()) for (const auto& p : res.branches[0].points) ordered.push_back(p);
        json::Value::Array requests, results;
        std::size_t from = 0;
        const double margin = cert.at("margin").number(jobDefault("bifurcation-curve.margin"));
        for (std::size_t i = 1; i <= ordered.size(); ++i) {
            const bool cut = i == ordered.size() || (i + 1 < ordered.size() &&
                ((ordered[i].p0 - ordered[i - 1].p0) > 0) != ((ordered[i + 1].p0 - ordered[i].p0) > 0));
            if (!cut) continue;
            const std::size_t to = std::min(i, ordered.size() - 1);
            if (to <= from + 2) { from = to; continue; }
            double lo = std::min(ordered[from].p0, ordered[to].p0), hi = std::max(ordered[from].p0, ordered[to].p0);
            const double w = hi - lo;
            lo += margin * w; hi -= margin * w;
            const auto& mid = ordered[(from + to) / 2];
            json::Value::Object r{{"schema", "dynsyslab.analytic-query/v1"}, {"operation", "certify_flip_curves"}};
            json::Value system = request.at("system");
            system.at("parameters").at("damping_n_m_s") = json::Value(mid.p0 * a0.scale);
            system.at("driver").at("amplitude") = json::Value(mid.p1 * a1.scale * 0.995);
            r["system"] = system;
            r["initial_state"] = array(mid.x);
            r["angle_components"] = request.at("angle_components");
            r["steps_per_period"] = 256.0;
            r["amplitude_range"] = json::Value::Array{mid.p1 * a1.scale * 0.995, mid.p1 * a1.scale * 1.005};
            r["initial_step"] = 1e-4 * mid.p1 * a1.scale;
            r["settle_periods"] = 2000.0;
            r["omega"] = 1.0;
            r["levels"] = json::Value::Array{double(levelOf(iterate))};
            r["damping_range"] = json::Value::Array{lo * a0.scale, hi * a0.scale};
            r["initial_width"] = std::max(1e-6, 0.01 * w * a0.scale);
            r["minimum_width"] = 1e-7;
            r["max_boxes"] = 4000.0;
            r["validated_steps_per_period"] = cert.at("validated_steps_per_period").number(jobDefault("bifurcation-curve.validated_steps_per_period"));
            r["taylor_order"] = cert.at("taylor_order").number(jobDefault("bifurcation-curve.taylor_order"));
            r["segments"] = cert.at("segments").number(jobDefault("bifurcation-curve.segments"));
            r["normal_form"] = true;
            r["threads"] = 1.0;
            requests.push_back(r);
            if (cert.at("run").boolean(false)) {
                try { results.push_back(evaluateFlipCurvesQuery(json::Value(r))); }
                catch (const std::exception& e) { results.push_back(json::Value::Object{{"error", std::string(e.what())}}); }
            }
            from = to;
        }
        out["certify_requests"] = requests;
        if (cert.at("run").boolean(false)) out["certified"] = results;
    }
    out["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return out;
}
}  // namespace

json::Value evaluateBifurcationCurveQuery(const json::Value& request) {
    const auto& params = request.at("parameters");
    const ParameterAxis a0 = axis(params.isNull() ? json::Value{} : params.at("p0"), "damping_n_m_s", "beta", 1.0);
    const ParameterAxis a1 = axis(params.isNull() ? json::Value{} : params.at("p1"), "amplitude", "gamma", 1.0);
    const auto& specs = request.at("curves").array();
    if (specs.empty()) throw std::invalid_argument("bifurcation_curve: curves is empty");
    std::vector<json::Value> results(specs.size());
    std::atomic<std::size_t> next{0};
    auto worker = [&]() {
        for (std::size_t i; (i = next++) < specs.size();) {
            try { results[i] = runCurve(request, specs[i], a0, a1); }
            catch (const std::exception& e) {
                results[i] = json::Value::Object{{"label", specs[i].at("label").string("")}, {"error", std::string(e.what())}};
            }
        }
    };
    const std::size_t nThreads = std::min<std::size_t>({threads(request), 2, specs.size()});
    std::vector<std::thread> pool;
    for (std::size_t t = 1; t < nThreads; ++t) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();
    json::Value::Array curves;
    for (auto& r : results) curves.push_back(std::move(r));
    return json::Value::Object{{"schema", "dynsyslab.bifurcation-curves/v1"},
                               {"parameters", json::Value::Object{{"p0", json::Value::Object{{"name", a0.name}, {"label", a0.label}, {"scale", a0.scale}}},
                                                                  {"p1", json::Value::Object{{"name", a1.name}, {"label", a1.label}, {"scale", a1.scale}}}}},
                               {"curves", curves},
                               {"note", "numerical continuation on the Taylor period map; not a certificate"}};
}

}  // namespace dynsyslab::workflow
