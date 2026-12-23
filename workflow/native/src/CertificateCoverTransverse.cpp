// "certificate_cover" with "cover":"transverse": the slab cover that proves the chart (pi o F, pi) a biholomorphism onto
// D x D and bounds the Jacobian e(F) (docs/architecture/CERTIFICATE_COVER.md; FORWARD_CHART_CERTIFICATE.md, "The transverse
// certificate"). Port of research/pendulum-atlas/drivers/cert5/t05/trans.py and runs/famcert/{trans_f,trans_summary_f}.py.
// Argument principle per slice (Ahlfors 1979); Jacobian by the chain rule in the Henon-like chart (de Carvalho, Lyubich &
// Martens 2005); Liouville for det DP^N. Pieces are validated slab enclosures (Lohner 1987; Makino & Berz 2003).
//
// {"operation":"certificate_cover","cover":"transverse","target":"point"|"family","chart":{..as line..},
//  "layout":{"dy":0.5,"ny":[-3,3],"my":[0,1],"dx":0.8,"xr":[-3,3],"xi":[-2,3],"ds":1.0,"s_re":[..],"s_im":[..],
//            "split":[[iy,jy],..],"S":[[..],..],"h1":0.6,"h2":0.6,"m":2,"k":8,"degree":12,"param_degree":1},
//  "normalization":{..} (point) | {"c":model,"v":model,"h":[..]} (family),
//  "retry":{"degree":12,"param_degree":2},"winding_retry_k":2,"e_threshold":1.27e-9,"store":"DIR","threads":1,
//  "only_y":["0_0",..]}
#include "CertificateCoverSupport.hpp"
#include "JobDefaults.hpp"

#include <chrono>
#include <cmath>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using namespace cover;

namespace {
c::TransverseLayout transverseLayout(const json::Value& l) {
    c::TransverseLayout t;
    const auto range = [&](const char* key, int& a, int& b) {
        if (!l.at(key).isNull()) { a = int(l.at(key).array().at(0).number()); b = int(l.at(key).array().at(1).number()); }
    };
    t.dy = l.at("dy").number(jobDefault("certificate-cover-transverse.dy")); t.dx = l.at("dx").number(jobDefault("certificate-cover-transverse.dx")); t.ds = l.at("ds").number(1.0);
    t.h1 = l.at("h1").number(jobDefault("certificate-cover-transverse.h1")); t.h2 = l.at("h2").number(jobDefault("certificate-cover-transverse.h2"));
    range("ny", t.nyLow, t.nyHigh); range("my", t.myLow, t.myHigh); range("xr", t.xrLow, t.xrHigh); range("xi", t.xiLow, t.xiHigh);
    if (!l.at("split").isNull()) for (const auto& s : l.at("split").array()) t.split.push_back({int(s.array().at(0).number()), int(s.array().at(1).number())});
    if (!l.at("s_re").isNull()) for (const auto& s : l.at("s_re").array()) t.sRe.push_back(s.number());
    if (!l.at("s_im").isNull()) for (const auto& s : l.at("s_im").array()) t.sIm.push_back(s.number());
    return t;
}
json::Value z(std::complex<double> v) { return json::Value::Array{v.real(), v.imag()}; }
}  // namespace

json::Value evaluateTransverseCover(const json::Value& q) {
    const auto t0 = std::chrono::steady_clock::now();
    const bool family = q.at("target").string("family") == "family";
    const auto& l = q.at("layout");
    const c::TransverseLayout t = transverseLayout(l);
    Store store(q.at("store").string());
    Progress progress(q.at("progress").string(), q.at("store").string());
    const int threads = std::max(1, int(q.at("threads").number(1)));
    const int m = int(l.at("m").number(jobDefault("certificate-cover-transverse.m"))), k = int(l.at("k").number(jobDefault("certificate-cover-transverse.k")));
    std::set<std::string> only;
    if (!q.at("only_y").isNull()) for (const auto& y : q.at("only_y").array()) only.insert(y.string());
    const auto base = [&](int degree, int paramDegree) {
        json::Value::Object b = q.at("chart").object();
        b["schema"] = "dynsyslab.analytic-query/v1"; b["operation"] = "forward_chart"; b["mode"] = "slab";
        b["degree"] = double(degree);
        if (family) { b["family_normalization"] = q.at("normalization"); b["param_degree"] = double(paramDegree); }
        else { b["normalization"] = q.at("normalization"); b["param_degree"] = 0.0; }
        return b;
    };
    const int degree = int(l.at("degree").number(jobDefault("certificate-cover-transverse.degree"))), paramDegree = int(l.at("param_degree").number(1));
    const int retryDegree = int(q.at("retry").at("degree").number(degree)), retryParam = int(q.at("retry").at("param_degree").number(paramDegree + 1));
    struct P { c::YSquare y; c::XiSquare x; std::string name; bool retried{false}; int edgePoints; json::Value result; };
    std::vector<P> ps;
    const auto ys = c::layoutYSquares(t);
    for (const auto& y : ys) {
        if (!only.empty() && !only.count(y.key)) continue;
        for (const auto& x : c::layoutXiSquares(t))
            ps.push_back({y, x, "p_" + y.key + "_" + std::to_string(x.ix) + "_" + std::to_string(x.jx), false, k, {}});
    }
    const auto pQuery = [&](const P& p) {
        json::Value::Object b = base(p.retried ? retryDegree : degree, p.retried ? retryParam : paramDegree);
        b["chart"] = json::Value::Object{{"yc", z(p.y.center)}, {"xc", z(p.x.center)}, {"ry", p.y.side / 2 / t.h1}, {"rx", t.dx / 2 / t.h2}, {"S", l.at("S")}};
        b["cell"] = json::Value::Object{{"h1", t.h1}, {"h2", t.h2}, {"m", double(m)}, {"rho", 1.5}, {"rho_x", 1.5}};
        if (!p.x.edges.empty()) {
            json::Value::Array es;
            for (const auto& e : p.x.edges) es.push_back(json::Value::Object{{"a", z(e.a)}, {"b", z(e.b)}, {"k", double(p.edgePoints)}});
            b["edges"] = es;
        }
        return json::Value(b);
    };
    const auto fileName = [](const P& p) { return p.name + (p.retried ? ".retry" : "") + (p.edgePoints != 8 ? ".k" + std::to_string(p.edgePoints) : ""); };
    const auto run = [&](const std::vector<std::size_t>& which) {
        std::vector<Task> tasks;
        for (std::size_t i : which) tasks.push_back({fileName(ps[i]), pQuery(ps[i])});
        const auto r = runTasks(tasks, store, "slab", threads, &progress);
        for (std::size_t j = 0; j < which.size(); ++j) ps[which[j]].result = r[j];
    };
    std::vector<std::size_t> all;
    for (std::size_t i = 0; i < ps.size(); ++i) all.push_back(i);
    run(all);
    // rule 1: a failed piece (error, no slope bound, an edge image inside closure(D)) is enclosed again with the retry degrees
    json::Value::Array actions;
    std::vector<std::size_t> again;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const auto r = parseSlab(ps[i].result);
        bool bad = !r.error.empty() || (r.relevant > 0 && !(r.hYInf * r.slopeInf > 0));
        for (const auto& e : r.edges) bad = bad || !(e.outsideMargin > 0);
        if (bad) { ps[i].retried = true; again.push_back(i); actions.push_back(json::Value::Object{{"piece", ps[i].name}, {"action", "retry"}}); }
    }
    if (!again.empty()) run(again);
    // rule 2: a Y-square whose winding is not proved 1 has its boundary pieces enclosed again with fewer points per edge
    // (the error is summed over the points)
    const int retryK = int(q.at("winding_retry_k").number(jobDefault("certificate-cover-transverse.winding_retry_k")));
    std::map<std::string, std::pair<double, double>> wind;
    for (const auto& p : ps) {
        const auto r = parseSlab(p.result);
        for (const auto& e : r.edges) { wind[p.y.key].first += e.argChange; wind[p.y.key].second += e.argError; }
    }
    again.clear();
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const auto& w = wind[ps[i].y.key];
        const double wn = w.first / (2 * 3.14159265358979323846), we = w.second / (2 * 3.14159265358979323846);
        if (!(std::abs(wn - 1) + we < 1) && !ps[i].x.edges.empty() && retryK != k) {
            ps[i].edgePoints = retryK; again.push_back(i);
            actions.push_back(json::Value::Object{{"piece", ps[i].name}, {"action", "edge_points " + std::to_string(retryK)}});
        }
    }
    if (!again.empty()) run(again);
    // q-pieces: straight pieces over the images F(p): every (unsplit) Y-square times the s-squares
    std::vector<Task> qt;
    std::vector<std::string> qkeys;
    std::set<std::string> parents;
    for (const auto& y : ys) {
        if (!only.empty() && !only.count(y.key)) continue;
        const int iy = int(std::lround(y.parent.real() / t.dy)), jy = int(std::lround(y.parent.imag() / t.dy - 0.5));
        const std::string pk = std::to_string(iy) + "_" + std::to_string(jy);
        if (!parents.insert(pk).second) continue;
        for (std::size_t a = 0; a < t.sRe.size(); ++a)
            for (std::size_t b = 0; b < t.sIm.size(); ++b) {
                json::Value::Object body = base(degree, paramDegree);
                body["chart"] = json::Value::Object{{"yc", z(y.parent)}, {"xc", json::Value::Array{t.sRe[a], t.sIm[b]}}, {"ry", t.dy / 2 / t.h1},
                                                    {"rx", t.ds / 2 / t.h2}, {"S", json::Value::Array{json::Value::Array{0.0}, json::Value::Array{1.0}}}};
                body["cell"] = json::Value::Object{{"h1", t.h1}, {"h2", t.h2}, {"m", double(m)}, {"rho", 1e6}, {"rho_x", -1.0}};
                const std::string key = pk + "_" + std::to_string(a) + "_" + std::to_string(b);
                qt.push_back({"q_" + key, json::Value(body)}); qkeys.push_back(key);
            }
    }
    const auto qr = runTasks(qt, store, "slab", threads, &progress);
    std::vector<c::SlabRecord> pRec, qRec;
    for (const auto& p : ps) { auto r = parseSlab(p.result); r.y = p.y.key; r.ix = p.x.ix; r.jx = p.x.jx; pRec.push_back(r); }
    for (std::size_t i = 0; i < qr.size(); ++i) { auto r = parseSlab(qr[i]); r.y = qkeys[i]; qRec.push_back(r); }
    auto v = c::combineTransverse(t, pRec, qRec, q.at("e_threshold").number(0));
    if (!only.empty()) {   // missing Y-squares of a partial run are expected: drop those failures, and say so
        std::vector<std::string> kept;
        for (const auto& f : v.failures) {
            bool skip = false;
            for (const auto& y : ys) if (!only.count(y.key) && (f.rfind("p_" + y.key + "_", 0) == 0 || f == "winding of Y-square " + y.key + " not proved to be 1")) skip = true;
            if (!skip) kept.push_back(f);
        }
        v.failures = kept;
        v.holds = false;   // a partial cover proves nothing about the chart
    }
    progress.finish("done");
    json::Value::Array failures, winding;
    for (const auto& f : v.failures) failures.push_back(f);
    for (const auto& [key, w] : v.winding)
        if (only.empty() || only.count(key)) winding.push_back(json::Value::Object{{"y", key}, {"winding", w.first}, {"error", w.second}});
    const auto num = [](double x) { return std::isfinite(x) && std::abs(x) < 1e299 ? json::Value(x) : json::Value("unbounded"); };
    return json::Value::Object{
        {"schema", "dynsyslab.certificate-cover-transverse/v1"}, {"target", family ? "family" : "point"}, {"holds", v.holds},
        {"partial", !only.empty()}, {"p_pieces", double(v.pPieces)}, {"q_pieces", double(v.qPieces)}, {"failures", failures},
        {"inf_p", num(v.infP)}, {"sup_q", num(v.supQ)}, {"det_p", v.detP}, {"e_bound", num(v.eF)}, {"edge_margin", num(v.edgeMargin)},
        {"winding", winding}, {"sq_box", json::Value::Array{v.sqBox[0], v.sqBox[1], v.sqBox[2], v.sqBox[3]}},
        {"straight_cover", json::Value::Array{v.cover[0], v.cover[1], v.cover[2], v.cover[3]}}, {"actions", actions},
        {"design", json::Value::Object{{"layout", l}, {"retry", q.at("retry")}, {"winding_retry_k", q.at("winding_retry_k")},
                                       {"e_threshold", q.at("e_threshold")}, {"chart", q.at("chart")}}},
        {"threads_used", double(c::workerThreads(std::size_t(threads)))}, {"progress_file", progress.path},
        {"store", store.root}, {"enclosure_seconds", store.seconds},
        {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()}};
}

}  // namespace dynsyslab::workflow
