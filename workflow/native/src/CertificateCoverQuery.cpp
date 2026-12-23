// Analytic query operation "certificate_cover": runs the cover of a forward-chart or family certificate as one job
// (core/CertificateCover.hpp; docs/architecture/CERTIFICATE_COVER.md). It lays out the cells, encloses every piece with the
// validated queries "forward_chart" and "family_certificate" (Lohner 1987; Makino & Berz 2003), refines by rule, and
// combines the certified per-piece bounds into a verdict. Port of research/pendulum-atlas/runs/famcert/{jobs,runs,analyse,
// summary}.py and research/pendulum-atlas/drivers/cert5/{cells,run_cells,subcells,refine,analyse2,summary2}.py.
//
// {"operation":"certificate_cover","cover":"line","target":"point"|"family",
//  "chart":{"map":..,"amplitude":{"center":A,"radius":R},"frame":..,"periods":32,"steps_per_period":64,"taylor_order":18},
//  "layout":{"side":0.25,"inflation":1.02,"rows":[[k,jLow,jHigh],...]}          // or "scan":{"j":[-40,40],"k":[0,16],
//                                                                                //  "limit":2.95,"v":1.02277,"steps":160}
//  "pieces":{"precise":{"degree":12,"param_degree":2},"crude":{"degree":8,"param_degree":1},"precise_cells":[[j,k],..]|"all",
//            "y_radius":0},
//  "refine":{"q":2,"defect_limit":5.6e-5,"cells":[[j,k],...],"rounds":3,"sub_precise":0|1},   // 1: sub-cells enclosed precisely at once
//  "analysis":{"normalization":{..},"polynomial":[[..],..],"bands":[[0,1],[0,0.3]],"L":24,"subdivisions":4,"rho_out":2.2,
//              "edge_points":8,"slice_band":[p0,rp]},
//  "budget":5.74e-5,"store":"DIR","threads":1,"only":[[j,k],...]}
// "cover":"transverse" is in CertificateCoverTransverse.cpp.
#include "CertificateCoverSupport.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/CertificateDesign.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using namespace cover;

namespace {
c::LineLayout lineLayout(const json::Value& q) {
    const auto& l = q.at("layout");
    c::LineLayout L;
    L.side = l.at("side").number(jobDefault("certificate-cover.side"));
    L.inflation = l.at("inflation").number(jobDefault("certificate-cover.inflation"));
    if (!l.at("rows").isNull()) {
        for (const auto& r : l.at("rows").array())
            L.rows.push_back({int(r.array().at(0).number()), int(r.array().at(1).number()), int(r.array().at(2).number())});
        return L;
    }
    const auto& s = l.at("scan");
    if (s.isNull()) throw std::invalid_argument("certificate_cover: layout needs rows or scan");
    // design only: X(s) on the grid by the floating-point oracle, to choose the cells (every claim is re-checked)
    const c::ChartOracle oracle = oracleOf(q.at("chart"), int(s.at("steps").number(jobDefault("certificate-cover.steps"))));
    std::vector<std::complex<double>> pts;
    std::vector<std::pair<int, int>> idx;
    for (int k = int(s.at("k").array().at(0).number()); k <= int(s.at("k").array().at(1).number()); ++k)
        for (int j = int(s.at("j").array().at(0).number()); j <= int(s.at("j").array().at(1).number()); ++j) {
            pts.emplace_back(j * L.side, k * L.side); idx.push_back({j, k});
        }
    const auto e = oracle.evaluate(pts, oracle.gamma, 0.0, false);
    std::map<std::pair<int, int>, std::complex<double>> scan;
    for (std::size_t i = 0; i < pts.size(); ++i) if (std::isfinite(std::abs(e.x[i]))) scan[idx[i]] = e.x[i];
    return c::rowsFromScan(L.side, L.inflation, scan, s.at("limit").number(jobDefault("certificate-cover.limit")), s.at("v").number(1), 0.7);
}

std::set<std::pair<int, int>> cellSet(const json::Value& v) {
    std::set<std::pair<int, int>> s;
    if (v.isNull() || !isArray(v)) return s;
    for (const auto& x : v.array()) s.insert({int(x.array().at(0).number()), int(x.array().at(1).number())});
    return s;
}

struct LineRun {
    const json::Value& q;
    bool family;
    Store store;
    int threads;
    Progress* progress{nullptr};
    json::Value::Object precise, crude;
    std::map<std::string, PieceState> state;   // by piece name

    json::Value enclosureQuery(const c::CoverPiece& p, bool isPrecise) const {
        json::Value::Object body = q.at("chart").object();
        body["schema"] = "dynsyslab.analytic-query/v1";
        body["operation"] = "forward_chart";
        body["mode"] = "line";
        body["center"] = json::Value::Array{p.center.real(), p.center.imag()};
        body["radius"] = p.radius;
        body["y0"] = 0.0;
        body["y_radius"] = q.at("pieces").at("y_radius").number(family ? 0.0 : 1e-5);
        body["save_models"] = true;
        for (const auto& [k, v] : (isPrecise ? precise : crude)) body[k] = v;
        return body;
    }
    void enclose(std::vector<std::string> names) {
        std::vector<Task> tasks;
        for (const auto& n : names) {
            auto& s = state.at(n);
            const std::string file = s.precise ? n + ".precise" : n;
            tasks.push_back({file, enclosureQuery(s.piece, s.precise)});
        }
        const auto results = runTasks(tasks, store, "pieces", threads, progress);
        for (std::size_t i = 0; i < names.size(); ++i) state.at(names[i]).enclosure = results[i];
    }
    // the per-piece analysis (no integration: the saved models are reloaded)
    void analyse(const std::vector<std::string>& names) {
        const auto& a = q.at("analysis");
        const int batch = int(q.at("batch").number(jobDefault("certificate-cover.batch")));
        const std::size_t chunks = (names.size() + std::size_t(batch) - 1) / std::size_t(batch);
        if (progress) progress->begin("analyse", chunks, 0);
        // batches are independent (distinct pieces, reloaded models, no integration) and run on the shared worker cap
        parallelFor(chunks, threads, [&](std::size_t ci) {
            const auto t0 = std::chrono::steady_clock::now();
            const std::size_t s = ci * std::size_t(batch);
            std::vector<std::string> chunk(names.begin() + std::ptrdiff_t(s), names.begin() + std::ptrdiff_t(std::min(names.size(), s + std::size_t(batch))));
            json::Value::Array items;
            std::vector<std::string> sent;
            for (const auto& n : chunk) {
                auto& st = state.at(n);
                st.record = c::PieceRecord{st.piece, st.precise, {}, {}, {}};
                const auto& e = st.enclosure;
                if (!e.at("error").isNull() || e.at("models").isNull()) {
                    st.record.error = e.at("error").string(e.at("f2_failure").string("no models"));
                    continue;
                }
                json::Value::Object item{{"center", json::Value::Array{st.piece.center.real(), st.piece.center.imag()}},
                                         {"radius", st.piece.radius}, {"models", e.at("models")}};
                json::Value::Object cell{{"subdivisions", a.at("subdivisions").number(jobDefault("certificate-cover.subdivisions"))}, {"half_side", st.piece.halfSide},
                                         {"rho_out", a.at("rho_out").number(jobDefault("certificate-cover.rho_out"))}};
                item["cell"] = cell;
                if (!st.piece.edges.empty()) {
                    json::Value::Array es;
                    for (const auto& g : st.piece.edges)
                        es.push_back(json::Value::Object{{"a", json::Value::Array{g.a.real(), g.a.imag()}},
                                                         {"b", json::Value::Array{g.b.real(), g.b.imag()}}, {"k", a.at("edge_points").number(jobDefault("certificate-cover.edge_points"))}});
                    item["edges"] = es;
                }
                items.push_back(item);
                sent.push_back(n);
            }
            if (items.empty()) { if (progress) progress->tick(chunk.front(), 0, false); return; }
            json::Value::Object body;
            if (family) {
                body = json::Value::Object{{"operation", "family_certificate"}, {"mode", "cells"}, {"normalization", a.at("normalization")},
                                           {"polynomial", a.at("polynomial")}, {"L", a.at("L").number(jobDefault("certificate-cover.L"))},
                                           {"rho_out", a.at("rho_out").number(jobDefault("certificate-cover.rho_out"))}, {"batch", items}};
                if (!a.at("bands").isNull()) body["bands"] = a.at("bands");
            } else {
                body = q.at("chart").object();
                body["operation"] = "forward_chart"; body["mode"] = "line"; body["batch"] = items;
                body["normalization"] = a.at("normalization");
                if (!a.at("slice_band").isNull()) body["slice_band"] = a.at("slice_band");
                body["rho_out"] = a.at("rho_out").number(jobDefault("certificate-cover.rho_out"));
            }
            json::Value r;
            try { r = family ? evaluateFamilyCertificateQuery(json::Value(body)) : evaluateForwardChartQuery(json::Value(body)); }
            catch (const std::exception& e) { r = json::Value::Object{{"error", std::string(e.what())}}; }
            for (std::size_t i = 0; i < sent.size(); ++i) {
                auto& st = state.at(sent[i]);
                const json::Value& x = r.at("results").isNull() || i >= r.at("results").array().size()
                                           ? json::Value(json::Value::Object{{"error", r.at("error").string("missing result")}})
                                           : r.at("results").array()[i];
                parsePiece(x, family, st.record);
            }
            if (progress) progress->tick(chunk.front() + "+" + std::to_string(sent.size()), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), !r.at("error").isNull());
        });
    }
};
}  // namespace

json::Value evaluateLineCover(const json::Value& q) {
    const auto t0 = std::chrono::steady_clock::now();
    const std::string target = q.at("target").string("family");
    if (target != "family" && target != "point") throw std::invalid_argument("certificate_cover: target is point or family");
    Progress progress(q.at("progress").string(), q.at("store").string());
    LineRun run{q, target == "family", Store(q.at("store").string()), std::max(1, int(q.at("threads").number(1))), &progress, {}, {}, {}};
    const auto& pc = q.at("pieces");
    run.precise = json::Value::Object{{"degree", pc.at("precise").at("degree").number(jobDefault("certificate-cover.degree"))},
                                      {"param_degree", pc.at("precise").at("param_degree").number(run.family ? 2 : 0)}};
    run.crude = pc.at("crude").isNull() ? run.precise
                                        : json::Value::Object{{"degree", pc.at("crude").at("degree").number(jobDefault("certificate-cover.crude_degree"))},
                                                              {"param_degree", pc.at("crude").at("param_degree").number(run.family ? 1 : 0)}};
    const c::LineLayout layout = lineLayout(q);
    const bool allPrecise = pc.at("precise_cells").string() == "all" || pc.at("crude").isNull();
    const auto preciseCells = cellSet(pc.at("precise_cells"));
    const auto only = cellSet(q.at("only"));
    const auto& rf = q.at("refine");
    const int qSplit = int(rf.at("q").number(jobDefault("certificate-cover.q")));
    const double limit = rf.at("defect_limit").number(0);
    std::vector<std::string> todo;
    std::vector<c::CoverPiece> cells;
    for (const auto& cell : c::layoutCells(layout)) {
        if (!only.empty() && !only.count({cell.j, cell.k})) continue;
        cells.push_back(cell);
        run.state[cell.name] = PieceState{cell, allPrecise || preciseCells.count({cell.j, cell.k}) > 0};
        todo.push_back(cell.name);
    }
    if (cells.empty()) throw std::invalid_argument("certificate_cover: the layout has no cells");
    std::map<std::string, std::string> parentOf;
    const auto split = [&](const c::CoverPiece& cell, std::vector<std::string>& out) {
        for (const auto& s : c::subdivideCell(layout, cell, qSplit)) {
            if (run.state.count(s.name)) continue;
            run.state[s.name] = PieceState{s, allPrecise || rf.at("sub_precise").number(0) != 0}   /* crude first: the rules re-enclose a sub-cell precisely only if it meets the boundary or fails */;
            parentOf[s.name] = cell.name;
            out.push_back(s.name);
        }
    };
    for (const auto& jk : cellSet(rf.at("cells")))
        for (const auto& cell : cells) if (cell.j == jk.first && cell.k == jk.second) split(cell, todo);
    run.enclose(todo);
    run.analyse(todo);
    {   // fail fast: an analysis that fails on every piece (a bad normalization or polynomial) is a job error, not a verdict
        bool anyOk = false;
        std::string why;
        for (const auto& n : todo) {
            const auto& st = run.state.at(n);
            const bool encFailed = !st.enclosure.at("error").isNull() || st.enclosure.at("models").isNull();
            if (st.record.error.empty()) anyOk = true; else if (!encFailed && why.empty()) why = n + ": " + st.record.error;
        }
        if (!anyOk && !why.empty()) throw std::invalid_argument("certificate_cover: the analysis failed on every piece (check analysis.normalization and polynomial; unresolved placeholders?) " + why);
    }
    // rules: a crude piece that meets the boundary of D_out, or fails, is enclosed again precisely; a precise cell whose
    // defect exceeds the limit (or is unbounded, or failed) is split into q x q precise sub-cells
    json::Value::Array actions;
    const int rounds = int(rf.at("rounds").number(jobDefault("certificate-cover.rounds")));
    for (int round = 0; round < rounds; ++round) {
        std::vector<std::string> again;
        for (auto& [name, st] : run.state) {
            const auto& r = st.record;
            bool meets = false; double worst = 0;
            for (const auto& b : r.bands) { meets = meets || b.boundary > 0; worst = std::max(worst, b.defect); }
            const bool refined = st.piece.isCell() && run.state.count(c::subdivideCell(layout, st.piece, qSplit).front().name) > 0;
            // a refined interior cell whose crude piece failed needs no precise re-run: its sub-cells carry the defect and it has no
            // edges to contribute (the Python driver never re-ran it); a refined cell with edges still needs its own edge images
            // only a failed enclosure (not a failed analysis) is cured by a higher degree or a split
            const bool encFailed = !st.enclosure.at("error").isNull() || st.enclosure.at("models").isNull();
            const bool needsOwn = !refined || !st.piece.edges.empty();
            if (!st.precise && needsOwn && (encFailed || (meets && !refined))) {
                st.precise = true; again.push_back(name);
                actions.push_back(json::Value::Object{{"round", double(round)}, {"piece", name}, {"action", "precise"}});
            } else if (st.precise && st.piece.isCell() && limit > 0 && (worst > limit || encFailed) && !refined) {
                std::vector<std::string> subs;
                split(st.piece, subs);
                again.insert(again.end(), subs.begin(), subs.end());
                actions.push_back(json::Value::Object{{"round", double(round)}, {"piece", name}, {"action", "refine"}});
            }
        }
        if (again.empty()) break;
        run.enclose(again);
        run.analyse(again);
    }
    progress.finish("done");
    std::vector<c::PieceRecord> records;
    for (const auto& [name, st] : run.state) records.push_back(st.record);   // ordered by name: the merge never depends on threads
    const auto v = c::combineLine(records, q.at("budget").number(0));
    json::Value::Array defect, pieces, failures;
    for (std::size_t i = 0; i < v.defect.size(); ++i)
        defect.push_back(json::Value::Object{{"band", json::Value::Array{v.defect[i].first[0], v.defect[i].first[1]}},
                                             {"sup", v.defect[i].second}, {"worst", v.worst[i]}});
    for (const auto& f : v.failures) failures.push_back(f);
    for (const auto& r : records) pieces.push_back(pieceJson(r));
    writeTable(run.store, records);
    // the design (the floating-point choices that the proof does not depend on) is recorded with the verdict
    json::Value::Array rowsOut, preciseOut;
    for (const auto& r : layout.rows) rowsOut.push_back(json::Value::Array{double(r.k), double(r.jLow), double(r.jHigh)});
    for (const auto& [name, st] : run.state) if (st.precise && st.piece.isCell()) preciseOut.push_back(name);
    const auto& an = q.at("analysis");
    json::Value::Object design{{"layout", json::Value::Object{{"side", layout.side}, {"inflation", layout.inflation}, {"rows", rowsOut},
                                                              {"from_scan", !q.at("layout").at("scan").isNull()}}},
                               {"pieces", pc}, {"precise_cells_final", preciseOut}, {"refine", rf},
                               {"analysis", json::Value::Object{{"bands", an.at("bands")}, {"polynomial", an.at("polynomial")},
                                                                {"normalization", an.at("normalization")}, {"L", an.at("L")},
                                                                {"subdivisions", an.at("subdivisions")}, {"rho_out", an.at("rho_out")},
                                                                {"edge_points", an.at("edge_points")}, {"slice_band", an.at("slice_band")}}},
                               {"chart", q.at("chart")}, {"budget", q.at("budget")}};
    return json::Value::Object{
        {"design", design}, {"threads_used", double(c::workerThreads(std::size_t(run.threads)))}, {"progress_file", progress.path},
        {"schema", "dynsyslab.certificate-cover-line/v1"}, {"target", target}, {"holds", v.holds}, {"cells", double(v.cells)},
        {"sub_cells", double(v.subCells)}, {"refined_cells", double(v.refinedCells)}, {"failures", failures},
        {"defect", defect}, {"defect_full", v.defect.empty() ? json::Value() : json::Value(v.defect.front().second)},
        {"defect_last_band", v.defect.empty() ? json::Value() : json::Value(v.defect.back().second)},
        {"edge_margin", v.edgeMargin}, {"winding", v.winding}, {"winding_error", v.windingError},
        {"sub_squares", json::Value::Object{{"inside", double(v.inside)}, {"boundary", double(v.boundary)}, {"outside", double(v.outside)}}},
        {"actions", actions}, {"pieces", pieces}, {"store", run.store.root},
        {"enclosure_seconds", run.store.seconds}, {"seconds", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()},
        {"note", "every number is from the validated forward_chart / family_certificate pieces; the bookkeeping is exact"}};
}

json::Value evaluateCertificateCoverQuery(const json::Value& q) {
    const std::string kind = q.at("cover").string("line");
    if (kind == "line") return evaluateLineCover(q);
    if (kind == "transverse") return evaluateTransverseCover(q);
    throw std::invalid_argument("certificate_cover: cover is line or transverse");
}

}  // namespace dynsyslab::workflow
