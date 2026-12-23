// Store, worker pool and record conversion of the "certificate_cover" query (CertificateCoverSupport.hpp).
#include "CertificateCoverSupport.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/Execution.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <sstream>
#include <thread>

namespace dynsyslab::workflow::cover {
namespace c = dynsyslab::core;
namespace fs = std::filesystem;

bool Store::load(const std::string& kind, const std::string& name, json::Value& out) const {
    if (root.empty()) return false;
    const fs::path p = fs::u8path(root) / kind / (name + ".json");
    std::ifstream in(p, std::ios::binary);
    if (!in) return false;
    std::stringstream s;
    s << in.rdbuf();
    try { out = json::parse(s.str()); } catch (const std::exception&) { return false; }   // a partial write: recompute
    return true;
}

void Store::save(const std::string& kind, const std::string& name, const json::Value& value) const {
    if (root.empty()) return;
    const fs::path dir = fs::u8path(root) / kind;
    fs::create_directories(dir);
    const fs::path tmp = dir / (name + ".json.part"), dst = dir / (name + ".json");
    { std::ofstream out(tmp, std::ios::binary); out << json::dump(value); }
    fs::rename(tmp, dst);   // a piece file is either complete or absent
}

Progress::Progress(const std::string& explicitPath, const std::string& storeRoot) {
    if (!explicitPath.empty()) path = explicitPath;
    else if (!storeRoot.empty()) path = (fs::u8path(storeRoot) / "progress.json").u8string();
    sink = [this](const json::Value& doc) {
        if (path.empty()) return;
        try {
            const fs::path dst = fs::u8path(path), tmp = fs::u8path(path + ".part");
            if (dst.has_parent_path()) fs::create_directories(dst.parent_path());
            { std::ofstream out(tmp, std::ios::binary); out << json::dump(doc); }
            fs::rename(tmp, dst);
        } catch (const std::exception&) {}   // a heartbeat never stops a certificate
    };
}

void Progress::begin(const std::string& stage, std::size_t pieces, std::size_t fromStore) {
    std::lock_guard<std::mutex> lock(mutex_);
    stage_ = stage; total_ = pieces; cached_ = fromStore; done_ = fromStore; computed_ = 0; computedSeconds_ = 0;
    emit("running");
}

void Progress::tick(const std::string& piece, double seconds, bool failed) {
    std::lock_guard<std::mutex> lock(mutex_);
    ++done_; ++computed_; computedSeconds_ += seconds;
    last_ = piece; lastSeconds_ = seconds; lastFailed_ = failed;
    emit("running");
}

void Progress::finish(const std::string& state) {
    std::lock_guard<std::mutex> lock(mutex_);
    emit(state);
}

void Progress::emit(const std::string& state) {
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
    const double perPiece = computed_ ? elapsed / double(computed_) : 0.0;   // wall time per piece, all threads together
    json::Value::Object o{{"schema", "dynsyslab.progress/v1"}, {"operation", "certificate_cover"}, {"state", state}, {"stage", stage_},
                          {"done", double(done_)}, {"total", double(total_)}, {"from_store", double(cached_)},
                          {"fraction", total_ ? double(done_) / double(total_) : 1.0}, {"elapsed_seconds", elapsed},
                          {"piece_cpu_seconds", computedSeconds_}};
    if (computed_ && done_ < total_) o["eta_seconds_this_stage"] = perPiece * double(total_ - done_);
    if (!last_.empty()) { o["last_piece"] = last_; o["last_piece_seconds"] = lastSeconds_; o["last_piece_failed"] = lastFailed_; }
    if (sink) sink(json::Value(o));
}

void parallelFor(std::size_t count, int threads, const std::function<void(std::size_t)>& body) {
    std::atomic<std::size_t> next{0};
    const auto work = [&] { for (std::size_t i; (i = next++) < count;) body(i); };
    const std::size_t n = std::max<std::size_t>(1, std::min<std::size_t>(c::workerThreads(std::size_t(std::max(1, threads))), count));
    std::vector<std::thread> pool;
    for (std::size_t t = 1; t < n; ++t) pool.emplace_back(work);
    work();
    for (auto& t : pool) t.join();
}

std::vector<json::Value> runTasks(const std::vector<Task>& tasks, Store& store, const std::string& kind, int threads,
                                  Progress* progress) {
    std::vector<json::Value> out(tasks.size());
    std::vector<std::size_t> todo;
    for (std::size_t i = 0; i < tasks.size(); ++i) if (!store.load(kind, tasks[i].name, out[i])) todo.push_back(i);
    if (progress) progress->begin(kind, tasks.size(), tasks.size() - todo.size());
    std::mutex m;
    parallelFor(todo.size(), threads, [&](std::size_t k) {
        const std::size_t i = todo[k];
        const auto t0 = std::chrono::steady_clock::now();
        json::Value r;
        try { r = evaluateForwardChartQuery(tasks[i].query); }
        catch (const std::exception& e) { r = json::Value::Object{{"error", std::string(e.what())}}; }
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        r.object()["wall_seconds"] = sec;
        store.save(kind, tasks[i].name, r);
        {
            std::lock_guard<std::mutex> lock(m);
            store.seconds += sec;
            out[i] = r;
        }
        if (progress) progress->tick(tasks[i].name, sec, !r.at("error").isNull());
    });
    return out;
}

void writeTable(const Store& store, const std::vector<c::PieceRecord>& records) {
    if (store.root.empty()) return;
    std::ostringstream t;
    t << "name,kind,precise,error,defect_band0,boundary_band0,defect_last_band,min_edge_margin\n";
    t.precision(17);
    for (const auto& r : records) {
        double margin = INFINITY;
        for (const auto& e : r.edges) margin = std::min(margin, e.outsideMargin);
        t << r.piece.name << ',' << (r.piece.isCell() ? "cell" : "sub") << ',' << int(r.precise) << ',' << (r.error.empty() ? "" : "error") << ',';
        if (r.bands.empty()) t << ",,,"; else
            t << r.bands.front().defect << ',' << r.bands.front().boundary << ',' << r.bands.back().defect << ',';
        if (std::isfinite(margin)) t << margin;
        t << '\n';
    }
    const fs::path dst = fs::u8path(store.root) / "cells.csv", tmp = fs::u8path(store.root) / "cells.csv.part";
    fs::create_directories(dst.parent_path());
    { std::ofstream out(tmp, std::ios::binary); out << t.str(); }
    fs::rename(tmp, dst);
}

void parsePiece(const json::Value& x, bool family, c::PieceRecord& rec) {
    if (!x.at("error").isNull()) { rec.error = x.at("error").string(); return; }
    const auto band = [](const json::Value& b, double p0, double rp) {
        c::BandRecord r;
        r.p0 = p0; r.rp = rp;
        r.defect = numberOr(b.at("defect"), INFINITY);
        r.inside = int(b.at("inside").number()); r.outside = int(b.at("outside").number()); r.boundary = int(b.at("boundary").number());
        return r;
    };
    if (family) {
        for (const auto& b : x.at("bands").array())
            rec.bands.push_back(band(b, b.at("band").array().at(0).number(), b.at("band").array().at(1).number()));
    } else if (!x.at("cell").isNull()) rec.bands.push_back(band(x.at("cell"), 0, 1));
    if (!x.at("edges").isNull())
        for (const auto& e : x.at("edges").array())
            rec.edges.push_back({e.at("outside_margin").number(), e.at("arg_change").number(), e.at("arg_error").number()});
}

json::Value pieceJson(const c::PieceRecord& r) {
    json::Value::Object o{{"name", r.piece.name}, {"precise", r.precise}};
    if (!r.error.empty()) o["error"] = r.error;
    json::Value::Array bands, edges;
    for (const auto& b : r.bands)
        bands.push_back(json::Value::Object{{"band", json::Value::Array{b.p0, b.rp}},
                                            {"defect", std::isfinite(b.defect) ? json::Value(b.defect) : json::Value("unbounded")},
                                            {"boundary", double(b.boundary)}});
    for (const auto& e : r.edges) edges.push_back(e.outsideMargin);
    o["bands"] = bands;
    if (!edges.empty()) o["edge_margins"] = edges;
    return o;
}

c::SlabRecord parseSlab(const json::Value& x) {
    c::SlabRecord r;
    if (!x.at("error").isNull()) { r.error = x.at("error").string(); return r; }
    const auto& b = x.at("bounds");
    r.relevant = int(b.at("relevant").number());
    r.hYInf = numberOr(b.at("h_y_inf"), 0); r.slopeInf = numberOr(b.at("slope_inf"), 0);
    r.hXSup = numberOr(b.at("h_x_sup"), INFINITY); r.slopeSup = numberOr(b.at("slope_sup"), INFINITY);
    for (int i = 0; i < 4; ++i) {
        r.yq[std::size_t(i)] = b.at("yq").array().at(std::size_t(i)).number();
        r.sq[std::size_t(i)] = b.at("sq").array().at(std::size_t(i)).number();
    }
    r.detP = x.at("det_p").number();
    if (!x.at("edges").isNull())
        for (const auto& e : x.at("edges").array())
            r.edges.push_back({e.at("outside_margin").number(), e.at("arg_change").number(), e.at("arg_error").number()});
    return r;
}

c::ChartOracle oracleOf(const json::Value& chart, int steps) {
    c::ChartOracle o;
    const auto& m = chart.at("map");
    o.beta = m.at("beta").number(0); o.a = m.at("a").number(0); o.kappa = m.at("kappa").number(1); o.omega = m.at("omega").number(1);
    o.phase = m.at("phase").number(0); o.linear = m.at("linear").number(0); o.cubic = m.at("cubic").number(0); o.bias = m.at("bias").number(0);
    const auto& f = chart.at("frame");
    const auto pair = [](const json::Value& v) { return std::array<double, 2>{v.array().at(0).number(), v.array().at(1).number()}; };
    o.frame.critical = pair(f.at("critical")); o.frame.origin = pair(f.at("origin")); o.frame.u = pair(f.at("u")); o.frame.e = pair(f.at("e"));
    o.frame.lambda = f.at("lambda").number(); o.frame.piC = f.at("pi_c").number();
    o.periods = int(chart.at("periods").number(jobDefault("certificate-cover-support.periods")));
    o.steps = steps;
    o.gamma = cx(chart.at("amplitude").at("center"));
    return o;
}

}  // namespace dynsyslab::workflow::cover
