#pragma once
// Shared pieces of the "certificate_cover" query (CertificateCoverQuery.cpp, CertificateCoverTransverse.cpp): the piece store
// that makes a long cover resumable, a small worker pool, and the conversion of query results into the records of
// core/CertificateCover.hpp.
#include <dynsyslab/core/CertificateCover.hpp>
#include <dynsyslab/core/CertificateDesign.hpp>
#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <chrono>
#include <complex>
#include <functional>
#include <mutex>
#include <string>
#include <variant>
#include <vector>

namespace dynsyslab::workflow {
json::Value evaluateLineCover(const json::Value& request);
json::Value evaluateTransverseCover(const json::Value& request);
json::Value evaluateFamilyDesign(const json::Value& request);   // CertificateDesignQuery.cpp
json::Value evaluateFamilyItems(const json::Value& request);

namespace cover {
inline bool isArray(const json::Value& v) { return std::holds_alternative<json::Value::Array>(v.storage()); }
inline std::complex<double> cx(const json::Value& v) {
    return isArray(v) ? std::complex<double>(v.array().at(0).number(), v.array().at(1).number()) : std::complex<double>(v.number(), 0);
}
// A number that a query may have written as the string "unbounded".
inline double numberOr(const json::Value& v, double unbounded) {
    return std::holds_alternative<double>(v.storage()) ? v.number() : unbounded;
}

// One enclosure result per file, <root>/<kind>/<name>.json: an existing file is reused, so a stopped cover resumes where it
// stopped. An empty root keeps everything in memory.
struct Store {
    std::string root;
    double seconds{0};   // time spent in enclosures run by this process
    explicit Store(std::string r) : root(std::move(r)) {}
    [[nodiscard]] bool load(const std::string& kind, const std::string& name, json::Value& out) const;
    void save(const std::string& kind, const std::string& name, const json::Value& value) const;
};
struct Task { std::string name; json::Value query; };

// Heartbeat of a long cover: a small JSON file, rewritten atomically after every finished piece, that says which stage
// runs, how many pieces are done and a time estimate, so a slow run is told apart from a stuck one. The path is the query's
// "progress" string, else <store>/progress.json, else none. `sink` receives the same document and defaults to the file
// writer, so a job-runner ProgressSink can replace it without touching the callers.
struct Progress {
    std::string path;
    std::function<void(const json::Value&)> sink;
    Progress(const std::string& explicitPath, const std::string& storeRoot);
    void begin(const std::string& stage, std::size_t pieces, std::size_t fromStore);
    void tick(const std::string& piece, double seconds, bool failed);   // thread-safe
    void finish(const std::string& state);                            // "done" or "stopped"
private:
    std::mutex mutex_;
    std::string stage_, last_;
    std::size_t total_{0}, done_{0}, cached_{0}, computed_{0};
    double computedSeconds_{0}, lastSeconds_{0};
    bool lastFailed_{false};
    std::chrono::steady_clock::time_point start_{std::chrono::steady_clock::now()};
    void emit(const std::string& state);
};

// Runs body(i) for i < count on up to core::workerThreads(threads) threads. Callers write result i into slot i, so the
// merge is deterministic whatever the thread count.
void parallelFor(std::size_t count, int threads, const std::function<void(std::size_t)>& body);

// Runs forward_chart queries (from the store when present), on up to workerThreads(threads) threads. A failed query becomes
// {"error": message}. Result i belongs to task i.
std::vector<json::Value> runTasks(const std::vector<Task>& tasks, Store& store, const std::string& kind, int threads,
                                  Progress* progress = nullptr);

struct PieceState {
    core::CoverPiece piece;
    bool precise{false};
    json::Value enclosure;
    core::PieceRecord record;
};
// A "cells" result (family_certificate) or a forward_chart line result with "cell" into the record.
void parsePiece(const json::Value& result, bool family, core::PieceRecord& record);
// <store>/cells.csv: one row per piece (cells and sub-cells, in name order) with the first-band defect, the boundary count and
// the smallest edge margin: the per-cell result table.
void writeTable(const Store& store, const std::vector<core::PieceRecord>& records);
json::Value pieceJson(const core::PieceRecord& r);
core::SlabRecord parseSlab(const json::Value& result);

// The floating-point oracle of the chart in a query's "chart" block (design only).
core::ChartOracle oracleOf(const json::Value& chart, int steps);
}  // namespace cover
}  // namespace dynsyslab::workflow
