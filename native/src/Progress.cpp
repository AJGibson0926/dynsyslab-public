// ProgressSink (core/Progress.hpp): heartbeat lines and budgets for the long certificate loops.
#include <dynsyslab/core/Progress.hpp>

#include <cstdio>
#include <fstream>

namespace dynsyslab::core {
namespace {
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point a, Clock::time_point b) { return std::chrono::duration<double>(b - a).count(); }
std::string escaped(const char* s) {
    std::string r;
    for (; s && *s; ++s) {
        if (*s == '"' || *s == '\\') { r += '\\'; r += *s; }
        else if (static_cast<unsigned char>(*s) < 0x20) r += ' ';
        else r += *s;
    }
    return r;
}
}  // namespace

ProgressSink& ProgressSink::get() { static ProgressSink sink; return sink; }

void ProgressSink::configure(const ProgressConfig& config) {
    std::lock_guard<std::mutex> lock(mutex_);
    config_ = config;
    start_ = lastWrite_ = Clock::now();
    wrote_ = false;
    stage_.clear(); reason_.clear();
    done_ = queued_ = pieces_ = lines_ = 0;
    exhausted_.store(false);
    if (!config_.file.empty()) std::ofstream(config_.file, std::ios::trunc);   // a fresh file per run
    active_.store(!config_.file.empty() || config_.budgetSeconds > 0 || config_.budgetPieces > 0);
}

void ProgressSink::writeLine(const char* stage, std::size_t done, std::size_t queued, int depth, std::size_t total, const char* note,
                             bool last) {
    if (config_.file.empty()) return;
    const double elapsed = seconds(start_, Clock::now());
    char eta[48] = "null";
    if (total > 0 && done > 0 && done <= total) std::snprintf(eta, sizeof eta, "%.1f", elapsed / double(done) * double(total - done));
    char head[256];
    std::snprintf(head, sizeof head, "{\"stage\":\"%s\",\"done\":%zu,\"queued\":%zu,\"depth\":%d,\"pieces\":%zu,\"elapsed_s\":%.1f,\"eta_s\":%s",
                  escaped(stage).c_str(), done, queued, depth, pieces_, elapsed, eta);
    std::ofstream out(config_.file, std::ios::app);
    out << head;
    if (note && *note) out << ",\"note\":\"" << escaped(note) << '"';
    if (exhausted_.load()) out << ",\"budget_exhausted\":true,\"reason\":\"" << reason_ << '"';
    if (last) out << ",\"final\":true";
    out << "}\n";
    out.flush();
    ++lines_;
    wrote_ = true;
    lastWrite_ = Clock::now();
}

bool ProgressSink::pollSlow(const char* stage, std::size_t done, std::size_t queued, int depth, std::size_t total, std::size_t work,
                            const char* note) {
    std::lock_guard<std::mutex> lock(mutex_);
    const auto now = Clock::now();
    pieces_ += work;
    stage_ = stage ? stage : "";
    done_ = done; queued_ = queued;
    if (!exhausted_.load()) {
        if (config_.budgetPieces > 0 && pieces_ > config_.budgetPieces) { exhausted_.store(true); reason_ = "pieces"; }
        else if (config_.budgetSeconds > 0 && seconds(start_, now) > config_.budgetSeconds) { exhausted_.store(true); reason_ = "wall_clock"; }
        if (exhausted_.load()) { writeLine(stage, done, queued, depth, total, note, false); return false; }
    }
    if (exhausted_.load()) return false;
    if (!wrote_ || seconds(lastWrite_, now) >= config_.minSeconds) writeLine(stage, done, queued, depth, total, note, false);
    return true;
}

void ProgressSink::reset() {
    std::lock_guard<std::mutex> lock(mutex_);
    if (active_.load() && !config_.file.empty()) writeLine(stage_.c_str(), done_, queued_, -1, 0, nullptr, true);
    active_.store(false);
    exhausted_.store(false);
    config_ = {};
}

ProgressSummary ProgressSink::summary() const {
    std::lock_guard<std::mutex> lock(mutex_);
    ProgressSummary s;
    s.active = active_.load(); s.exhausted = exhausted_.load(); s.reason = reason_; s.stage = stage_;
    s.done = done_; s.queued = queued_; s.pieces = pieces_; s.lines = lines_;
    s.elapsedSeconds = s.active ? seconds(start_, Clock::now()) : 0;
    return s;
}

ProgressScope::ProgressScope(const ProgressConfig& config) {
    auto& sink = ProgressSink::get();
    if (sink.active()) return;
    sink.configure(config);
    owner_ = sink.active();
}
ProgressScope::~ProgressScope() { if (owner_) ProgressSink::get().reset(); }

}  // namespace dynsyslab::core
