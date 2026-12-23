#pragma once
// ProgressSink: one process-wide heartbeat and budget for the long certificate loops (docs/architecture/PROGRESS_AND_BUDGET.md).
//
// A loop head calls `ProgressSink::get().poll(stage, done, queued, depth)`. When nothing is configured that is one relaxed atomic
// load. When a side file is configured it appends at most one JSON line per `minSeconds` ({"stage", "done", "queued", "depth",
// "pieces", "elapsed_s", "eta_s"}), flushed, so `Get-Content -Tail 1` tells a stuck run from a slow one. When a wall-clock or
// piece budget is configured, poll returns false once it is spent: the loop must then stop at once and report an UNPROVED partial
// result (never a proof), and the query reports "budget_exhausted": true. A budget therefore only ever turns a run into an
// earlier failure.
#include <atomic>
#include <chrono>
#include <cstddef>
#include <mutex>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {

struct ProgressConfig {
    std::string file;                // JSON-lines side file ("" = no file)
    double minSeconds{5};            // minimum time between two lines
    double budgetSeconds{0};         // wall-clock budget (0 = none)
    std::size_t budgetPieces{0};     // budget in polled work units (0 = none)
};

struct ProgressSummary {
    bool active{}, exhausted{};
    std::string reason;              // "wall_clock" or "pieces" when exhausted
    std::string stage;               // last stage polled
    std::size_t done{}, queued{}, pieces{}, lines{};
    double elapsedSeconds{};
};

// Thrown by pollOrThrow in the loops that cannot return a partial result (Newton steps, Koenigs-map roots); the analytic query layer
// turns it into a normal result with proved false and "budget_exhausted": true.
struct BudgetExhausted : std::runtime_error { BudgetExhausted() : std::runtime_error("budget exhausted") {} };

class ProgressSink {
public:
    [[nodiscard]] static ProgressSink& get();

    // True when a file or a budget is configured (the only cost of a disabled sink).
    [[nodiscard]] bool active() const noexcept { return active_.load(std::memory_order_relaxed); }
    // False once a budget is spent. `total` > 0 is the size of a bounded job (an ETA is then reported); `work` units are charged.
    bool poll(const char* stage, std::size_t done, std::size_t queued, int depth = -1, std::size_t total = 0, std::size_t work = 1,
              const char* note = nullptr) {
        return !active() || pollSlow(stage, done, queued, depth, total, work, note);
    }
    void pollOrThrow(const char* stage, std::size_t done, std::size_t queued, int depth = -1, std::size_t total = 0) {
        if (!poll(stage, done, queued, depth, total)) throw BudgetExhausted();
    }
    [[nodiscard]] bool exhausted() const noexcept { return exhausted_.load(std::memory_order_relaxed); }

    void configure(const ProgressConfig& config);   // starts the clock; replaces any earlier configuration
    void reset();                                   // writes a last line, closes the file, forgets the budget
    [[nodiscard]] ProgressSummary summary() const;

private:
    ProgressSink() = default;
    bool pollSlow(const char* stage, std::size_t done, std::size_t queued, int depth, std::size_t total, std::size_t work, const char* note);
    void writeLine(const char* stage, std::size_t done, std::size_t queued, int depth, std::size_t total, const char* note, bool last);

    std::atomic<bool> active_{false}, exhausted_{false};
    mutable std::mutex mutex_;
    ProgressConfig config_;
    std::chrono::steady_clock::time_point start_, lastWrite_;
    bool wrote_{};
    std::string stage_, reason_;
    std::size_t done_{}, queued_{}, pieces_{}, lines_{};
};

// Configures the sink for the lifetime of the object unless it is already active (then it leaves the outer configuration alone).
class ProgressScope {
public:
    explicit ProgressScope(const ProgressConfig& config);
    ~ProgressScope();
    ProgressScope(const ProgressScope&) = delete;
    ProgressScope& operator=(const ProgressScope&) = delete;
    [[nodiscard]] bool owner() const noexcept { return owner_; }
private:
    bool owner_{};
};

}  // namespace dynsyslab::core
