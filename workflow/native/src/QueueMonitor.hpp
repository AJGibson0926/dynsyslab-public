#pragma once
// The monitor of one running queue job (docs/architecture/SCHEDULER.md, "Workers"). A worker thread
// computes; the monitor thread does everything that waits on the job store or the clock, so the
// computation never blocks on SQLite's write lock and its cancellation check (made at every
// right-hand-side evaluation, core/Execution.hpp) is a single atomic load:
// - every pollSeconds (100 ms): the external probe, the wall time, and the job's state and pause
//   request from the store (index only), which set the stop flags;
// - at most every progressSeconds (1 s): the latest progress the computation reported, written to the
//   store; the last report is flushed when the monitor stops.
// A pause of a checkpoint-pausable solve does not stop it: the monitor touches the pause file and the
// solve stops at its next checkpoint (QueueContinuation.hpp).

#include <dynsyslab/core/Execution.hpp>

#include <atomic>
#include <condition_variable>
#include <filesystem>
#include <mutex>
#include <optional>
#include <string>
#include <thread>

namespace dynsyslab::workflow::detail {

class JobMonitor {
public:
    struct Settings {
        std::filesystem::path database;
        std::string jobId;
        double wallTimeSeconds{};              // 0: none
        bool pauseThroughCheckpoint{false};
        std::filesystem::path pauseFile;       // touched on a pause when pauseThroughCheckpoint
        core::CancellationProbe external;      // polled by the monitor (may be empty)
        double pollSeconds{0.1};
        double progressSeconds{1.0};
    };
    explicit JobMonitor(Settings settings);
    ~JobMonitor();  // stops the thread and flushes the last progress
    JobMonitor(const JobMonitor&) = delete;
    JobMonitor& operator=(const JobMonitor&) = delete;

    // The computation's probe: true once it must stop (cancelled, paused, timed out).
    [[nodiscard]] bool stopRequested() const { return stop_.load(std::memory_order_relaxed); }
    // The computation's progress callback: keeps only the latest report.
    void progress(const core::ExecutionProgress& event);
    [[nodiscard]] bool cancelled() const { return cancelled_.load(); }
    [[nodiscard]] bool pauseSeen() const { return pauseSeen_.load(); }
    [[nodiscard]] bool timedOut() const { return timedOut_.load(); }
    [[nodiscard]] bool externallyCancelled() const { return external_.load(); }

private:
    void run();

    Settings settings_;
    std::atomic<bool> stop_{false}, cancelled_{false}, pauseSeen_{false}, timedOut_{false}, external_{false};
    std::mutex lock_;
    std::condition_variable wake_;
    bool finished_{false};
    std::optional<core::ExecutionProgress> pending_;
    std::thread thread_;
};

}  // namespace dynsyslab::workflow::detail
