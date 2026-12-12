// The monitor of one running queue job (QueueMonitor.hpp).
#include "QueueMonitor.hpp"

#include <dynsyslab/core/JobStore.hpp>

#include <chrono>
#include <fstream>

namespace dynsyslab::workflow::detail {

JobMonitor::JobMonitor(Settings settings) : settings_(std::move(settings)) {
    thread_ = std::thread([this] { run(); });
}

JobMonitor::~JobMonitor() {
    { std::lock_guard<std::mutex> guard(lock_); finished_ = true; }
    wake_.notify_all();
    if (thread_.joinable()) thread_.join();
}

void JobMonitor::progress(const core::ExecutionProgress& event) {
    std::lock_guard<std::mutex> guard(lock_);
    pending_ = event;
}

void JobMonitor::run() {
    using Clock = std::chrono::steady_clock;
    const auto started = Clock::now();
    auto lastProgress = started - std::chrono::hours(1);
    std::optional<core::JobStore> store;  // its own connection, opened on this thread
    const auto write = [&](bool force) {
        std::optional<core::ExecutionProgress> event;
        {
            std::lock_guard<std::mutex> guard(lock_);
            if (!pending_) return;
            if (!force && Clock::now() - lastProgress < std::chrono::duration<double>(settings_.progressSeconds)) return;
            event = std::move(pending_);
            pending_.reset();
        }
        lastProgress = Clock::now();
        try { store->updateProgress(settings_.jobId, event->fraction, event->message); }
        catch (const std::exception&) { /* progress is advisory; the next report retries */ }
    };
    try { store.emplace(settings_.database); } catch (const std::exception&) { return; }
    std::unique_lock<std::mutex> guard(lock_);
    while (!finished_) {
        guard.unlock();
        if (settings_.external && settings_.external()) { external_ = true; cancelled_ = true; stop_ = true; }
        if (settings_.wallTimeSeconds > 0.0
            && std::chrono::duration<double>(Clock::now() - started).count() > settings_.wallTimeSeconds) {
            timedOut_ = true; stop_ = true;
        }
        try {
            const auto state = store->state(settings_.jobId);  // index only
            const bool gone = !state || state->first == core::JobStatus::cancelled
                || state->first == core::JobStatus::quarantined;
            if (gone) { cancelled_ = true; stop_ = true; }
            if (state && state->second && !pauseSeen_) {
                pauseSeen_ = true;
                if (settings_.pauseThroughCheckpoint && !cancelled_) {
                    // The solve stops at its next checkpoint and keeps its samples.
                    std::filesystem::create_directories(settings_.pauseFile.parent_path());
                    std::ofstream touch(settings_.pauseFile);
                } else {
                    stop_ = true;
                }
            }
        } catch (const std::exception&) { /* a busy store is read on the next poll */ }
        write(false);
        guard.lock();
        wake_.wait_for(guard, std::chrono::duration<double>(settings_.pollSeconds), [this] { return finished_; });
    }
    guard.unlock();
    // The last report, unless the job has finished meanwhile (its final message stays).
    try {
        const auto state = store->state(settings_.jobId);
        if (state && state->first == core::JobStatus::running) write(true);
    } catch (const std::exception&) {}
}

}  // namespace dynsyslab::workflow::detail
