#include <dynsyslab/workflow/SweepQueueAudit.hpp>

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepQueueAudit.hpp>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#elif defined(__linux__)
#include <unistd.h>
#endif

namespace dynsyslab::workflow {
namespace {
namespace fs = std::filesystem;
using Seconds = std::chrono::seconds;
using Clock = std::chrono::steady_clock;
constexpr Seconds interval = std::chrono::minutes(5);
constexpr Seconds retry(30);

fs::path database(const fs::path& root) { return root / L"job_manager" / L"state.sqlite"; }
fs::path reportPath(const fs::path& root) { return root / L"job_manager" / L"sweep-overlap-audit.json"; }
fs::path attemptPath(const fs::path& root) { return root / L"job_manager" / L"sweep-overlap-audit-attempt.json"; }

void publish(const fs::path& path, const json::Value& report) {
    const auto partial = path.parent_path() /
        (path.filename().wstring() + L"." + std::to_wstring(core::currentProcessId()) + L".partial");
    {
        std::ofstream stream(partial, std::ios::binary | std::ios::trunc);
        if (!stream || !(stream << json::dump(report) << '\n') || !stream.flush())
            throw std::runtime_error("cannot write sweep queue audit");
    }
    std::error_code error;
#ifdef _WIN32
    if (MoveFileExW(partial.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING)) return;
    error = std::error_code(static_cast<int>(GetLastError()), std::system_category());
#else
    fs::rename(partial, path, error);
    if (!error) return;
#endif
    std::error_code ignored;
    fs::remove(partial, ignored);
    throw fs::filesystem_error("publish sweep queue audit", partial, path, error);
}

std::mutex automaticAudit;  // a scheduler with a local pool and coordinator needs one observer at a time

}  // namespace

json::Value sweepQueueAudit(const fs::path& archiveRoot, bool latest) {
    if (!latest) return core::auditSweepQueue(database(archiveRoot), false);
    const auto path = reportPath(archiveRoot);
    auto report = fs::is_regular_file(path) ? json::load(path.wstring())
        : json::Value::Object{{"schema", "dynsyslab.sweep-queue-overlap/v1"}, {"available", false}};
    try {
        const auto attempt = attemptPath(archiveRoot);
        if (fs::is_regular_file(attempt)) report.at("last_attempt") = json::load(attempt.wstring());
    } catch (const std::exception&) { /* the last successful snapshot is still readable */ }
    return report;
}

struct SweepQueueAuditMonitor::Implementation {
    fs::path root;
    std::mutex lock;
    std::condition_variable wake;
    std::atomic<bool> stopping{};
    std::thread thread;

    explicit Implementation(const fs::path& archiveRoot) : root(archiveRoot), thread([this] { run(); }) {}

    Seconds runPass() {
        std::unique_lock<std::mutex> single(automaticAudit, std::try_to_lock);
        if (!single.owns_lock()) return retry;
        const auto path = reportPath(root);
        std::error_code error;
        const auto modified = fs::last_write_time(path, error);
        if (!error) {
            const auto age = fs::file_time_type::clock::now() - modified;
            if (age >= fs::file_time_type::duration::zero() && age < interval)
                return std::chrono::ceil<Seconds>(interval - age);
        }

        const auto start = Clock::now();
        const double started = std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
        json::Value attempt = json::Value::Object{{"schema", "dynsyslab.sweep-queue-overlap-attempt/v1"},
            {"started_unix_seconds", started}, {"process_id", static_cast<double>(core::currentProcessId())}};
        auto delay = interval;
        try {
            const auto report = core::auditSweepQueue(database(root), true, [&] { return stopping.load(); });
            if (stopping) return interval;
            const auto state = report.at("state").string("unavailable");
            attempt.at("state") = state;
            if (!report.at("detail").isNull()) attempt.at("detail") = report.at("detail");
            if (state == "busy" || state == "interrupted") delay = retry;
            if (report.at("available").boolean()) publish(path, report);
        } catch (const fs::filesystem_error& failure) {
            attempt.at("state") = "io_failed";
            attempt.at("detail") = failure.what();
            delay = retry;
        } catch (const std::exception& failure) {
            attempt.at("state") = "failed";
            attempt.at("detail") = failure.what();
        }
        if (!stopping) {
            attempt.at("elapsed_seconds") = std::chrono::duration<double>(Clock::now() - start).count();
            attempt.at("next_check_seconds") = static_cast<double>(delay.count());
            try { publish(attemptPath(root), attempt); }
            catch (const std::exception&) { /* do not invalidate the last successful report */ }
        }
        return delay;
    }

    void run() {
#ifdef _WIN32
        const auto priority = GetPriorityClass(GetCurrentProcess());
        // An already below-normal coordinator needs no extra I/O throttling.
        (void)SetThreadPriority(GetCurrentThread(), priority == BELOW_NORMAL_PRIORITY_CLASS || priority == IDLE_PRIORITY_CLASS
            ? THREAD_PRIORITY_NORMAL : THREAD_PRIORITY_BELOW_NORMAL);
#elif defined(__linux__)
        (void)nice(5);
#endif
        std::unique_lock<std::mutex> guard(lock);
        Seconds delay(15);  // let initial recovery and worker startup settle
        while (!wake.wait_for(guard, delay, [&] { return stopping.load(); })) {
            guard.unlock();
            try { delay = runPass(); }
            catch (const std::exception&) { delay = interval; }
            guard.lock();
        }
    }
};

SweepQueueAuditMonitor::SweepQueueAuditMonitor(const fs::path& archiveRoot, bool enabled) {
    if (enabled) implementation_ = std::make_unique<Implementation>(archiveRoot);
}

SweepQueueAuditMonitor::~SweepQueueAuditMonitor() { stop(); }

void SweepQueueAuditMonitor::stop() {
    if (!implementation_ || !implementation_->thread.joinable()) return;
    {
        std::lock_guard<std::mutex> guard(implementation_->lock);
        implementation_->stopping = true;
    }
    implementation_->wake.notify_all();
    implementation_->thread.join();
}

}  // namespace dynsyslab::workflow
