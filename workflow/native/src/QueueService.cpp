// One scheduler per archive root (QueueControl.hpp): an exclusive lock file plus a self-description
// with a heartbeat, so `queue serve`, `sweep serve` and `--detach` can tell whether one already runs.
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/ComputeGuard.hpp>

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#endif

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;

fs::path managerFolder(const fs::path& root) { return root / L"job_manager"; }
fs::path lockPath(const fs::path& root) { return managerFolder(root) / L"scheduler.lock"; }
fs::path infoPath(const fs::path& root) { return managerFolder(root) / L"scheduler.json"; }

double unixSeconds() {
    return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

std::string utc(double seconds) {
    const std::time_t raw = static_cast<std::time_t>(seconds);
    std::tm value{};
#ifdef _WIN32
    gmtime_s(&value, &raw);
#else
    gmtime_r(&raw, &value);
#endif
    std::ostringstream out; out << std::put_time(&value, "%Y-%m-%dT%H:%M:%SZ");
    return out.str();
}

json::Value readInfo(const fs::path& root) {
    try { if (fs::is_regular_file(infoPath(root))) return json::load(infoPath(root).wstring()); }
    catch (const std::exception&) { /* being replaced; read again on the next probe */ }
    return {};
}

void writeInfo(const fs::path& root, const json::Value& info) {
    const auto partial = infoPath(root).wstring() + L".partial";
    { std::ofstream out(fs::path(partial), std::ios::binary | std::ios::trunc); out << json::dump(info) << '\n'; }
    std::error_code ignored;
    fs::rename(partial, infoPath(root), ignored);
}

}  // namespace

struct SchedulerLease::Implementation {
    fs::path root;
    json::Value info;
#ifdef _WIN32
    HANDLE handle{INVALID_HANDLE_VALUE};
#else
    int descriptor{-1};
#endif
    bool held{false};
    ~Implementation() {
        std::error_code ignored;
        if (held) fs::remove(infoPath(root), ignored);  // never another scheduler's description
#ifdef _WIN32
        if (handle != INVALID_HANDLE_VALUE) CloseHandle(handle);  // deletes the lock file
#else
        if (descriptor >= 0) { fs::remove(lockPath(root), ignored); ::close(descriptor); }
#endif
    }
};

SchedulerLease::SchedulerLease(std::unique_ptr<Implementation> implementation)
    : implementation_(std::move(implementation)) {}
SchedulerLease::~SchedulerLease() = default;

std::unique_ptr<SchedulerLease> SchedulerLease::acquire(const fs::path& archiveRoot) {
    fs::create_directories(managerFolder(archiveRoot));
    auto implementation = std::make_unique<Implementation>();
    implementation->root = archiveRoot;
    // A few tries: a scheduler that is exiting releases the lock a moment later.
    for (int attempt = 0; attempt < 3; ++attempt) {
#ifdef _WIN32
        // No sharing, deleted on close: the file exists only while a process holds it (a stale file left
        // by a power loss is opened and taken over).
        implementation->handle = CreateFileW(lockPath(archiveRoot).c_str(), GENERIC_WRITE, 0, nullptr, OPEN_ALWAYS,
                                             FILE_ATTRIBUTE_TEMPORARY | FILE_FLAG_DELETE_ON_CLOSE, nullptr);
        if (implementation->handle != INVALID_HANDLE_VALUE) break;
#else
        implementation->descriptor = ::open(lockPath(archiveRoot).c_str(), O_CREAT | O_RDWR, 0644);
        if (implementation->descriptor >= 0 && ::flock(implementation->descriptor, LOCK_EX | LOCK_NB) == 0) break;
        if (implementation->descriptor >= 0) { ::close(implementation->descriptor); implementation->descriptor = -1; }
#endif
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
    }
#ifdef _WIN32
    if (implementation->handle == INVALID_HANDLE_VALUE) return nullptr;
#else
    if (implementation->descriptor < 0) return nullptr;
#endif
    implementation->held = true;
    return std::unique_ptr<SchedulerLease>(new SchedulerLease(std::move(implementation)));
}

void SchedulerLease::publish(std::size_t workers, const core::AdmissionPolicy& admission) {
    const double now = unixSeconds();
    implementation_->info = json::Value::Object{{"schema", "dynsyslab.queue-scheduler/v1"},
        {"process_id", static_cast<double>(core::currentProcessId())}, {"host", core::currentHost()},
        {"workers", static_cast<double>(workers)},
        {"admission", json::Value::Object{{"max_running", static_cast<double>(admission.maxRunning)},
            {"pool_threads", static_cast<double>(admission.maxThreads)},
            {"pool_memory_mib", static_cast<double>(admission.maxMemoryBytes) / (1024.0 * 1024.0)}}},
        {"started_utc", utc(now)}, {"heartbeat_utc", utc(now)}, {"heartbeat_unix", now},
        {"lock", lockPath(implementation_->root).generic_u8string()}};
    writeInfo(implementation_->root, implementation_->info);
}

void SchedulerLease::heartbeat() {
    const double now = unixSeconds();
    implementation_->info.at("heartbeat_utc") = utc(now);
    implementation_->info.at("heartbeat_unix") = now;
    writeInfo(implementation_->root, implementation_->info);
}

json::Value schedulerInfo(const fs::path& archiveRoot) {
    auto info = readInfo(archiveRoot);
    bool alive = false;
    if (!info.isNull() && fs::exists(lockPath(archiveRoot))) {
        const auto pid = static_cast<std::uint64_t>(info.at("process_id").number(0.0));
        const double age = unixSeconds() - info.at("heartbeat_unix").number(0.0);
        alive = info.at("host").string() == core::currentHost() ? core::processAlive(pid) : age < 120.0;
        info.at("heartbeat_age_seconds") = age;
    }
    if (info.isNull()) info = json::Value::Object{{"schema", "dynsyslab.queue-scheduler/v1"}};
    info.at("alive") = alive;
    info.at("archive_root") = fs::absolute(archiveRoot).generic_u8string();
    return info;
}

std::size_t schedulerWorkers(std::size_t requested, const core::AdmissionPolicy& admission) {
    std::size_t workers = clampComputeWorkers(requested);  // half the cores by default, never above cores - 2
    if (admission.maxRunning) workers = std::min(workers, admission.maxRunning);
    if (admission.maxThreads) workers = std::min(workers, admission.maxThreads);
    return std::max<std::size_t>(1, workers);
}

}  // namespace dynsyslab::workflow
