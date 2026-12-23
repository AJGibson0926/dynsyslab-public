// Sweep status files (dynsyslab.sweep-status/v1) and running-chunk heartbeats (Sweep.hpp).
// The writer reads the campaign registry, lists the published chunk archives, reads the small
// heartbeat files of running chunks and, for unpublished chunks only, the job records; it never
// holds a database transaction. One writer at a time per sweep (an exclusive lock file deleted on
// close); the document is replaced atomically.
#include <dynsyslab/workflow/Sweep.hpp>
#include "JobDefaults.hpp"

#include "SweepDesign.hpp"
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/Hierarchy.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <iomanip>
#include <sstream>
#include <ctime>
#include <map>
#include <set>
#include <memory>
#include <utility>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;
using core::JobStatus;

double secondsSinceEpoch(const std::string& utc) {
    std::tm parts{};
    std::istringstream in(utc);
    in >> std::get_time(&parts, "%Y-%m-%dT%H:%M:%S");
    if (in.fail()) return -1.0;
#ifdef _WIN32
    return static_cast<double>(_mkgmtime(&parts));
#else
    return static_cast<double>(timegm(&parts));
#endif
}

double nowSeconds() {
    return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

json::Value readJson(const fs::path& path) {
    try { if (fs::is_regular_file(path)) return json::load(path.wstring()); }
    catch (const std::exception&) { /* a file being replaced is read on the next poll */ }
    return {};
}

// Exclusive writer lock: created new, removed when released (on Windows also when the process dies).
class WriterLock {
public:
    explicit WriterLock(const fs::path& path) : path_(path) {
#ifdef _WIN32
        handle_ = CreateFileW(path.c_str(), GENERIC_WRITE, 0, nullptr, CREATE_NEW,
                              FILE_ATTRIBUTE_TEMPORARY | FILE_FLAG_DELETE_ON_CLOSE, nullptr);
        held_ = handle_ != INVALID_HANDLE_VALUE;
#else
        std::error_code ignored;
        const auto written = fs::last_write_time(path, ignored);
        if (!ignored && fs::file_time_type::clock::now() - written > std::chrono::seconds(60)) fs::remove(path, ignored);
        descriptor_ = ::open(path.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0644);
        held_ = descriptor_ >= 0;
#endif
    }
    ~WriterLock() {
#ifdef _WIN32
        if (held_) CloseHandle(handle_);
#else
        if (held_) { ::close(descriptor_); std::error_code ignored; fs::remove(path_, ignored); }
#endif
    }
    WriterLock(const WriterLock&) = delete;
    WriterLock& operator=(const WriterLock&) = delete;
    bool held() const { return held_; }
private:
    fs::path path_;
    bool held_{false};
#ifdef _WIN32
    HANDLE handle_{INVALID_HANDLE_VALUE};
#else
    int descriptor_{-1};
#endif
};

struct Range { std::size_t first{}, last{}; };

std::string chunkKey(std::size_t first, std::size_t count) {
    char name[48];
    std::snprintf(name, sizeof(name), "%06zu-%06zu", first, first + count - 1);
    return name;
}

bool waiting(JobStatus status) {
    return status == JobStatus::queued || status == JobStatus::paused || status == JobStatus::reserved;
}

json::Value computeStatus(const fs::path& root, const std::string& id, const json::Value& previous) {
    const auto database = root / L"job_manager" / L"state.sqlite";
    core::CampaignRegistry registry(database);
    const auto plan = registry.plan(id);
    if (!plan) throw std::invalid_argument("sweep is not registered: " + id);
    const auto planned = json::parse(plan->planJson);
    const auto folder = core::sweepDirectory(root, id);
    const std::size_t total = plan->pointCount;

    // Published results: the chunk archives on disk (immutable; their names give their points).
    std::vector<bool> covered(total, false);
    json::Value::Array results;
    std::size_t done = 0;
    // A point is done when the point store holds every one of its orbits, computed by this sweep or
    // reused from another; results lists every chunk archive holding them (relative to this folder).
    const auto members = core::SweepPointIndex(database).members(id);
    std::size_t orbitsKnown = 0, orbitsReused = 0;
    if (!members.empty()) {
        std::vector<bool> complete(total, true);
        std::set<std::string> files;
        for (const auto& [member, record] : members) {
            if (member.point >= total) continue;
            if (!record) { complete[member.point] = false; continue; }
            ++orbitsKnown;
            if (record->sweepId != id) ++orbitsReused;
            files.insert(record->chunkPath);
        }
        for (std::size_t point = 0; point < total; ++point)
            if (complete[point]) { covered[point] = true; ++done; }
        // Several orbits share each immutable archive. Resolve each path once rather
        // than doing filesystem lookups for every orbit on every status refresh.
        std::set<std::string> relativeFiles;
        for (const auto& file : files)
            relativeFiles.insert(fs::relative(root / fs::u8path(file), folder).generic_u8string());
        for (const auto& file : relativeFiles) results.emplace_back(file);
    }
    for (const auto& file : members.empty() ? core::sweepChunkFiles(folder) : std::vector<fs::path>{}) {
        const auto range = core::parseSweepChunkFileName(file.filename().u8string());
        results.emplace_back("chunks/" + file.filename().u8string());
        for (std::size_t point = range->first; point <= range->second && point < total; ++point)
            if (!covered[point]) { covered[point] = true; ++done; }
    }

    std::map<std::string, double> counts;
    json::Value::Array workers, problems;
    std::size_t inProgress = 0, running = 0, alive = 0, waitingChunks = 0, failedChunks = 0;
    std::unique_ptr<core::JobStore> store;
    const auto host = core::currentHost();
    const double now = nowSeconds();
    const auto chunks = registry.chunks(id);
    for (const auto& chunk : chunks) {
        bool complete = chunk.pointCount > 0;
        for (std::size_t point = chunk.firstPoint; point < chunk.firstPoint + chunk.pointCount && point < total; ++point)
            complete = complete && covered[point];
        if (complete) { counts["done"] += 1; continue; }
        if (chunk.jobId.empty()) { counts["unscheduled"] += 1; ++failedChunks; continue; }
        if (!store) store = std::make_unique<core::JobStore>(database);
        const auto job = store->findSummary(chunk.jobId);  // the status needs no manifest
        if (!job) { counts["missing_job"] += 1; ++failedChunks; continue; }
        const auto status = job->status;
        counts[core::jobStatusName(status)] += 1;
        const auto key = chunkKey(chunk.firstPoint, chunk.pointCount);
        if (status == JobStatus::running) {
            ++running;
            const auto beat = readJson(folder / L"running" / core::wide(key + ".json"));
            const double beatTime = std::max(secondsSinceEpoch(beat.at("heartbeat_utc").string()),
                                             secondsSinceEpoch(job->updatedUtc));
            const double age = beatTime > 0 ? std::max(0.0, now - beatTime) : -1.0;
            const bool local = job->processId && job->host == host;
            const bool isAlive = local ? core::processAlive(job->processId) : (age >= 0 && age <= 120.0);
            alive += isAlive ? 1 : 0;
            const double pointsDone = beat.at("points_done").number(0.0);
            inProgress += static_cast<std::size_t>(pointsDone);
            workers.emplace_back(json::Value::Object{{"job_id", job->id}, {"worker", job->worker},
                {"host", job->host}, {"process_id", static_cast<double>(job->processId)}, {"alive", isAlive},
                {"chunk", json::Value(json::Value::Array{static_cast<double>(chunk.firstPoint),
                                                         static_cast<double>(chunk.firstPoint + chunk.pointCount - 1)})},
                {"points_done", pointsDone}, {"point_count", static_cast<double>(chunk.pointCount)},
                {"current_point_fraction", beat.at("current_fraction").number(0.0)},
                {"heartbeat_utc", beat.at("heartbeat_utc").string(job->updatedUtc)},
                {"heartbeat_age_seconds", age}, {"attempts", static_cast<double>(job->attempts)},
                {"retry_limit", static_cast<double>(job->retryLimit)}});
        } else if (waiting(status)) {
            ++waitingChunks;
        } else {
            ++failedChunks;  // failed, cancelled, quarantined, or completed without its archive
            problems.emplace_back("points " + key + ": " + core::jobStatusName(status)
                                  + (job->message.empty() ? std::string{} : ": " + job->message));
        }
    }
    std::string state = done >= total ? "completed"
        : running ? (alive ? "running" : "stalled")
        : waitingChunks ? "queued" : failedChunks ? "failed"
        : "incomplete";  // every submitted chunk is done but the plan has more: submission was cut short (resume submits them)

    const double created = secondsSinceEpoch(plan->createdUtc);
    const double elapsed = created > 0 ? std::max(0.0, now - created) : 0.0;
    json::Value eta;  // extrapolated from the mean rate since submission
    // Reused orbits cost nothing: the rate is that of the orbits this sweep computed.
    const std::size_t computedOrbits = orbitsKnown - orbitsReused;
    if (!members.empty() && done < total) {
        if (computedOrbits > 0 && elapsed > 0)
            eta = elapsed * static_cast<double>(members.size() - orbitsKnown) / static_cast<double>(computedOrbits);
    } else if (done > 0 && done < total && elapsed > 0) eta = elapsed * static_cast<double>(total - done) / done;
    else if (done >= total) eta = 0.0;
    json::Value::Object chunkCounts{{"total", static_cast<double>(chunks.size())}};
    for (const auto& [name, value] : counts) chunkCounts[name] = value;

    json::Value description;
    try {
        description = detail::sweepDescription(planned);
        const auto keys = detail::sweepKeyContext(planned);
        description.at("starts") = static_cast<double>(keys.startCount);
        description.at("settings_key") = keys.settingsKey;
    } catch (const std::exception&) {}
    // The counter rises only when this content changes, so a reader redraws only for new results.
    json::Value::Array progress;
    for (const auto& worker : workers)
        progress.emplace_back(json::Value::Array{worker.at("job_id"), worker.at("points_done"), worker.at("alive")});
    const auto content = json::dump(json::Value(json::Value::Object{{"state", state}, {"done", static_cast<double>(done)},
        {"chunks", json::Value(chunkCounts)}, {"results", json::Value(results)}, {"workers", json::Value(progress)}}));
    const auto fingerprint = core::stableIdentifier(content);
    double counter = previous.at("update_counter").number(0.0);
    if (previous.at("fingerprint").string() != fingerprint) counter += 1.0;

    return json::Value(json::Value::Object{{"schema", core::kSweepStatusSchema}, {"sweep_id", id},
        {"campaign_id", id}, {"label", plan->label}, {"kind", plan->kind}, {"state", state},
        {"update_counter", counter}, {"fingerprint", fingerprint},
        {"last_update_utc", detail::isoUtcNow()}, {"created_utc", plan->createdUtc},
        {"elapsed_seconds", elapsed}, {"eta_seconds", eta},
        {"points", json::Value::Object{{"total", static_cast<double>(total)}, {"done", static_cast<double>(done)},
                                       {"in_progress", static_cast<double>(inProgress)}}},
        {"orbits", json::Value::Object{{"total", static_cast<double>(members.size())},
            {"known", static_cast<double>(orbitsKnown)}, {"reused", static_cast<double>(orbitsReused)},
            {"computed", static_cast<double>(computedOrbits)}}},
        {"chunks", json::Value(std::move(chunkCounts))}, {"workers", json::Value(std::move(workers))},
        {"results", json::Value(std::move(results))}, {"problems", json::Value(std::move(problems))},
        {"sweep", description}, {"archive_root", fs::absolute(root).generic_u8string()},
        {"status_interval_seconds", planned.at("campaign").at("sweep").at("status_interval_seconds").number(jobDefault("sweep-status.status_interval_seconds"))}});
}

}  // namespace

json::Value refreshSweepStatus(const fs::path& archiveRoot, const std::string& sweepId, bool force) {
    const auto path = core::sweepStatusPath(archiveRoot, sweepId);
    auto previous = readJson(path);
    const double interval = std::as_const(previous).at("status_interval_seconds").number(jobDefault("sweep-status.status_interval_seconds"));
    const double last = secondsSinceEpoch(std::as_const(previous).at("last_update_utc").string());
    if (!force && last > 0 && nowSeconds() - last < interval) return previous;
    std::error_code ignored;
    fs::create_directories(path.parent_path(), ignored);
    std::unique_ptr<WriterLock> lock;
    for (int attempt = 0; attempt < (force ? 100 : 1); ++attempt) {  // a forced write waits up to ~2.5 s
        lock = std::make_unique<WriterLock>(path.parent_path() / L"status.lock");
        if (lock->held()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }
    if (!lock->held()) return previous;
    previous = readJson(path);  // another writer may have finished meanwhile
    auto status = computeStatus(archiveRoot, sweepId, previous);
    detail::atomicTextFile(path, json::dump(status) + "\n");
    return status;
}

std::string resolveSweepId(const fs::path& archiveRoot, const std::string& idOrPath) {
    const auto candidate = fs::u8path(idOrPath);
    if (candidate.extension() == L".json" || fs::is_regular_file(candidate)) {
        const auto document = readJson(candidate);
        if (document.at("schema").string() != core::kSweepStatusSchema)
            throw std::invalid_argument("not a sweep status file: " + idOrPath);
        return document.at("sweep_id").string();
    }
    if (fs::is_directory(candidate) && fs::is_regular_file(candidate / L"status.json"))
        return resolveSweepId(archiveRoot, (candidate / L"status.json").u8string());
    return idOrPath;
}

json::Value sweepStatus(const fs::path& archiveRoot, const std::string& idOrPath) {
    auto root = archiveRoot;
    const auto candidate = fs::u8path(idOrPath);
    if (candidate.extension() == L".json") {
        // A status file names its own archive root, so it can be refreshed from anywhere.
        const auto document = readJson(candidate);
        if (!document.at("archive_root").string().empty()) root = fs::u8path(document.at("archive_root").string());
    }
    return refreshSweepStatus(root, resolveSweepId(archiveRoot, idOrPath), true);
}

std::size_t refreshActiveSweeps(const fs::path& archiveRoot) {
    std::size_t examined = 0;
    std::error_code error;
    const auto folder = archiveRoot / L"sweeps";
    if (!fs::is_directory(folder, error)) return 0;
    for (const auto& entry : fs::directory_iterator(folder, error)) {
        const auto status = readJson(entry.path() / L"status.json");
        if (status.isNull() || status.at("state").string() == "completed") continue;
        ++examined;
        try { (void)refreshSweepStatus(archiveRoot, status.at("sweep_id").string()); }
        catch (const std::exception&) { /* a damaged sweep must not stop the queue */ }
    }
    return examined;
}

json::Value sweepList(const fs::path& archiveRoot) {
    json::Value::Array sweeps;
    std::error_code error;
    const auto folder = archiveRoot / L"sweeps";
    if (fs::is_directory(folder, error))
        for (const auto& entry : fs::directory_iterator(folder, error)) {
            const auto path = entry.path() / L"status.json";
            const auto status = readJson(path);
            if (status.isNull()) continue;
            sweeps.emplace_back(json::Value::Object{{"sweep_id", status.at("sweep_id")}, {"label", status.at("label")},
                {"state", status.at("state")}, {"points", status.at("points")},
                {"last_update_utc", status.at("last_update_utc")}, {"status_file", path.generic_u8string()}});
        }
    return json::Value::Object{{"schema", "dynsyslab.sweep-list/v1"}, {"sweeps", json::Value(std::move(sweeps))}};
}

bool sweepSettled(const json::Value& status) {
    const auto state = status.at("state").string();
    return state == "completed" || state == "failed";
}

namespace detail {

void writeSweepHeartbeat(const fs::path& sweepFolder, std::size_t first, std::size_t count, std::size_t done,
                         double currentFraction) {
    const auto path = sweepFolder / L"running" / core::wide(chunkKey(first, count) + ".json");
    (void)atomicTextFile(path, json::dump(json::Value(json::Value::Object{
        {"schema", "dynsyslab.sweep-heartbeat/v1"}, {"first_point", static_cast<double>(first)},
        {"point_count", static_cast<double>(count)}, {"points_done", static_cast<double>(done)},
        {"current_fraction", currentFraction}, {"process_id", static_cast<double>(core::currentProcessId())},
        {"host", core::currentHost()}, {"heartbeat_utc", isoUtcNow()}})) + "\n", 4);
}

void removeSweepHeartbeat(const fs::path& sweepFolder, std::size_t first, std::size_t count) {
    std::error_code ignored;
    fs::remove(sweepFolder / L"running" / core::wide(chunkKey(first, count) + ".json"), ignored);
}

}  // namespace detail
}  // namespace dynsyslab::workflow
