// Claim-time scheduling for the native job store: dependency conditions, job-array caps,
// spec claims and admission (Slurm semantics; Yoo, Jette & Grondona 2003), retry backoff, priorities
// and fair share across job arrays (Kay & Lauder 1988, CACM 31(1):44-55), plus the pause watchdog
// that quarantines workers which never acknowledge a pause. The rules themselves: JobReadiness.cpp.
#include "JobReadiness.hpp"

#include <algorithm>
#include <cerrno>
#include <cstdlib>
#include <map>
#include <string_view>
#include <tuple>
#include <stdexcept>
#include <unordered_map>

#ifdef _WIN32
#include <windows.h>
#else
#include <csignal>
#include <unistd.h>
#endif

namespace dynsyslab::core {

using namespace jobstore;

namespace {

std::unique_ptr<Statement> smallerSweepChunks(sqlite3* database,
                                              const std::vector<SchedulingRow>& queued) {
    // Normal jobs, or a single queued array, have no other campaign to defer to.
    std::string_view firstArray;
    bool multipleArrays = false;
    for (const auto& row : queued) {
        if (row.job.arrayId.empty()) continue;
        if (firstArray.empty()) firstArray = row.job.arrayId;
        else if (row.job.arrayId != firstArray) {
            multipleArrays = true;
            break;
        }
    }
    if (!multipleArrays) return {};
    Statement schema(database,
        "SELECT count(*) FROM sqlite_master WHERE type='table'"
        " AND name IN ('campaign_plans','campaign_chunks','sweep_members','sweep_points')",
        "check sweep scheduling tables");
    if (!schema.row() || sqlite3_column_int(schema.get(), 0) != 4) return {};

    // Keep the joins in order: the selected chunk and its point range bound the
    // lookup, then each unpublished key finds its exact matches through the orbit index.
    // A campaign partitions its points into disjoint chunks. Seek directly to the last
    // chunk start at or before the peer instead of scanning every preceding chunk.
    return std::make_unique<Statement>(database,
        "SELECT DISTINCT peer_chunk.job_id FROM campaign_chunks chunk"
        " CROSS JOIN campaign_plans plan"
        " CROSS JOIN sweep_members member"
        " CROSS JOIN sweep_members peer"
        " CROSS JOIN campaign_plans peer_plan"
        " CROSS JOIN campaign_chunks peer_chunk"
        " CROSS JOIN jobs peer_job"
        " WHERE chunk.job_id=?1 AND plan.id=chunk.campaign_id"
        " AND member.sweep_id=chunk.campaign_id"
        " AND member.point>=chunk.first_point AND member.point<chunk.first_point+chunk.point_count"
        " AND NOT EXISTS (SELECT 1 FROM sweep_points p WHERE p.orbit_key=member.orbit_key)"
        " AND peer.orbit_key=member.orbit_key AND peer.sweep_id<>chunk.campaign_id"
        " AND peer_plan.id=peer.sweep_id AND peer_plan.point_count<plan.point_count"
        " AND peer_chunk.campaign_id=peer.sweep_id"
        " AND peer_chunk.first_point=(SELECT bound.first_point FROM campaign_chunks bound"
        " WHERE bound.campaign_id=peer.sweep_id AND bound.first_point<=peer.point"
        " ORDER BY bound.first_point DESC LIMIT 1)"
        " AND peer.point<peer_chunk.first_point+peer_chunk.point_count"
        " AND peer_job.id=peer_chunk.job_id AND peer_job.status='queued'",
        "find smaller queued sweeps sharing unpublished orbits");
}

}  // namespace

std::string dependencyConditionName(DependencyCondition condition) {
    switch (condition) {
    case DependencyCondition::afterok: return "afterok";
    case DependencyCondition::afterany: return "afterany";
    case DependencyCondition::afternotok: return "afternotok";
    case DependencyCondition::aftercorr: return "aftercorr";
    }
    return "afterok";
}

DependencyCondition parseDependencyCondition(const std::string& value) {
    for (const auto condition : {DependencyCondition::afterok, DependencyCondition::afterany,
                                 DependencyCondition::afternotok, DependencyCondition::aftercorr})
        if (dependencyConditionName(condition) == value) return condition;
    throw std::invalid_argument("dependency condition must be afterok, afterany, afternotok or aftercorr");
}

DependencyState dependencyState(DependencyCondition condition, std::optional<JobStatus> status) {
    if (!status) return DependencyState::impossible;  // the named job does not exist
    const bool ok = *status == JobStatus::completed;
    const bool notOk = *status == JobStatus::failed || *status == JobStatus::cancelled
        || *status == JobStatus::quarantined;
    switch (condition) {
    case DependencyCondition::afterok:
    case DependencyCondition::aftercorr:
        return ok ? DependencyState::satisfied
                  : notOk ? DependencyState::impossible : DependencyState::waiting;
    case DependencyCondition::afterany:
        return ok || notOk ? DependencyState::satisfied : DependencyState::waiting;
    case DependencyCondition::afternotok:
        return notOk ? DependencyState::satisfied
                     : ok ? DependencyState::impossible : DependencyState::waiting;
    }
    return DependencyState::waiting;
}

std::string admissionDenial(const JobResources& candidate, const std::vector<JobRecord>& running,
                            const AdmissionPolicy& policy) {
    if (policy.maxRunning && running.size() >= policy.maxRunning) return "max_running";
    std::size_t threads = std::max<std::size_t>(1, candidate.threads);
    std::size_t memory = candidate.memoryBytes;
    for (const auto& job : running) {
        threads += std::max<std::size_t>(1, job.resources.threads);
        memory += job.resources.memoryBytes;
    }
    // A single job larger than the whole pool is still admitted when nothing else runs, so a
    // limit never deadlocks the queue; the job's own limits enforce it during execution.
    if (running.empty()) return {};
    if (policy.maxThreads && threads > policy.maxThreads) return "max_threads";
    if (policy.maxMemoryBytes && memory > policy.maxMemoryBytes) return "max_memory";
    return {};
}

std::optional<JobRecord> JobStore::claimNext(const std::string& worker,
                                             const AdmissionPolicy& policy,
                                             std::uint64_t processId) {
    auto* database = implementation_->database;
    std::optional<JobRecord> chosen;
    auto hostKey = std::string("local");
    if (worker.rfind("remote:", 0) == 0) {
        hostKey = worker.substr(7, worker.find('/', 7) - 7);
        for (auto& ch : hostKey) if (ch >= 'A' && ch <= 'Z') ch = char(ch - 'A' + 'a');
    }
    const auto workerKey = "," + hostKey + ",";
    immediateTransaction(database, [&] {
        // Every rule reads the scheduling index only (JobReadiness.hpp); no manifest is read except
        // the chosen job's, so the write lock is held for milliseconds even when manifests are large.
        auto queued = schedulingRows(database, "queued");  // priority, then submission order
        if (queued.empty()) return;
        ReadinessEvaluator evaluator(database, schedulingRows(database, "running"), policy);
        const double now = unixNow();
        std::vector<std::pair<std::string, std::string>> impossible;
        const auto overlap = smallerSweepChunks(database, queued);
        std::unordered_map<std::string_view, SchedulingRow*> queuedById;
        std::unordered_map<std::string_view, bool> checked;
        if (overlap) {
            queuedById.reserve(queued.size());
            for (auto& row : queued) queuedById.emplace(row.job.id, &row);
        }
        const auto ready = [&](SchedulingRow& row) {
            if (const auto previous = checked.find(row.job.id); previous != checked.end())
                return previous->second;
            if (!row.job.workerTargets.empty()
                && ("," + row.job.workerTargets + ",").find(workerKey) == std::string::npos) return false;
            if (policy.accept && !policy.accept(row.job)) return false;  // e.g. remote leases: sweep chunks only
            decodeDependencies(row);
            std::string detail;
            bool never = false;
            const auto wait = evaluator.evaluate(row.job, now, detail, never);
            if (never) impossible.emplace_back(row.job.id, detail);
            if (overlap) checked.emplace(row.job.id, wait == JobWait::ready);
            return wait == JobWait::ready;
        };
        const auto waitsForSmallerSweep = [&](const SchedulingRow& row) {
            if (!overlap || row.job.arrayId.empty()) return false;
            overlap->reset();
            overlap->text(row.job.id);
            while (overlap->row()) {
                const auto peer = queuedById.find(column(overlap->get(), 0));
                // Only an executable peer can reserve work. Strictly decreasing plan sizes and
                // normal dependency checks avoid cycles and let the array find another ready chunk.
                if (peer != queuedById.end() && ready(*peer->second)) return true;
            }
            return false;
        };
        std::map<std::string, const SchedulingRow*> heads;  // first ready job of each job array
        for (auto& row : queued) {
            // Only each array's first ready job can be chosen (fair share compares arrays), so the rest
            // of an array is not evaluated once it has one: a claim reads the dependencies of a few rows
            // per array instead of every queued row. A job whose dependency failed is cancelled when its
            // array reaches it (and `queue top` reports it as waiting on that dependency until then).
            if (heads.count(row.job.arrayId)) continue;
            if (ready(row) && !waitsForSmallerSweep(row)) heads.emplace(row.job.arrayId, &row);
        }
        if (overlap) overlap->reset();
        for (const auto& [id, reason] : impossible) setStatus(database, id, JobStatus::cancelled, reason, 0.0);
        // Deterministic choice: highest priority, then the array (campaign) with the fewest running jobs
        // (fair share: continuation chains of several sweeps interleave), then the oldest job.
        const SchedulingRow* best = nullptr;
        const auto key = [&](const SchedulingRow* row) {
            return std::make_tuple(-row->job.priority, evaluator.runningIn(row->job.arrayId), row->rowid);
        };
        for (const auto& [array, row] : heads)
            if (!best || key(row) < key(best)) best = row;
        if (!best) return;
        chosen = select(database, "WHERE id=?", {best->job.id}).front();  // with its manifest
        const std::string stamp = timestamp();
        Statement(database,
            "UPDATE jobs SET status='running',worker=?,attempts=attempts+1,updated_utc=?,"
            "process_id=?,host=?,pause_requested=0 WHERE id=? AND status='queued'", "claim job")
            .text(worker).text(stamp).integer(static_cast<long long>(processId))
            .text(processId ? currentHost() : std::string{}).text(chosen->id).run();
        chosen->status = JobStatus::running; chosen->worker = worker;
        chosen->updatedUtc = stamp; ++chosen->attempts; chosen->processId = processId;
    });
    return chosen;
}

std::vector<WatchdogFinding> JobStore::watchPausedJobs(double graceSeconds) {
    auto* database = implementation_->database;
    std::vector<WatchdogFinding> findings;
    Statement query(database,
        std::string("SELECT ") + columns + ",(julianday('now')-julianday(updated_utc))*86400.0"
        " FROM jobs WHERE status='running' AND pause_requested=1", "query paused jobs");
    std::vector<std::pair<JobRecord, double>> rows;
    while (query.row())
        rows.emplace_back(record(query.get()), sqlite3_column_double(query.get(), 26));  // after `columns`
    const auto host = currentHost();
    for (const auto& [job, age] : rows) {
        WatchdogFinding finding;
        finding.job = job.id; finding.heartbeatAgeSeconds = age;
        // A worker on another host cannot be probed here; only its heartbeat is judged.
        const bool local = job.processId && job.host == host;
        finding.workerAlive = local ? processAlive(job.processId) : age <= graceSeconds;
        if (local && !finding.workerAlive) finding.classification = "exited_without_acknowledgement";
        else if (age > graceSeconds) finding.classification = "rogue_suspected";
        else finding.classification = "finishing_current_work";
        if (finding.classification != "finishing_current_work") {
            // Quarantine, not requeue: a live rogue worker must not be duplicated.
            setStatus(database, job.id, JobStatus::quarantined,
                      "pause watchdog: " + finding.classification, 0.0);
            finding.quarantined = true;
        }
        findings.push_back(std::move(finding));
    }
    return findings;
}

std::size_t JobStore::recoverOrphans(std::size_t extraAttempts) {
    auto* database = implementation_->database;
    std::vector<JobRecord> rows;
    {
        Statement query(database, std::string("SELECT ") + columns
            + " FROM jobs WHERE status='running' AND process_id<>0 AND host=?", "query running jobs");
        query.text(currentHost());
        while (query.row()) rows.push_back(record(query.get()));
    }
    std::size_t recovered = 0;
    for (const auto& job : rows) {
        if (processAlive(job.processId)) continue;
        // The worker died (crash, kill, reboot): not the job's fault, so requeue it, but a job
        // whose worker keeps dying is failed after retry_limit + extraAttempts attempts.
        if (job.attempts <= job.retryLimit + extraAttempts) {
            Statement(database,
                "UPDATE jobs SET status='queued',worker='',process_id=0,progress=0,message=?,"
                "updated_utc=? WHERE id=? AND status='running' AND process_id=?", "requeue orphaned job")
                .text("requeued: worker process " + std::to_string(job.processId) + " exited")
                .text(timestamp()).text(job.id).integer(static_cast<long long>(job.processId)).run();
        } else {
            setStatus(database, job.id, JobStatus::failed,
                      "worker process exited on each of " + std::to_string(job.attempts) + " attempts", 0.0);
        }
        recovered += sqlite3_changes(database) > 0 ? 1 : 0;
    }
    return recovered;
}

bool processAlive(std::uint64_t processId) {
    if (!processId) return false;
#ifdef _WIN32
    HANDLE handle = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, FALSE,
                                static_cast<DWORD>(processId));
    if (!handle) return false;
    DWORD code = 0;
    const bool alive = GetExitCodeProcess(handle, &code) && code == STILL_ACTIVE;
    CloseHandle(handle);
    return alive;
#else
    return ::kill(static_cast<pid_t>(processId), 0) == 0 || errno == EPERM;
#endif
}

std::uint64_t currentProcessId() {
#ifdef _WIN32
    return GetCurrentProcessId();
#else
    return static_cast<std::uint64_t>(::getpid());
#endif
}

std::string currentHost() {
#ifdef _WIN32
    wchar_t name[MAX_COMPUTERNAME_LENGTH + 1]{};
    DWORD size = MAX_COMPUTERNAME_LENGTH + 1;
    if (!GetComputerNameW(name, &size)) return "localhost";
    std::string result;
    for (DWORD index = 0; index < size; ++index) result += static_cast<char>(name[index] & 0x7f);
    return result;
#else
    char name[256]{};
    return gethostname(name, sizeof(name)) == 0 ? std::string(name) : std::string("localhost");
#endif
}

}  // namespace dynsyslab::core
