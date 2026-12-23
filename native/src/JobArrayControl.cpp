// Campaign and sweep control over many jobs at once (cancel, pause, resume, priority), the light
// status probe, and the scheduler's read-only views (readiness, per-array counts) for `queue top`.
#include "JobReadiness.hpp"

#include <ctime>
#include <iomanip>
#include <map>
#include <sstream>

namespace dynsyslab::core {

using namespace jobstore;

namespace {

// UTC time `seconds` ago in the store's timestamp format (lexicographic order = time order).
std::string timestampAgo(double seconds) {
    const std::time_t raw = static_cast<std::time_t>(unixNow() - seconds);
    std::tm utc{};
#ifdef _WIN32
    gmtime_s(&utc, &raw);
#else
    gmtime_r(&raw, &utc);
#endif
    std::ostringstream out; out << std::put_time(&utc, "%Y-%m-%dT%H:%M:%SZ");
    return out.str();
}

// Runs one UPDATE per id inside a single transaction; returns the number of rows changed.
std::size_t updateEach(sqlite3* database, const std::vector<std::string>& ids, const std::string& sql,
                       const std::vector<std::string>& leading, const char* operation) {
    std::size_t changed = 0;
    immediateTransaction(database, [&] {
        Statement update(database, sql, operation);
        for (const auto& id : ids) {
            update.reset();
            for (const auto& text : leading) update.text(text);
            update.text(id).run();
            changed += static_cast<std::size_t>(sqlite3_changes(database));
        }
    });
    return changed;
}

}  // namespace

std::string jobWaitName(JobWait wait) {
    switch (wait) {
    case JobWait::ready: return "ready";
    case JobWait::dependency: return "dependency";
    case JobWait::backoff: return "backoff";
    case JobWait::arrayCap: return "array_cap";
    case JobWait::specClaim: return "spec_claim";
    case JobWait::sweepOverlap: return "sweep_overlap";
    case JobWait::admission: return "admission";
    }
    return "ready";
}

std::optional<std::pair<JobStatus, bool>> JobStore::state(const std::string& id) const {
    Statement query(implementation_->database,
        "SELECT status,pause_requested FROM jobs INDEXED BY jobs_state WHERE id=?", "read job state");
    query.text(id);
    if (!query.row()) return std::nullopt;
    return std::make_pair(parseJobStatus(column(query.get(), 0)), sqlite3_column_int(query.get(), 1) != 0);
}

std::size_t JobStore::cancelJobs(const std::vector<std::string>& ids, const std::string& message) {
    return updateEach(implementation_->database, ids,
        "UPDATE jobs SET status='cancelled',progress=0,pause_requested=0,message=?,updated_utc=? WHERE id=?"
        " AND status IN ('queued','reserved','paused','quarantined','running')",
        {message, timestamp()}, "cancel jobs");
}

std::size_t JobStore::pauseJobs(const std::vector<std::string>& ids) {
    const auto now = timestamp();
    auto changed = updateEach(implementation_->database, ids,
        "UPDATE jobs SET status='paused',progress=0,message='paused before execution',updated_utc=? WHERE id=?"
        " AND status IN ('queued','reserved')", {now}, "pause jobs");
    changed += updateEach(implementation_->database, ids,
        "UPDATE jobs SET pause_requested=1,updated_utc=? WHERE id=? AND status='running' AND pause_requested=0",
        {now}, "request pause");
    return changed;
}

std::size_t JobStore::resumeJobs(const std::vector<std::string>& ids, const std::string& message) {
    return updateEach(implementation_->database, ids,
        "UPDATE jobs SET status='queued',worker='',process_id=0,pause_requested=0,progress=0,attempts=0,"
        "not_before=0,message=?,updated_utc=? WHERE id=? AND status IN ('paused','quarantined','failed','cancelled')",
        {message, timestamp()}, "resume jobs");
}

std::size_t JobStore::setPriority(const std::vector<std::string>& ids, int priority) {
    return updateEach(implementation_->database, ids, "UPDATE jobs SET priority=CAST(? AS INTEGER) WHERE id=?",
        {std::to_string(priority)}, "set job priority");
}

std::size_t JobStore::setWorkerTargets(const std::vector<std::string>& ids, const std::string& targets) {
    return updateEach(implementation_->database, ids, "UPDATE jobs SET worker_targets=? WHERE id=? AND status NOT IN ('running','completed')",
        {targets}, "set job worker targets");
}

std::size_t JobStore::shiftPriority(const std::vector<std::string>& ids, int delta) {
    return updateEach(implementation_->database, ids,
        "UPDATE jobs SET priority=max(-1000000,min(1000000,priority+CAST(? AS INTEGER))) WHERE id=?"
        " AND status NOT IN ('completed','cancelled')", {std::to_string(delta)}, "shift job priority");
}

std::size_t JobStore::retryJobs(const std::vector<std::string>& ids, const std::string& message) {
    return updateEach(implementation_->database, ids,
        "UPDATE jobs SET status='queued',worker='',host='',process_id=0,pause_requested=0,progress=0,attempts=0,"
        "not_before=0,message=?,updated_utc=? WHERE id=? AND status IN ('failed','quarantined')",
        {message, timestamp()}, "retry failed jobs");
}

std::vector<std::string> JobStore::arrayJobIds(const std::string& arrayId) const {
    Statement query(implementation_->database,
        "SELECT id FROM jobs INDEXED BY jobs_array_state WHERE array_id=? ORDER BY rowid", "list array jobs");
    query.text(arrayId);
    std::vector<std::string> ids;
    while (query.row()) ids.push_back(column(query.get(), 0));
    return ids;
}

std::vector<JobReadiness> JobStore::readiness(const AdmissionPolicy& policy) const {
    auto* database = implementation_->database;
    std::vector<JobReadiness> result;
    execute(database, "BEGIN");  // one consistent snapshot, no write lock
    try {
        ReadinessEvaluator evaluator(database, schedulingRows(database, "running"), policy);
        const double now = unixNow();
        for (auto& row : schedulingRows(database, "queued")) {
            decodeDependencies(row);
            JobReadiness item;
            bool impossible = false;
            item.wait = evaluator.evaluate(row.job, now, item.detail, impossible);
            item.job = std::move(row.job);
            result.push_back(std::move(item));
        }
        execute(database, "COMMIT");
    } catch (...) { execute(database, "ROLLBACK"); throw; }
    return result;
}

std::size_t JobStore::replaceManifests(const std::vector<ManifestReplacement>& replacements) {
    auto* database = implementation_->database;
    std::size_t changed = 0;
    immediateTransaction(database, [&] {
        Statement update(database, "UPDATE jobs SET manifest_json=? WHERE id=? AND length(CAST(manifest_json AS BLOB))=?",
                         "replace job manifest");
        for (const auto& item : replacements) {
            update.reset();
            update.text(item.manifestJson).text(item.id).integer(static_cast<long long>(item.expectedLength)).run();
            changed += static_cast<std::size_t>(sqlite3_changes(database));
        }
    });
    return changed;
}

void JobStore::vacuum() { execute(implementation_->database, "VACUUM"); }

std::vector<JobArrayCounts> JobStore::arrayCounts() const {
    auto* database = implementation_->database;
    std::map<std::string, JobArrayCounts> byArray;
    const auto entry = [&](const std::string& id) -> JobArrayCounts& {
        auto& item = byArray[id];
        item.arrayId = id;
        return item;
    };
    {
        Statement query(database, "SELECT array_id,status,COUNT(*),MAX(priority) FROM jobs INDEXED BY jobs_scheduling"
            " GROUP BY array_id,status", "count jobs by array");
        while (query.row()) {
            auto& item = entry(column(query.get(), 0));
            const auto count = static_cast<std::size_t>(sqlite3_column_int64(query.get(), 2));
            const auto status = parseJobStatus(column(query.get(), 1));
            if (status != JobStatus::completed && status != JobStatus::cancelled) {
                const auto priority = sqlite3_column_int(query.get(), 3);
                item.pendingPriority = std::max(item.pendingPriority.value_or(priority), priority);
            }
            switch (status) {
            case JobStatus::queued: item.queued = count; break;
            case JobStatus::running: item.running = count; break;
            case JobStatus::completed: item.completed = count; break;
            case JobStatus::failed: item.failed = count; break;
            case JobStatus::cancelled: item.cancelled = count; break;
            case JobStatus::paused: item.paused = count; break;
            case JobStatus::quarantined: item.quarantined = count; break;
            case JobStatus::reserved: item.reserved = count; break;
            }
        }
    }
    {
        Statement query(database, "SELECT array_id,COUNT(*) FROM jobs WHERE status='cancelled'"
            " AND message LIKE 'dependency %' GROUP BY array_id", "count blocked jobs");
        while (query.row())
            entry(column(query.get(), 0)).blocked = static_cast<std::size_t>(sqlite3_column_int64(query.get(), 1));
    }
    {
        Statement query(database, "SELECT array_id,COUNT(*),SUM(updated_utc>=?) FROM jobs INDEXED BY jobs_finished"
            " WHERE status='completed' AND updated_utc>=? GROUP BY array_id", "count recent completions");
        query.text(timestampAgo(600.0)).text(timestampAgo(3600.0));
        while (query.row()) {
            auto& item = entry(column(query.get(), 0));
            item.completedLastHour = static_cast<std::size_t>(sqlite3_column_int64(query.get(), 1));
            item.completedLast10Minutes = static_cast<std::size_t>(sqlite3_column_int64(query.get(), 2));
        }
    }
    std::vector<JobArrayCounts> result;
    for (auto& [id, item] : byArray) result.push_back(std::move(item));
    return result;
}

}  // namespace dynsyslab::core
