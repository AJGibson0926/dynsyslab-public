// Claim rules evaluated from the scheduling index (JobReadiness.hpp).
#include "JobReadiness.hpp"

#include <algorithm>
#include <chrono>
#include <iomanip>
#include <sstream>

namespace dynsyslab::core::jobstore {

void ensureSchedulingSchema(sqlite3* database) {
    std::set<std::string> present;
    {
        Statement info(database, "PRAGMA table_info(jobs)", "read job columns");
        while (info.row()) present.insert(column(info.get(), 1));
    }
    const char* added[][2] = {{"priority", "INTEGER NOT NULL DEFAULT 0"},
        {"retry_backoff", "REAL NOT NULL DEFAULT 0"}, {"not_before", "REAL NOT NULL DEFAULT 0"},
        {"worker_targets", "TEXT NOT NULL DEFAULT ''"}};
    for (const auto& item : added)
        if (!present.count(item[0]))
            execute(database, (std::string("ALTER TABLE jobs ADD COLUMN ") + item[0] + ' ' + item[1]).c_str());
    execute(database,
        "CREATE INDEX IF NOT EXISTS jobs_scheduling ON jobs(status,priority,array_id,array_index,"
        "array_max_concurrent,spec_key,threads,memory_bytes,not_before,dependencies,id);"
        "CREATE INDEX IF NOT EXISTS jobs_state ON jobs(id,status,pause_requested);"
        "CREATE INDEX IF NOT EXISTS jobs_array_state ON jobs(array_id,array_index,status);"
        "CREATE INDEX IF NOT EXISTS jobs_finished ON jobs(status,updated_utc,array_id);");
    // On existing archives the JobStore may open before any CampaignRegistry.
    // Install its claim lookup now when the campaign table is already present.
    bool hasCampaignChunks;
    {
        Statement table(database, "SELECT 1 FROM sqlite_master WHERE type='table' AND name='campaign_chunks'",
                        "check campaign chunk scheduling index");
        hasCampaignChunks = table.row();
    }
    if (hasCampaignChunks)
        execute(database, "CREATE INDEX IF NOT EXISTS campaign_chunks_job ON campaign_chunks(job_id);");
}

double unixNow() {
    return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

void decodeDependencies(SchedulingRow& row) {
    if (row.job.dependencies.empty() && !row.dependencies.empty()) row.job.dependencies = jobstore::decodeDependencies(row.dependencies);
}

std::vector<SchedulingRow> schedulingRows(sqlite3* database, const char* status) {
    Statement query(database,
        "SELECT id,priority,array_id,array_index,array_max_concurrent,spec_key,threads,memory_bytes,"
        "not_before,dependencies,rowid,worker_targets FROM jobs INDEXED BY jobs_scheduling WHERE status=?", "read scheduling index");
    query.text(status);
    std::vector<SchedulingRow> rows;
    const auto count = [&](int index) { return static_cast<std::size_t>(sqlite3_column_int64(query.get(), index)); };
    while (query.row()) {
        SchedulingRow row;
        auto& job = row.job;
        job.id = column(query.get(), 0);
        job.status = parseJobStatus(status);
        job.priority = sqlite3_column_int(query.get(), 1);
        job.arrayId = column(query.get(), 2);
        job.arrayIndex = count(3);
        job.arrayMaxConcurrent = count(4);
        job.specKey = column(query.get(), 5);
        job.resources = {count(6), count(7)};
        job.notBefore = sqlite3_column_double(query.get(), 8);
        row.dependencies = column(query.get(), 9);
        row.rowid = sqlite3_column_int64(query.get(), 10);
        job.workerTargets = column(query.get(), 11);
        rows.push_back(std::move(row));
    }
    std::stable_sort(rows.begin(), rows.end(), [](const SchedulingRow& a, const SchedulingRow& b) {
        return a.job.priority != b.job.priority ? a.job.priority > b.job.priority : a.rowid < b.rowid;
    });
    return rows;
}

ReadinessEvaluator::ReadinessEvaluator(sqlite3* database, std::vector<SchedulingRow> running,
                                       const AdmissionPolicy& policy)
    : database_(database), policy_(policy) {
    for (auto& row : running) {
        ++runningByArray_[row.job.arrayId];  // jobs outside arrays share the group ""
        if (!row.job.specKey.empty()) runningSpecs_.insert(row.job.specKey);
        cache_[row.job.id] = JobStatus::running;
        running_.push_back(std::move(row.job));
    }
    if (std::none_of(running_.begin(), running_.end(), [](const auto& job) { return !job.arrayId.empty(); }))
        return;
    Statement schema(database_,
        "SELECT count(*) FROM sqlite_master WHERE type='table'"
        " AND name IN ('campaign_chunks','sweep_members','sweep_points')", "check sweep scheduling tables");
    if (!schema.row() || sqlite3_column_int(schema.get(), 0) != 3) return;
    auto orbits = std::make_unique<Statement>(database_,
        "SELECT m.orbit_key FROM campaign_chunks c JOIN sweep_members m"
        " ON m.sweep_id=c.campaign_id AND m.point>=c.first_point AND m.point<c.first_point+c.point_count"
        " WHERE c.job_id=? AND NOT EXISTS (SELECT 1 FROM sweep_points p WHERE p.orbit_key=m.orbit_key)",
        "find unpublished orbits of a sweep chunk");
    // The claim transaction protects the running set across local and remote workers.
    // Published orbits never block admission because the solver will reuse them.
    for (const auto& job : running_) {
        if (job.arrayId.empty()) continue;
        orbits->reset();
        orbits->text(job.id);
        while (orbits->row()) runningOrbits_.try_emplace(column(orbits->get(), 0), job.id);
    }
    if (!runningOrbits_.empty()) pendingOrbits_ = std::move(orbits);
}

std::size_t ReadinessEvaluator::runningIn(const std::string& arrayId) const {
    const auto found = runningByArray_.find(arrayId);
    return found == runningByArray_.end() ? 0 : found->second;
}

std::optional<JobStatus> ReadinessEvaluator::statusOf(const std::string& id) {
    if (const auto found = cache_.find(id); found != cache_.end()) return found->second;
    if (!statusQuery_)
        statusQuery_ = std::make_unique<Statement>(database_, "SELECT status FROM jobs INDEXED BY jobs_state WHERE id=?",
                                                   "read dependency status");
    auto& query = *statusQuery_;
    query.reset();
    query.text(id);
    std::optional<JobStatus> status;
    if (query.row()) status = parseJobStatus(column(query.get(), 0));
    cache_[id] = status;
    return status;
}

std::optional<JobStatus> ReadinessEvaluator::taskStatus(const std::string& arrayId, std::size_t index) {
    if (!taskQuery_)
        taskQuery_ = std::make_unique<Statement>(database_, "SELECT status FROM jobs INDEXED BY jobs_array_state"
            " WHERE array_id=? AND array_index=? ORDER BY rowid DESC LIMIT 1", "read array task status");
    auto& query = *taskQuery_;
    query.reset();
    query.text(arrayId).integer(static_cast<long long>(index));
    if (!query.row()) return std::nullopt;
    return parseJobStatus(column(query.get(), 0));
}

JobWait ReadinessEvaluator::evaluate(const JobRecord& job, double now, std::string& detail, bool& impossible) {
    detail.clear();
    impossible = false;
    std::string waitingOn;
    for (const auto& dependency : job.dependencies) {
        const auto status = dependency.condition == DependencyCondition::aftercorr
            ? taskStatus(dependency.job, job.arrayIndex) : statusOf(dependency.job);
        const auto state = dependencyState(dependency.condition, status);
        if (state == DependencyState::impossible) {
            impossible = true;
            cache_[job.id] = JobStatus::cancelled;  // its own dependents, later in this pass, follow it
            detail = "dependency " + dependencyConditionName(dependency.condition) + ':' + dependency.job
                + (status ? " ended " + jobStatusName(*status) : " does not exist");
            return JobWait::dependency;
        }
        if (state == DependencyState::waiting && waitingOn.empty()) waitingOn = dependency.job;
    }
    if (!waitingOn.empty()) { detail = waitingOn; return JobWait::dependency; }
    if (job.notBefore > now) {
        std::ostringstream out; out << std::fixed << std::setprecision(0) << job.notBefore - now << " s";
        detail = out.str();
        return JobWait::backoff;
    }
    if (!job.arrayId.empty() && job.arrayMaxConcurrent && runningIn(job.arrayId) >= job.arrayMaxConcurrent)
        return JobWait::arrayCap;
    if (!job.specKey.empty() && runningSpecs_.count(job.specKey)) return JobWait::specClaim;
    detail = admissionDenial(job.resources, running_, policy_);
    if (!detail.empty()) return JobWait::admission;
    if (pendingOrbits_ && !job.arrayId.empty()) {
        pendingOrbits_->reset();
        pendingOrbits_->text(job.id);
        while (pendingOrbits_->row()) {
            const auto shared = runningOrbits_.find(column(pendingOrbits_->get(), 0));
            if (shared == runningOrbits_.end()) continue;
            detail = shared->second;
            return JobWait::sweepOverlap;
        }
    }
    return JobWait::ready;
}

void insertJob(sqlite3* database, const std::string& id, const JobSubmission& item) {
    const std::string now = timestamp();
    Statement(database,
        "INSERT INTO jobs(id,label,kind,manifest_json,status,created_utc,updated_utc,retry_limit,"
        "dependencies,threads,memory_bytes,array_id,array_index,array_max_concurrent,spec_key,priority,"
        "retry_backoff,worker_targets) VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", "insert job")
        .text(id).text(item.label).text(item.kind).text(item.manifestJson)
        .text(item.reserved ? "reserved" : "queued").text(now).text(now)
        .integer(static_cast<long long>(item.retryLimit)).text(encodeDependencies(item.dependencies))
        .integer(static_cast<long long>(item.resources.threads))
        .integer(static_cast<long long>(item.resources.memoryBytes))
        .text(item.arrayId).integer(static_cast<long long>(item.arrayIndex))
        .integer(static_cast<long long>(item.arrayMaxConcurrent)).text(item.specKey)
        .integer(item.priority).real(std::max(0.0, item.retryBackoffSeconds)).text(item.workerTargets).run();
}

}  // namespace dynsyslab::core::jobstore
