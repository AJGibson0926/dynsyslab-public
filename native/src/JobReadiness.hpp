#pragma once
// Claim rules of the native job store, evaluated from the scheduling index alone (JobStore.hpp
// claimNext, readiness). Slurm semantics (Yoo, Jette & Grondona 2003, JSSPP, LNCS 2862): dependency
// conditions, job-array caps, spec claims and admission; plus retry backoff, priorities and fair share
// across job arrays (Kay & Lauder 1988, "A fair share scheduler", CACM 31(1):44-55, in its simplest
// form: the array with the fewest running jobs goes first).

#include "JobStoreInternal.hpp"

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace dynsyslab::core::jobstore {

// Creates the columns and indexes the scheduler reads. jobs_scheduling covers every column a claim
// reads, so a claim never reads a table row (whose manifest may span many overflow pages); jobs_state
// covers dependency lookups by id. Idempotent; CREATE INDEX on an existing store reads the table once.
void ensureSchedulingSchema(sqlite3* database);

// Wall-clock Unix seconds (retry backoff).
[[nodiscard]] double unixNow();

// A queued or running job as the scheduling index holds it (no manifest, label or message).
struct SchedulingRow {
    JobRecord job;               // job.dependencies empty until decoded (decodeDependencies)
    long long rowid{};
    std::string dependencies;    // as stored: decoded only for rows a claim evaluates
};
void decodeDependencies(SchedulingRow& row);
// Rows of the given status ('queued' or 'running'), in claim order for queued rows: priority
// descending, then submission order (rowid).
[[nodiscard]] std::vector<SchedulingRow> schedulingRows(sqlite3* database, const char* status);

// Evaluates queued jobs against the running set. Dependency statuses are read through jobs_state and
// cached for one evaluation pass.
class ReadinessEvaluator {
public:
    ReadinessEvaluator(sqlite3* database, std::vector<SchedulingRow> running, const AdmissionPolicy& policy);
    // ready, or the first reason the job waits; `impossible` is set when a dependency can no longer
    // be met (the job is then cancelled by a claim), with the reason in `detail`.
    JobWait evaluate(const JobRecord& job, double now, std::string& detail, bool& impossible);
    [[nodiscard]] std::size_t runningIn(const std::string& arrayId) const;
    [[nodiscard]] const std::vector<JobRecord>& running() const { return running_; }

private:
    std::optional<JobStatus> statusOf(const std::string& id);
    std::optional<JobStatus> taskStatus(const std::string& arrayId, std::size_t index);
    sqlite3* database_{};
    AdmissionPolicy policy_;
    std::vector<JobRecord> running_;
    std::map<std::string, std::size_t> runningByArray_;
    std::set<std::string> runningSpecs_;
    std::map<std::string, std::string> runningOrbits_;
    std::unique_ptr<Statement> pendingOrbits_;
    std::map<std::string, std::optional<JobStatus>> cache_;
    std::unique_ptr<Statement> statusQuery_, taskQuery_;  // prepared once per pass
};

// Inserts one job row with the given id (submission and campaign registration).
void insertJob(sqlite3* database, const std::string& id, const JobSubmission& submission);

// BEGIN IMMEDIATE ... COMMIT, rolled back on an exception.
template <typename Body>
void immediateTransaction(sqlite3* database, Body&& body) {
    execute(database, "BEGIN IMMEDIATE");
    try { body(); execute(database, "COMMIT"); }
    catch (...) { execute(database, "ROLLBACK"); throw; }
}

}  // namespace dynsyslab::core::jobstore
