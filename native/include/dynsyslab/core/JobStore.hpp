#pragma once
// Durable native job store (SQLite): submission, scheduling and job state.
// Scheduling follows the batch-scheduler conventions of Slurm (Yoo, Jette & Grondona 2003,
// "SLURM: Simple Linux Utility for Resource Management", JSSPP, LNCS 2862): dependency
// conditions afterok/afterany/afternotok/aftercorr, job arrays with a concurrency cap, and
// admission against declared thread and memory requests. See docs/architecture/JOB_QUEUE.md.

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// queued -> running -> completed | failed | cancelled. paused jobs wait for `resume`;
// quarantined jobs (a pause the worker never acknowledged) wait for review; reserved
// jobs sit in the side tray until `release`.
enum class JobStatus { queued, running, completed, failed, cancelled, paused, quarantined, reserved };

enum class DependencyCondition { afterok, afterany, afternotok, aftercorr };

// For aftercorr, `job` names a job array: array task i waits for task i of that array.
struct JobDependency {
    std::string job;
    DependencyCondition condition{DependencyCondition::afterok};
};

// Declared requests used for admission. Zero means "not declared" (one thread, no memory).
struct JobResources {
    std::size_t threads{};
    std::size_t memoryBytes{};
};

struct JobSubmission {
    std::string label;
    std::string kind;
    std::string manifestJson;
    std::size_t retryLimit{};  // failed attempts requeued while attempts <= retryLimit
    std::vector<JobDependency> dependencies;
    JobResources resources;
    std::string arrayId;       // empty: not an array task
    std::size_t arrayIndex{};
    std::size_t arrayMaxConcurrent{};  // 0: no cap
    std::string specKey;       // spec claim: jobs with one key never run at the same time
    bool reserved{};           // side tray
    int priority{};            // higher runs first; backfill and labelling jobs use negative values
    double retryBackoffSeconds{};  // a requeued failure waits base * 2^(attempt-1) s (at most 1 h)
    std::string id;            // empty: generated; campaign chunks use deterministic ids
    std::string workerTargets; // comma-delimited worker names; empty allows any worker
};

struct JobRecord {
    std::string id;
    std::string label;
    std::string kind;
    std::string manifestJson;
    JobStatus status{JobStatus::queued};
    double progress{};
    std::string message;
    std::string worker;
    std::string createdUtc;
    std::string updatedUtc;
    std::size_t attempts{};
    std::size_t retryLimit{};
    std::vector<JobDependency> dependencies;
    JobResources resources;
    std::string arrayId;
    std::size_t arrayIndex{};
    std::size_t arrayMaxConcurrent{};
    std::string specKey;
    std::uint64_t processId{};  // worker process, for the pause watchdog
    std::string host;
    bool pauseRequested{};
    int priority{};
    double retryBackoffSeconds{};
    double notBefore{};  // Unix seconds: a requeued failure is not claimed before this time
    std::string workerTargets;
};

// Why a queued job is not claimed now (JobStore::readiness, queue top).
enum class JobWait { ready, dependency, backoff, arrayCap, specClaim, admission, sweepOverlap };

struct JobReadiness {
    JobRecord job;      // without its manifest
    JobWait wait{JobWait::ready};
    std::string detail;  // the dependency waited on, or the limit name
};

// Counts of one job array (a campaign or sweep; "" for jobs outside arrays) by status.
struct JobArrayCounts {
    std::string arrayId;
    std::size_t queued{}, running{}, completed{}, failed{}, cancelled{}, paused{}, quarantined{}, reserved{};
    std::size_t blocked{};            // cancelled because a dependency failed (resume requeues them)
    std::size_t completedLastHour{};  // throughput
    std::size_t completedLast10Minutes{};
    std::optional<int> pendingPriority;
};

// Pool limits checked before a job is claimed. Zero means unlimited.
struct AdmissionPolicy {
    std::size_t maxRunning{};
    std::size_t maxThreads{};
    std::size_t maxMemoryBytes{};
    // Optional filter on the claim: only jobs it accepts are claimed (remote leases take sweep
    // chunks only). Called inside the claim transaction; it must be cheap and must not use the store.
    std::function<bool(const JobRecord&)> accept;
};

struct WatchdogFinding {
    std::string job;
    std::string classification;  // finishing_current_work | rogue_suspected | exited_without_acknowledgement
    bool workerAlive{};
    double heartbeatAgeSeconds{};
    bool quarantined{};
};

class JobStore {
public:
    explicit JobStore(const std::filesystem::path& path);
    ~JobStore();
    JobStore(const JobStore&) = delete;
    JobStore& operator=(const JobStore&) = delete;

    [[nodiscard]] std::string submit(const std::string& label, const std::string& kind,
                                     const std::string& manifestJson);
    [[nodiscard]] std::string submit(const JobSubmission& submission);
    // Claims a queued job whose dependencies are met, whose backoff has passed, whose array is under
    // its cap, whose spec key is not running elsewhere and which fits the pool. Among those it takes,
    // deterministically, the highest priority, then the job array (campaign) with the fewest running
    // jobs (fair share, so continuation chains of several sweeps interleave), then the oldest job.
    // Jobs whose dependencies can no longer be met are cancelled with the reason. The scan reads
    // only the scheduling index (jobs_scheduling), never a manifest except the chosen job's.
    [[nodiscard]] std::optional<JobRecord> claimNext(
        const std::string& worker, const AdmissionPolicy& policy = {},
        std::uint64_t processId = 0);
    void updateProgress(const std::string& id, double progress, const std::string& message);
    void complete(const std::string& id, const std::string& message);
    // Returns true when the failure was requeued under the job's retry limit.
    bool fail(const std::string& id, const std::string& message);
    void cancel(const std::string& id, const std::string& message = {});
    // queued/reserved -> paused at once; running -> pause requested at the next safe boundary.
    [[nodiscard]] JobStatus pause(const std::string& id);
    void acknowledgePause(const std::string& id, const std::string& message);
    void resume(const std::string& id);                 // paused or quarantined -> queued
    void release(const std::string& id);                // reserved -> queued
    void remove(const std::string& id);                 // deletes a reserved job
    void quarantine(const std::string& id, const std::string& message);
    [[nodiscard]] std::size_t recoverStale(double ageSeconds);
    // Running jobs of this host whose worker process has exited (crash, kill, reboot): requeued while
    // attempts <= retry_limit + extraAttempts, else failed. Returns how many changed.
    std::size_t recoverOrphans(std::size_t extraAttempts = 3);
    // Remote leases (docs/architecture/REMOTE_WORKERS.md, JobStoreRemote.cpp). A remote lease is a
    // running job claimed with process id 0 whose worker is "remote:<host>/<slot>" and whose host
    // column names the remote host; its heartbeat is updated_utc.
    void markRemoteLease(const std::string& id, const std::string& host);
    // Running remote leases whose heartbeat is older than ageSeconds: requeued while
    // attempts <= retry_limit + extraAttempts, else failed. Returns how many changed.
    std::size_t recoverRemoteLeases(double ageSeconds, std::size_t extraAttempts = 3,
                                    const std::string& arrayId = {});
    // Gives a running lease of this worker back to the queue without spending an attempt (a worker
    // stopped or drained by its user, a revoked host). False when the lease is no longer this worker's.
    bool releaseRemoteLease(const std::string& id, const std::string& worker, const std::string& message);
    // Running remote leases, optionally of one host.
    [[nodiscard]] std::vector<JobRecord> remoteLeases(const std::string& host = {}) const;
    // Classifies running jobs with a pause request; quarantines exited or silent workers.
    [[nodiscard]] std::vector<WatchdogFinding> watchPausedJobs(double graceSeconds);
    [[nodiscard]] std::vector<JobRecord> list(
        std::size_t limit = 100, std::optional<JobStatus> status = std::nullopt) const;
    [[nodiscard]] std::optional<JobRecord> find(const std::string& id) const;
    // As find, with manifestJson left empty (status views read many jobs; manifests can be large).
    [[nodiscard]] std::optional<JobRecord> findSummary(const std::string& id) const;
    // Newest job with this spec key and status (completed by default).
    [[nodiscard]] std::optional<JobRecord> findBySpec(
        const std::string& specKey, JobStatus status = JobStatus::completed) const;
    [[nodiscard]] std::vector<JobRecord> arrayTasks(const std::string& arrayId) const;
    // Status and pause flag only, from an index (no manifest read): the worker's cancellation probe.
    [[nodiscard]] std::optional<std::pair<JobStatus, bool>> state(const std::string& id) const;

    // Campaign and sweep control (JobArrayControl.cpp). Each call is one transaction over the given
    // jobs and returns how many changed.
    // Unfinished jobs (queued, reserved, paused, quarantined, running) -> cancelled.
    std::size_t cancelJobs(const std::vector<std::string>& ids, const std::string& message);
    // queued/reserved -> paused; running -> pause requested (stops at its next safe boundary).
    std::size_t pauseJobs(const std::vector<std::string>& ids);
    // paused, quarantined, failed and cancelled -> queued with a fresh retry budget (attempts 0, no
    // backoff). Completed and running jobs are left alone.
    std::size_t resumeJobs(const std::vector<std::string>& ids, const std::string& message);
    std::size_t setPriority(const std::vector<std::string>& ids, int priority);
    // Which computers may take the jobs that are not running (workerTargets above).
    std::size_t setWorkerTargets(const std::vector<std::string>& ids, const std::string& targets);
    // Shift unfinished jobs together, preserving the priority order within progressive sweeps.
    std::size_t shiftPriority(const std::vector<std::string>& ids, int delta);
    // Reset the retry budget of failed or quarantined jobs without resuming paused work.
    std::size_t retryJobs(const std::vector<std::string>& ids, const std::string& message);
    // Ids of every job of a job array, in submission order.
    [[nodiscard]] std::vector<std::string> arrayJobIds(const std::string& arrayId) const;
    // Every queued job, in claim order, with the reason it waits (the claim rules of claimNext).
    [[nodiscard]] std::vector<JobReadiness> readiness(const AdmissionPolicy& policy = {}) const;
    // Per job array: counts by status and completions in the last hour and ten minutes.
    [[nodiscard]] std::vector<JobArrayCounts> arrayCounts() const;
    // Migration: replaces manifests (id, new text) in one transaction when the stored manifest still
    // has the expected length (id, text, expected length); returns how many were replaced.
    struct ManifestReplacement { std::string id, manifestJson; std::size_t expectedLength{}; };
    std::size_t replaceManifests(const std::vector<ManifestReplacement>& replacements);
    void vacuum();  // returns free pages to the file system (needs free space about the store's size)

    struct Implementation;

private:
    std::unique_ptr<Implementation> implementation_;
};

[[nodiscard]] std::string jobStatusName(JobStatus status);
[[nodiscard]] std::string jobWaitName(JobWait wait);
[[nodiscard]] JobStatus parseJobStatus(const std::string& value);
[[nodiscard]] std::string dependencyConditionName(DependencyCondition condition);
[[nodiscard]] DependencyCondition parseDependencyCondition(const std::string& value);

// Scheduling rules, exposed for tests and planners.
enum class DependencyState { waiting, satisfied, impossible };
[[nodiscard]] DependencyState dependencyState(DependencyCondition condition,
                                              std::optional<JobStatus> status);
// Empty when the candidate fits the pool given the running jobs; otherwise the limit name.
[[nodiscard]] std::string admissionDenial(const JobResources& candidate,
                                          const std::vector<JobRecord>& running,
                                          const AdmissionPolicy& policy);
[[nodiscard]] bool processAlive(std::uint64_t processId);
[[nodiscard]] std::uint64_t currentProcessId();
[[nodiscard]] std::string currentHost();

}  // namespace dynsyslab::core
