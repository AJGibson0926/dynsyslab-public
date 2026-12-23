#pragma once
// Campaign and sweep scheduling control on the native queue (docs/architecture/JOB_QUEUE.md,
// "Scheduler"): one scheduler per archive root, campaign-wide cancel/pause/resume and priority,
// duplicate campaigns, the `queue top` view and the store migration.

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <map>
#include <memory>
#include <set>
#include <string>

namespace dynsyslab::workflow {

// ---- One scheduler per archive root (QueueService.cpp) ----------------------------------------------
// The scheduler holds job_manager/scheduler.lock (exclusive; on Windows deleted when the process dies)
// and describes itself in job_manager/scheduler.json (dynsyslab.queue-scheduler/v1: process id, host,
// workers, admission, started and heartbeat times). A second `queue serve` finds it alive and exits.
class SchedulerLease {
public:
    // Null when a live scheduler already serves this root.
    [[nodiscard]] static std::unique_ptr<SchedulerLease> acquire(const std::filesystem::path& archiveRoot);
    ~SchedulerLease();
    SchedulerLease(const SchedulerLease&) = delete;
    SchedulerLease& operator=(const SchedulerLease&) = delete;
    // Writes scheduler.json with these settings and a fresh heartbeat.
    void publish(std::size_t workers, const dynsyslab::core::AdmissionPolicy& admission);
    void heartbeat();  // rewrites the heartbeat time (called by the serve loop's steward)

private:
    struct Implementation;
    explicit SchedulerLease(std::unique_ptr<Implementation> implementation);
    std::unique_ptr<Implementation> implementation_;
};
// dynsyslab.queue-scheduler/v1 with `alive`: the lock file exists and its process runs (same host), or
// its heartbeat is younger than 120 s (another host).
[[nodiscard]] json::Value schedulerInfo(const std::filesystem::path& archiveRoot);
// Worker count of the scheduler: `requested`, or when 0 the machine's logical cores minus two (at least
// one), never more than --max-running or --pool-threads allow.
[[nodiscard]] std::size_t schedulerWorkers(std::size_t requested, const dynsyslab::core::AdmissionPolicy& admission);

// ---- Campaign control (QueueControl.cpp) --------------------------------------------------------------
// action: cancel (every unfinished job), pause (queued jobs wait, running jobs stop at a safe boundary),
// resume (paused, quarantined, failed and cancelled jobs requeued with a fresh retry budget, so a failed
// continuation chain continues). The jobs are the registry's current chunk jobs (superseded repair
// predecessors excluded). dynsyslab.campaign-control/v1.
[[nodiscard]] json::Value campaignControl(const std::filesystem::path& archiveRoot, const std::string& campaignId,
                                          const std::string& action);
// Sets queue priority of every job of the campaign (higher runs first). dynsyslab.campaign-control/v1.
[[nodiscard]] json::Value campaignPriority(const std::filesystem::path& archiveRoot, const std::string& campaignId,
                                           int priority);
// The computers that may take the campaign's jobs from now on: an array of worker host names, "local", or "all" alone, as
// queue.worker_targets of a submission. Running and completed jobs keep theirs. dynsyslab.campaign-control/v1.
[[nodiscard]] json::Value campaignWorkers(const std::filesystem::path& archiveRoot, const std::string& campaignId,
                                          const json::Value& targets);

struct CampaignDedupeOptions {
    bool apply{false};                             // false: report only
    std::set<std::string> keep;                    // preferred survivors of their groups
    std::map<std::string, std::string> duplicates; // explicit duplicate -> kept pairs (any specs)
    bool pruneMembers{false};  // with apply: remove point-store member rows of sweep ids without a plan
};
// Groups registered campaigns by the content hash of their spec. In each group one campaign is kept
// (an explicit --keep, else the one with most published chunks, then most completed jobs, then the
// oldest); the others are recorded as duplicates and their unfinished jobs cancelled. The spec hash is
// bound to the kept campaign, so a resubmission returns it. Plans, jobs, chunks, computed orbits and
// archives stay for provenance. Also lists (and with pruneMembers removes) the point-store member rows of
// sweep ids that never registered a plan. dynsyslab.campaign-dedupe/v1.
[[nodiscard]] json::Value campaignDedupe(const std::filesystem::path& archiveRoot, const CampaignDedupeOptions& options);

// ---- Observability (QueueTop.cpp) ---------------------------------------------------------------------
// dynsyslab.queue-top/v1: the scheduler, then per campaign (job array): running, queued split by what
// it waits on (ready, dependency, backoff, array_cap, spec_claim, admission), blocked (cancelled by a
// failed dependency), failed, paused, completed, throughput (jobs per hour over the last 10 minutes and
// hour) and an ETA from the last hour's rate.
[[nodiscard]] json::Value queueTop(const std::filesystem::path& archiveRoot);
// The same as a fixed-width table for a terminal.
[[nodiscard]] std::string queueTopText(const json::Value& top);

// ---- Migration (QueueControl.cpp) ---------------------------------------------------------------------
struct QueueMigrationOptions {
    bool compact{false};         // rewrite chunk manifests that repeat their plan as plan references
    bool compactUnstarted{false};// also queued/paused/reserved jobs (only once every older server has stopped)
    bool vacuum{false};          // VACUUM afterwards to return the freed pages to the disk
};
// Adds the scheduler columns and indexes (idempotent, safe while older servers run), binds the spec hash
// of every campaign whose hash is unambiguous, and optionally compacts manifests. A manifest is
// rewritten only when its expansion from the plan reproduces it exactly. dynsyslab.queue-migration/v1.
[[nodiscard]] json::Value queueMigrate(const std::filesystem::path& archiveRoot, const QueueMigrationOptions& options);

// ---- Plans by reference and identity (QueueControl.cpp) -----------------------------------------------
// The full job of a queue job: a chunk's plan reference (dynsyslab.campaign-plan-ref/v1) expanded from
// the registered plan, any other manifest as stored. dynsyslab.queue-job-manifest/v1 with `reference`
// (the stored manifest was a reference) and `manifest`.
[[nodiscard]] json::Value expandedJob(const std::filesystem::path& archiveRoot, const std::string& jobId);
// The identity of a campaign or sweep spec without submitting it: spec_hash, campaign_id (the id a
// submission gets) and `registered` (a campaign with that id or bound hash exists, so submitting returns
// it). dynsyslab.campaign-identity/v1.
[[nodiscard]] json::Value campaignIdentity(const std::filesystem::path& archiveRoot, const json::Value& spec);
// The campaign's current queue jobs in point order, each with its status. dynsyslab.campaign-jobs/v1.
[[nodiscard]] json::Value campaignJobs(const std::filesystem::path& archiveRoot, const std::string& campaignId);

// ---- Benchmark (QueueBenchmark.cpp) -------------------------------------------------------------------
// A synthetic store: `arrays` job arrays of jobs/arrays chunk jobs, in continuation lines of `line` (each
// after its predecessor), manifests padded to manifestKib KiB, the first half of every line completed.
// Refuses a root that already has a store, and marks the store job_manager/scheduler-benchmark.json.
struct SchedulerBenchmarkStore {
    std::size_t jobs{4000}, arrays{20}, line{10}, manifestKib{126};
};
[[nodiscard]] json::Value createSchedulerBenchmarkStore(const std::filesystem::path& root,
                                                        const SchedulerBenchmarkStore& shape);
// `threads` workers (one connection each) claim and complete jobs until `claims` were claimed: latency
// median/p90/max and claims per second. Only on a marked benchmark store. dynsyslab.scheduler-benchmark/v1.
[[nodiscard]] json::Value measureSchedulerClaims(const std::filesystem::path& root, std::size_t claims,
                                                 std::size_t threads);

}  // namespace dynsyslab::workflow
