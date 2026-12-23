// The campaign and job scheduler (docs/architecture/JOB_QUEUE.md, "Scheduler"): deterministic claim
// order (priority, fair share across job arrays, submission order), retry backoff, campaign-wide
// cancel/pause/resume of a continuation chain, idempotent sweep submission by content id, plans stored
// once, the migration's manifest compaction, duplicate campaigns, the single-scheduler lease and the
// `queue top` view.
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepQueueAudit.hpp>
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepQueueAudit.hpp>

#include <sqlite3.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

namespace json = dynsyslab::workflow::json;
namespace fs = std::filesystem;
using dynsyslab::core::JobStatus;
using dynsyslab::core::JobStore;
using dynsyslab::core::JobSubmission;
using State = dynsyslab::workflow::QueueRunResult::State;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

fs::path database(const fs::path& root) { return root / "job_manager" / "state.sqlite"; }

std::string submit(JobStore& store, const std::string& label, const std::string& array = {}, int priority = 0,
                   const std::vector<std::string>& after = {}) {
    JobSubmission job;
    job.label = label; job.kind = "solve"; job.manifestJson = "{\"label\":\"" + label + "\"}";
    job.arrayId = array; job.priority = priority;
    for (const auto& id : after) job.dependencies.push_back({id});
    return store.submit(job);
}

std::string claimedLabel(JobStore& store) {
    const auto job = store.claimNext("scheduler-test");
    return job ? job->label : std::string("none");
}

// Highest priority first, then the array with the fewest running jobs, then submission order; the
// lowest priority last. Running jobs are not completed, so every claim sees the previous ones running.
void claimOrder(const fs::path& root) {
    JobStore store(database(root));
    for (const char* label : {"a1", "a2", "a3"}) (void)submit(store, label, "array-a");
    for (const char* label : {"b1", "b2"}) (void)submit(store, label, "array-b");
    (void)submit(store, "low", {}, -5);
    (void)submit(store, "urgent", {}, 5);
    std::vector<std::string> order;
    for (int index = 0; index < 7; ++index) order.push_back(claimedLabel(store));
    const std::vector<std::string> expected{"urgent", "a1", "b1", "a2", "b2", "a3", "low"};
    require(order == expected, "claim order: priority, fair share, submission order");
    require(claimedLabel(store) == "none", "queue drained");
    const auto top = dynsyslab::workflow::queueTop(root);
    require(top.at("totals").at("running").number() == 7.0, "queue top counts the running jobs");
    require(!dynsyslab::workflow::queueTopText(top).empty(), "queue top as text");
    std::cout << "claim order\n";
}

// A failure is requeued after a backoff; the scheduler skips it until then; readiness says why.
void backoff(const fs::path& root) {
    JobStore store(database(root));
    JobSubmission job;
    job.label = "flaky"; job.kind = "solve"; job.manifestJson = "{}"; job.retryLimit = 2;
    job.retryBackoffSeconds = 3600.0;
    const auto id = store.submit(job);
    require(store.claimNext("w").has_value() && store.fail(id, "boom"), "failure requeued");
    const auto record = store.find(id);
    require(record->status == JobStatus::queued && record->notBefore > 0.0, "requeued with a not-before time");
    require(!store.claimNext("w"), "not claimed during the backoff");
    const auto readiness = store.readiness();
    require(readiness.size() == 1 && readiness.front().wait == dynsyslab::core::JobWait::backoff, "waits on backoff");
    require(store.resumeJobs({id}, "now") == 0, "a queued job is not resumed");
    store.cancel(id);
    require(store.resumeJobs({id}, "again") == 1, "a cancelled job is resumed");
    require(store.claimNext("w").has_value(), "a resumed job has no backoff");
    std::cout << "retry backoff\n";
}

// A failed chunk cancels its continuation chain; resuming the campaign requeues the whole chain in place.
void chainResume(const fs::path& root) {
    JobStore store(database(root));
    const auto first = submit(store, "c0", "array-chain");
    const auto second = submit(store, "c1", "array-chain", 0, {first});
    const auto third = submit(store, "c2", "array-chain", 0, {second});
    require(claimedLabel(store) == "c0" && !store.fail(first, "boom"), "chunk fails without retries");
    require(claimedLabel(store) == "none", "nothing runnable after the failure");
    require(store.find(second)->status == JobStatus::cancelled && store.find(third)->status == JobStatus::cancelled,
            "the chain is cancelled behind the failure");
    const auto counts = store.arrayCounts();
    require(counts.size() == 1 && counts.front().blocked == 2 && counts.front().failed == 1, "blocked and failed counts");
    require(store.resumeJobs(store.arrayJobIds("array-chain"), "resume") == 3, "chain resumed");
    require(claimedLabel(store) == "c0" && store.find(first)->attempts == 1, "fresh retry budget");
    store.complete(first, "{}");
    require(claimedLabel(store) == "c1", "the chain continues");
    require(store.pauseJobs({third}) == 1 && store.find(third)->status == JobStatus::paused, "pause a queued job");
    std::cout << "continuation chain resume\n";
}

json::Value oscillatorSweep() {
    return json::parse(R"({
      "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"scheduler-sweep",
      "system":{"name":"harmonic_oscillator","parameters":{"mass_kg":1,"stiffness_n_m":1,"damping_kg_s":0.5},
                "driver":{"amplitude":1,"frequency_hz":0.238732414637843,"phase_rad":0}},
      "time":{"start":0,"transient_cycles":20,"retained_cycles":2,"samples_per_cycle":16},
      "initial_conditions":{"mode":"explicit","count":1,"values":[[0,0]]},
      "controller":{"kind":"none"},
      "solver":{"method":"dop853","rtol":1e-9,"atol":1e-11},
      "campaign":{"enabled":true,"kind":"bifurcation_sweep","systems_per_job":1,
        "axes":[{"path":"system.driver.amplitude","label":"A","values":[1,2,3]}],
        "sweep":{"sampling":"stroboscopic","value_component":0,"continuation":true}}
    })");
}

std::size_t drain(dynsyslab::workflow::JobQueue& queue) {
    std::size_t runs = 0;
    while (queue.runNext("scheduler-test").state != State::empty) ++runs;
    return runs;
}

// A brand-new archive root: submission, a claim, the scheduler view and campaign control all work before
// anything else has opened the store (the scheduling columns and indexes are created on first open).
void freshRoot(const fs::path& root) {
    fs::create_directories(root / "job_manager");
    // The index-only state lookup (INDEXED BY jobs_state) on a store nothing else has opened.
    require(!JobStore(database(root)).state("no-such-job"), "state() works on a fresh store");
    const auto submitted = dynsyslab::workflow::submitSweep(root, oscillatorSweep());
    const auto id = submitted.at("sweep_id").string();
    dynsyslab::workflow::JobQueue queue(root);
    require(queue.runNext("fresh-root").state == State::completed, "a fresh root runs its first chunk");
    const auto top = dynsyslab::workflow::queueTop(root);
    require(!top.at("campaigns").array().empty(), "queue top lists the sweep");
    require(dynsyslab::workflow::campaignControl(root, id, "pause").at("changed").number() == 2.0,
            "the two waiting chunks pause");
    std::cout << "fresh root\n";
}

// The sweep id is a content hash: resubmitting returns the sweep (resumed when stopped), never a copy.
// Chunk jobs hold plan references; the queue expands them.
void idempotentSweep(const fs::path& root) {
    const auto first = dynsyslab::workflow::submitSweep(root, oscillatorSweep());
    const auto id = first.at("sweep_id").string();
    require(first.at("chunk_count").number() == 3.0 && !first.at("existing").boolean(), "three chained chunks");
    auto relabelled = oscillatorSweep();
    relabelled.at("label") = "another label";
    relabelled.at("campaign").at("systems_per_job") = 3.0;  // chunking is not part of the identity
    const auto again = dynsyslab::workflow::submitSweep(root, relabelled);
    require(again.at("sweep_id").string() == id && again.at("existing").boolean()
            && again.at("chunk_count").number() == 0.0, "resubmission returns the sweep");
    dynsyslab::core::CampaignRegistry registry(database(root));
    require(registry.plans().size() == 1, "one campaign registered");
    const auto jobId = first.at("job_ids").array()[0].string();
    JobStore store(database(root));
    const auto stored = store.find(jobId)->manifestJson;
    require(stored.find("dynsyslab.campaign-plan-ref/v1") != std::string::npos && stored.size() < 2048,
            "the chunk job stores a plan reference");
    dynsyslab::workflow::JobQueue queue(root);
    require(json::parse(queue.find(jobId)->manifestJson).at("system").at("name").string() == "harmonic_oscillator",
            "the queue expands the reference");
    // Cancel the sweep, then submit it again: it resumes in place.
    const auto cancelled = dynsyslab::workflow::campaignControl(root, id, "cancel");
    require(cancelled.at("changed").number() == 3.0, "cancel every chunk");
    const auto resumed = dynsyslab::workflow::submitSweep(root, oscillatorSweep());
    require(resumed.at("existing").boolean() && resumed.at("chunk_count").number() == 3.0, "resubmission resumes");
    require(drain(queue) == 3, "the chain runs");
    require(dynsyslab::workflow::sweepStatus(root, id).at("state").string() == "completed", "sweep completes");
    const auto migration = dynsyslab::workflow::queueMigrate(root, {});
    require(migration.at("spec_bindings_added").number() == 0.0 && migration.at("ambiguous_specs").array().empty(),
            "the stored plan hashes to its own binding");
    std::cout << "idempotent sweep submission\n";
}

// A registration interrupted before registration was one transaction (simulated: the last two chunk
// records and jobs removed) is completed when the sweep is resumed, behind the chunk that was registered.
void interruptedRegistration(const fs::path& root) {
    const auto first = dynsyslab::workflow::submitSweep(root, oscillatorSweep());
    const auto id = first.at("sweep_id").string();
    const auto ids = first.at("job_ids").array();
    require(ids.size() == 3, "three chained chunks");
    {
        sqlite3* raw = nullptr;
        require(sqlite3_open(database(root).string().c_str(), &raw) == SQLITE_OK, "open the store");
        const std::string sql = "DELETE FROM campaign_chunks WHERE campaign_id='" + id + "' AND job_id<>'"
            + ids[0].string() + "'; DELETE FROM jobs WHERE array_id='array-" + id + "' AND id<>'" + ids[0].string() + "';";
        const bool ok = sqlite3_exec(raw, sql.c_str(), nullptr, nullptr, nullptr) == SQLITE_OK;
        sqlite3_close(raw);
        require(ok, "simulate the interruption");
    }
    const auto moved = dynsyslab::workflow::campaignWorkers(root, id, dynsyslab::core::json::Value::Array{"Local", "other-pc"});
    require(moved.at("workers").string() == "local,other-pc" && moved.at("changed").number() > 0, "waiting jobs move to other workers");
    require(dynsyslab::workflow::campaignWorkers(root, id, dynsyslab::core::json::Value::Array{"all"}).at("workers").string() == "all", "and back to all");
    const auto resumed = dynsyslab::workflow::campaignControl(root, id, "resume");
    require(resumed.at("registered_chunks").number() == 2.0 && resumed.at("jobs").number() == 3.0,
            "the two missing chunks are registered");
    JobStore store(database(root));
    const auto second = store.arrayJobIds("array-" + id);
    require(second.size() == 3 && second[0] == ids[0].string() && second[1] == ids[1].string(),
            "the missing chunks get their deterministic ids");
    const auto job = store.find(second[1]);
    require(job && job->dependencies.size() == 1 && job->dependencies[0].job == ids[0].string(),
            "a completed chunk follows the registered chunk of its line");
    require(dynsyslab::workflow::campaignControl(root, id, "resume").at("registered_chunks").number() == 0.0,
            "completion happens once");
    dynsyslab::workflow::JobQueue queue(root);
    require(drain(queue) == 3, "the completed chain runs");
    require(dynsyslab::workflow::sweepStatus(root, id).at("state").string() == "completed", "sweep completes");
    std::cout << "interrupted registration completed\n";
}

// A legacy chunk job (full manifest) is compacted to a plan reference only when it expands back exactly.
void compaction(const fs::path& root) {
    auto spec = oscillatorSweep();
    spec.at("campaign").at("sweep").object().erase("continuation");
    const auto submitted = dynsyslab::workflow::submitSweep(root, spec);
    const auto jobId = submitted.at("job_ids").array()[0].string();
    JobStore store(database(root));
    dynsyslab::workflow::JobQueue queue(root);
    const auto reference = store.find(jobId)->manifestJson;
    const auto full = queue.find(jobId)->manifestJson;
    require(store.replaceManifests({{jobId, full, reference.size()}}) == 1, "legacy manifest written");
    auto report = dynsyslab::workflow::queueMigrate(root, {true, false, false});
    require(report.at("compaction").at("rewritten").number() == 0.0, "queued jobs are left for older servers");
    report = dynsyslab::workflow::queueMigrate(root, {true, true, false});
    require(report.at("compaction").at("rewritten").number() == 1.0
            && store.find(jobId)->manifestJson == reference, "compacted back to the reference");
    require(drain(queue) == 3, "compacted jobs run");
    std::cout << "manifest compaction\n";
}

// Campaigns registered before content ids: dedupe keeps the one with published chunks and binds its spec.
void dedupe(const fs::path& root) {
    dynsyslab::core::CampaignRegistry registry(database(root));
    JobStore store(database(root));
    const auto plan = [](const std::string& id) {
        return json::dump(json::parse(R"({"kind":"solve","label":"legacy","campaign":{"enabled":true,"id":")" + id
                                      + R"(","axes":[{"path":"time.stop","values":[1,2]}]}})"));
    };
    registry.registerPlan({"legacykept", "legacy", "control_sweep", 2, plan("legacykept"), "2026-12-10T10:00:00Z"});
    registry.registerPlan({"legacydup", "legacy again", "control_sweep", 2, plan("legacydup"), "2026-12-10T11:00:00Z"});
    registry.recordChunk({"legacykept", 0, 2, submit(store, "kept-0", "array-legacykept"), "manifest.json", {}});
    const auto duplicateJob = submit(store, "dup-0", "array-legacydup");
    registry.recordChunk({"legacydup", 0, 2, duplicateJob, {}, {}});
    auto report = dynsyslab::workflow::campaignDedupe(root, {});
    require(report.at("groups").array().size() == 1
            && report.at("groups").array()[0].at("kept").at("campaign_id").string() == "legacykept"
            && store.find(duplicateJob)->status == JobStatus::queued, "dry run names the survivor and changes nothing");
    dynsyslab::workflow::CampaignDedupeOptions apply;
    apply.apply = true;
    report = dynsyslab::workflow::campaignDedupe(root, apply);
    require(store.find(duplicateJob)->status == JobStatus::cancelled && registry.duplicates().size() == 1,
            "the duplicate's jobs are cancelled and it is recorded");
    const auto top = dynsyslab::workflow::queueTop(root);
    bool marked = false;
    for (const auto& item : top.at("campaigns").array())
        marked = marked || item.at("duplicate_of").string() == "legacykept";
    require(marked, "queue top marks the duplicate");
    std::cout << "duplicate campaigns\n";
}

void lease(const fs::path& root) {
    auto held = dynsyslab::workflow::SchedulerLease::acquire(root);
    require(held != nullptr, "first scheduler takes the lease");
    held->publish(dynsyslab::workflow::schedulerWorkers(0, {}), {});
    require(dynsyslab::workflow::SchedulerLease::acquire(root) == nullptr, "a second scheduler is refused");
    require(dynsyslab::workflow::schedulerInfo(root).at("alive").boolean(), "the scheduler is alive");
    held.reset();
    require(!dynsyslab::workflow::schedulerInfo(root).at("alive").boolean(), "released");
    require(dynsyslab::workflow::SchedulerLease::acquire(root) != nullptr, "the lease is free again");
    require(dynsyslab::workflow::schedulerWorkers(0, {3, 0, 0}) <= 3, "workers bounded by max_running");
    std::cout << "scheduler lease\n";
}

void overlapAudit(const fs::path& root) {
    require(!dynsyslab::workflow::sweepQueueAudit(root).at("available").boolean(),
        "audit tolerates a fresh archive");
    require(!fs::exists(database(root)), "read-only audit leaves a fresh archive unchanged");
    JobStore store(database(root));
    dynsyslab::core::CampaignRegistry campaigns(database(root));
    dynsyslab::core::SweepPointIndex index(database(root));
    for (const char* name : {"a", "b", "c"}) {
        campaigns.registerPlan({name, name, "bifurcation_sweep", 1, "{}"});
        const auto job = submit(store, name, std::string("array-") + name);
        campaigns.recordChunk({name, 0, 1, job});
        index.setMembers(name, {{name, 0, 0, std::string(name) == "c" ? "different-start" : "shared"}});
    }
    require(claimedLabel(store) == "a", "claim the first shared orbit");
    require(dynsyslab::core::auditSweepQueue(database(root), true).at("state").string() == "ineligible",
        "small new sweeps do not trigger an automatic audit");
    const auto interrupted = dynsyslab::core::auditSweepQueue(database(root), false, [] { return true; });
    require(!interrupted.at("available").boolean() && interrupted.at("state").string() == "interrupted",
        "a stopped audit is reported separately from an ineligible archive");
    const auto overlapping = dynsyslab::workflow::sweepQueueAudit(root);
    require(overlapping.at("totals").at("queued_chunks_sharing_inflight_work").number() == 1,
        "the audit identifies exact shared work while preserving a different start");
    dynsyslab::core::SweepPointRecord published;
    published.orbitKey = "shared";
    published.sweepId = "a";
    index.record({published});
    const auto reusable = dynsyslab::workflow::sweepQueueAudit(root).at("totals");
    require(reusable.at("fully_reusable_queued_chunks").number() == 1
        && reusable.at("unpublished_queued_memberships").number() == 1,
        "the published orbit becomes reusable and the different start still requires compute");
    require(!dynsyslab::workflow::sweepQueueAudit(root, true).at("available").boolean(),
        "no cached report is produced by an on-demand scan");
    const auto output = root / "job_manager";
    { std::ofstream(output / "sweep-overlap-audit.json") << json::dump(overlapping); }
    { std::ofstream(output / "sweep-overlap-audit-attempt.json") << R"({"state":"busy","next_check_seconds":30})"; }
    const auto cached = dynsyslab::workflow::sweepQueueAudit(root, true);
    require(cached.at("available").boolean() && cached.at("last_attempt").at("state").string() == "busy"
        && cached.at("totals").at("queued_chunks_sharing_inflight_work").number() == 1,
        "latest keeps the last good snapshot alongside the latest retry diagnostics");
}

}  // namespace

int main() {
    std::cout << std::unitbuf;
    const auto root = fs::temp_directory_path()
        / ("dynsyslab-scheduler-test-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::error_code ignored;
    try {
        claimOrder(root / "order");
        backoff(root / "backoff");
        chainResume(root / "chain");
        freshRoot(root / "fresh");
        idempotentSweep(root / "sweep");
        interruptedRegistration(root / "interrupted");
        compaction(root / "compaction");
        dedupe(root / "dedupe");
        lease(root / "lease");
        overlapAudit(root / "overlap-audit");
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        fs::remove_all(root, ignored);
        return 1;
    }
    fs::remove_all(root, ignored);
    return 0;
}
