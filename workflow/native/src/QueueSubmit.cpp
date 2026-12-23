// Queue submission: the `queue` job block (retry, dependencies, resources, side tray, spec
// claims, identical-spec reuse, extension candidates) and campaign job arrays chunked by
// `campaign.systems_per_job`.
#include "PipelineFingerprint.hpp"
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/workflow/Queue.hpp>

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/Hierarchy.hpp>
#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include "CampaignDesign.hpp"
#include "QueuePlanRef.hpp"
#include "SweepDesign.hpp"
#include "WorkflowSupport.hpp"

#include <algorithm>
#include <map>
#include <cmath>
#include <optional>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {

std::string detail::workerTargets(const json::Value& names) {
    std::string result;
    const auto& targets = names.array();
    for (const auto& value : targets) {
        auto host = value.string();
        if (host.empty() || host.size() > 255
            || host.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-") != std::string::npos)
            throw std::invalid_argument("queue.worker_targets must contain 'local', 'all' or worker host names");
        for (auto& ch : host) if (ch >= 'A' && ch <= 'Z') ch = char(ch - 'A' + 'a');
        if (host == "all") {
            if (targets.size() != 1) throw std::invalid_argument("'all' must be the only worker target");
            break;
        }
        if (!result.empty()) result += ',';
        result += host;
    }
    return result;
}

namespace {

using dynsyslab::core::JobStatus;

std::string fnv(const std::string& text) {
    std::uint64_t hash = 1469598103934665603ull;
    for (const unsigned char value : text) { hash ^= value; hash *= 1099511628211ull; }
    std::ostringstream out; out << std::hex << std::setw(16) << std::setfill('0') << hash;
    return out.str();
}

json::Value scientificContent(const json::Value& job) {
    json::Value content = job;
    for (const char* key : {"label", "queue", "execution"}) content.object().erase(key);
    if (!std::as_const(content).at("campaign").isNull())
        content.at("campaign").object().erase("id");
    return content;
}

// Same solve except for its final time: a shorter run could be extended, a longer one cut.
std::string extensionKey(const json::Value& job) {
    if (job.at("kind").string() != "solve" || job.at("campaign").at("enabled").boolean(false))
        return {};
    auto content = scientificContent(job);
    content.at("time").object().erase("stop");
    return fnv(json::dump(content));
}

std::size_t count(const json::Value& value, const char* field) {
    const double number = value.number(0.0);
    if (number < 0.0 || number != std::floor(number))
        throw std::invalid_argument(std::string(field) + " must be a nonnegative integer");
    return static_cast<std::size_t>(number);
}

dynsyslab::core::JobSubmission baseSubmission(const json::Value& job,
                                              dynsyslab::core::JobStore& store) {
    const auto& queue = job.at("queue");
    dynsyslab::core::JobSubmission result;
    result.label = job.at("label").string("job");
    result.kind = job.at("kind").string();
    result.manifestJson = json::dump(job);
    // Deadline requeues (queue.checkpoint_before_deadline_seconds) spend the retry budget;
    // queue.max_requeues raises it (job_manager/scheduling.py DeadlinePolicy.max_requeues).
    result.retryLimit = std::max(count(queue.at("retry_limit"), "queue.retry_limit"),
                                 count(queue.at("max_requeues"), "queue.max_requeues"));
    for (const auto& item : queue.at("depends_on").array()) {
        dynsyslab::core::JobDependency dependency;
        dependency.job = item.string(item.at("job").string());
        if (!item.at("condition").isNull())
            dependency.condition = dynsyslab::core::parseDependencyCondition(
                item.at("condition").string());
        if (dependency.job.empty()) throw std::invalid_argument("queue.depends_on needs job ids");
        if (dependency.condition != dynsyslab::core::DependencyCondition::aftercorr
            && !store.find(dependency.job))
            throw std::invalid_argument("queue.depends_on names an unknown job: " + dependency.job);
        result.dependencies.push_back(std::move(dependency));
    }
    const auto limits = jobExecutionLimits(job);
    const auto& resources = queue.at("resources");
    result.resources.threads = resources.at("threads").isNull() ? limits.maximumThreads
        : count(resources.at("threads"), "queue.resources.threads");
    result.resources.memoryBytes = resources.at("memory_mib").isNull() ? limits.maximumMemoryBytes
        : static_cast<std::size_t>(resources.at("memory_mib").number() * 1024.0 * 1024.0);
    result.reserved = queue.at("hold").boolean(false);
    // queue.priority: higher runs first (backfill and labelling jobs negative); queue.retry_backoff_seconds:
    // a requeued failure waits base * 2^(attempt-1) s, at most an hour.
    const double priority = queue.at("priority").number(0.0);
    if (priority != std::floor(priority) || std::fabs(priority) > 1.0e6)
        throw std::invalid_argument("queue.priority must be a whole number");
    result.priority = static_cast<int>(priority);
    result.retryBackoffSeconds = queue.at("retry_backoff_seconds").number(0.0);
    if (result.retryBackoffSeconds < 0.0) throw std::invalid_argument("queue.retry_backoff_seconds must be nonnegative");
    result.workerTargets = detail::workerTargets(queue.at("worker_targets"));
    if (queue.at("spec_claim").boolean(true)) {  // the same job, program and input files
        result.specKey = jobSpecKey(job) + "|" + dynsyslab::core::sha256Text(
            detail::pipelineFingerprint() + detail::inputFilesState(job)).substr(0, 16);
    }
    return result;
}

json::Value extensionCandidates(const json::Value& job, const dynsyslab::core::JobStore& store) {
    json::Value::Array result;
    const auto key = extensionKey(job);
    if (key.empty()) return json::Value(std::move(result));
    const double stop = job.at("time").at("stop").number();
    for (const auto& record : store.list(1000, JobStatus::completed)) {
        if (record.kind != "solve") continue;
        const auto other = json::parse(record.manifestJson);
        if (extensionKey(other) != key) continue;
        const double otherStop = other.at("time").at("stop").number();
        if (otherStop == stop) continue;
        result.emplace_back(json::Value::Object{{"job", record.id}, {"stop", otherStop},
            {"relation", otherStop < stop ? "shorter" : "longer"},
            // queue.reuse "extend" continues the longest shorter run (extendedJob).
            {"action", otherStop < stop ? "extend_with_reuse_extend" : "run_in_full"}});
    }
    return json::Value(std::move(result));
}

// queue.reuse "extend": the same solve continued from the end of the longest completed shorter
// run (initial_conditions continue_from its archives, time.start = its stop), recorded under
// `extension_of`. Port of job_manager/reuse_services.py _try_single_solution_extension; the
// parent archives stay immutable and each child archive links its parent with a sha256
// (SolveContinuation.hpp). Null when no shorter run covers every trajectory.
json::Value extendedJob(const json::Value& job, const dynsyslab::core::JobStore& store) {
    const auto key = extensionKey(job);
    if (key.empty() || !job.at("time").at("output_times").isNull()) return {};
    const double stop = job.at("time").at("stop").number();
    const double expected = job.at("initial_conditions").at("count").number(1.0);
    std::optional<dynsyslab::core::JobRecord> best;
    double bestStop = 0.0;
    json::Value::Array archives;
    for (const auto& record : store.list(1000, JobStatus::completed)) {
        if (record.kind != "solve") continue;
        const auto other = json::parse(record.manifestJson);
        if (extensionKey(other) != key) continue;
        const double otherStop = other.at("time").at("stop").number();
        if (!(otherStop < stop) || (best && otherStop <= bestStop)) continue;
        json::Value result;
        try { result = json::parse(record.message); } catch (const std::exception&) { continue; }
        const auto& paths = result.at("archives").array();
        if (static_cast<double>(paths.size()) != expected) continue;  // a rejected member
        best = record; bestStop = otherStop; archives = paths;
    }
    if (!best) return {};
    json::Value extended = job;
    const double start = job.at("time").at("start").number(0.0);
    extended.at("time").at("start") = bestStop;
    extended.at("initial_conditions") = json::Value::Object{{"mode", "continue_from"},
        {"count", expected}, {"archives", json::Value(archives)}};
    extended.at("extension_of") = json::Value::Object{{"job", best->id}, {"stop", bestStop},
        {"archives", json::Value(archives)}, {"requested_start", start},
        {"requested_initial_conditions", job.at("initial_conditions")}};
    return extended;
}

// A registered chunk published without a queue job: nothing to wait for.
constexpr const char* kPublished = "(published)";

// Queue jobs of a campaign's chunks: the plan with label, point range and queue block (plus the afterok
// on the chunk before it in its line), stored as a plan reference under a deterministic id. `ids` holds,
// per chunk, a job already registered for it; the new jobs' ids are filled in. Returns the new jobs.
std::vector<dynsyslab::core::CampaignChunkJob> chunkJobs(const json::Value& planned, const std::string& campaignId,
    const std::string& label, const std::vector<detail::SweepChunkPlan>& chunks, std::vector<std::string>& ids,
    std::size_t maxConcurrent, dynsyslab::core::JobStore& store) {
    std::vector<dynsyslab::core::CampaignChunkJob> jobs;
    for (std::size_t index = 0; index < chunks.size(); ++index) {
        if (!ids[index].empty()) continue;
        const std::size_t first = chunks[index].first, points = chunks[index].count;
        json::Value child = planned;
        child.at("label") = label + "-chunk-" + std::to_string(index);
        child.at("campaign").at("id") = campaignId;
        child.at("campaign").at("point_range") = json::Value(json::Value::Array{
            json::Value(static_cast<double>(first)), json::Value(static_cast<double>(points))});
        auto submission = baseSubmission(child, store);
        if (chunks[index].after && ids.at(*chunks[index].after) != kPublished) {
            const auto& predecessor = ids.at(*chunks[index].after);
            submission.dependencies.push_back({predecessor, dynsyslab::core::DependencyCondition::afterok});
            child.at("queue").at("depends_on").array().emplace_back(json::Value::Object{
                {"job", predecessor}, {"condition", "afterok"}});
        }
        submission.arrayId = "array-" + campaignId;
        submission.arrayIndex = index;
        submission.arrayMaxConcurrent = maxConcurrent;
        submission.manifestJson = json::dump(detail::chunkReference(child));
        ids[index] = detail::chunkJobId(campaignId, first, points);
        jobs.push_back({first, points, ids[index], std::move(submission)});
    }
    return jobs;
}

}  // namespace

std::string jobSpecKey(const json::Value& job) {
    return fnv(json::dump(scientificContent(job)));
}

json::Value QueueSubmitResult::toJson() const {
    json::Value::Array ids;
    for (const auto& id : jobIds) ids.emplace_back(id);
    json::Value::Object result;
    result["job_id"] = reusedJob.empty() ? (jobIds.empty() ? std::string{} : jobIds.front())
                                         : reusedJob;
    result["job_ids"] = json::Value(std::move(ids));
    if (!arrayId.empty()) result["array_id"] = arrayId;
    if (!campaignId.empty()) result["campaign_id"] = campaignId;
    if (!reusedJob.empty()) result["reused_job"] = reusedJob;
    if (!extendedFrom.empty()) result["extended_from"] = extendedFrom;
    if (orbitCount) {
        result["orbit_count"] = static_cast<double>(orbitCount);
        result["reused_orbits"] = static_cast<double>(reusedOrbits);
        result["orbits_to_compute"] = static_cast<double>(orbitCount - reusedOrbits);
    }
    if (!extensionCandidates.array().empty()) result["extension_candidates"] = extensionCandidates;
    if (existingCampaign) result["existing_campaign"] = true;
    return json::Value(std::move(result));
}

QueueSubmitResult JobQueue::resumeCampaign(const std::string& campaignId, const json::Value& queueBlock) {
    QueueSubmitResult result;
    result.campaignId = campaignId;
    result.arrayId = "array-" + campaignId;
    result.existingCampaign = true;
    dynsyslab::core::CampaignRegistry registry(database_);
    const auto record = registry.plan(campaignId);
    if (!record) throw std::invalid_argument("unknown campaign or sweep: " + campaignId);
    dynsyslab::core::JobStore store(database_);
    std::vector<std::string> stopped;
    for (const auto& id : detail::campaignJobIds(database_, campaignId)) {
        const auto state = store.state(id);
        if (state && (state->first == JobStatus::failed || state->first == JobStatus::cancelled
                      || state->first == JobStatus::paused || state->first == JobStatus::quarantined))
            stopped.push_back(id);
    }
    (void)store.resumeJobs(stopped, "resumed: the campaign was submitted again");
    result.jobIds = std::move(stopped);

    // A registration interrupted before it became one transaction left chunks out: register them now,
    // from the stored plan, behind the registered chunks of their lines.
    auto planned = json::parse(record->planJson);
    const bool sweep = detail::isSweepJob(planned);
    const std::size_t total = campaignPointCount(planned);
    const std::size_t chunk = detail::campaignSystemsPerJob(planned);
    const std::size_t size = chunk ? chunk : 1;
    std::map<std::size_t, dynsyslab::core::CampaignChunkRecord> registered;
    for (auto& item : registry.chunks(campaignId)) registered.emplace(item.firstPoint, std::move(item));
    std::vector<bool> known(total, false);
    if (sweep) {
        dynsyslab::core::SweepPointIndex index(database_);
        const auto context = detail::sweepKeyContext(planned);
        const auto orbits = detail::sweepOrbits(planned, context);
        std::vector<std::string> keys;
        for (const auto& orbit : orbits) keys.push_back(orbit.orbitKey);
        const auto found = index.find(keys);
        std::fill(known.begin(), known.end(), true);
        for (const auto& orbit : orbits)
            if (!found.count(orbit.orbitKey)) known[orbit.point] = false;
        for (const auto& [member, point] : index.members(campaignId)) {
            ++result.orbitCount;
            if (point) ++result.reusedOrbits;
        }
    }
    // Only a registration whose chunks all have the plan's boundaries is completed: a restructured or
    // repaired campaign (CampaignRestructure.cpp) has its own boundaries and is left as it is.
    bool partial = false, planBoundaries = !registered.empty();
    std::map<std::size_t, std::size_t> plannedChunks;
    for (const auto& item : detail::sweepChunkPlan(planned, total, size)) {
        plannedChunks.emplace(item.first, item.count);
        partial = partial || !registered.count(item.first);
    }
    for (const auto& [first, item] : registered) {
        const auto found = plannedChunks.find(first);
        planBoundaries = planBoundaries && found != plannedChunks.end() && found->second == item.pointCount;
    }
    if (partial && planBoundaries) {
        json::Value queue = queueBlock;
        if (queue.isNull()) {  // `campaign resume`: the queue block of a registered chunk job
            for (const auto& [first, item] : registered) {
                if (item.jobId.empty()) continue;
                if (const auto job = find(item.jobId)) { queue = json::parse(job->manifestJson).at("queue"); break; }
            }
        }
        if (!queue.isNull()) queue.object().erase("depends_on");
        if (queue.isNull()) queue = json::Value(json::Value::Object{});
        // Chunks registered before the archive named its sweep workers follow the workers it names now.
        if (sweep && queue.at("worker_targets").isNull())
            queue.at("worker_targets") = configuredSweepWorkers(archiveRoot_);
        planned.at("queue") = queue;
        if (sweep)  // fully known chunks only publish a manifest pointing at the archives that hold them
            for (const auto& item : detail::sweepChunkPlan(planned, total, size)) {
                bool all = !registered.count(item.first);
                for (std::size_t point = item.first; all && point < item.first + item.count; ++point) all = known[point];
                if (!all) continue;
                json::Value child = planned;
                child.at("campaign").at("point_range") = json::Value(json::Value::Array{
                    json::Value(static_cast<double>(item.first)), json::Value(static_cast<double>(item.count))});
                (void)detail::executeSweepChunk(child, archiveRoot_, {}, nullptr);
            }
        const auto chunks = detail::sweepChunkPlan(planned, total, size, known);
        std::vector<std::string> ids(chunks.size());
        for (std::size_t index = 0; index < chunks.size(); ++index)
            if (const auto found = registered.find(chunks[index].first); found != registered.end())
                ids[index] = found->second.jobId.empty() ? std::string(kPublished) : found->second.jobId;
        const auto maxConcurrent = count(planned.at("queue").at("max_concurrent"), "queue.max_concurrent");
        auto jobs = chunkJobs(planned, campaignId, record->label, chunks, ids, maxConcurrent, store);
        const auto added = registry.addMissingChunks(campaignId, jobs);
        for (const auto& job : jobs) result.jobIds.push_back(job.jobId);
        result.registeredChunks = added;
    }
    if (sweep) (void)refreshSweepStatus(archiveRoot_, campaignId, true);
    return result;
}

QueueSubmitResult JobQueue::submitDetailed(const json::Value& submitted) {
    validateJob(submitted);
    (void)planJob(submitted);
    const auto job = detail::resolveJobDesign(submitted);
    dynsyslab::core::JobStore store(database_);
    QueueSubmitResult result;
    const auto& queue = job.at("queue");
    const std::string reuse = queue.at("reuse").string("none");
    if (reuse != "none" && reuse != "identical" && reuse != "extend")
        throw std::invalid_argument("queue.reuse must be none, identical or extend");

    const bool campaign = job.at("kind").string() == "solve" && hasEnabledCampaign(job);
    const std::size_t chunk = campaign ? detail::campaignSystemsPerJob(job) : 0;
    const bool sweep = campaign && detail::isSweepJob(job);
    if (sweep) (void)detail::sweepSettings(job);  // reject a malformed sweep before anything is queued
    // A sweep is always a job array, except one chunk resubmitted by campaign repair (point_range).
    const bool array = campaign && (queue.at("array").boolean(false) || chunk > 0
        || (sweep && job.at("campaign").at("point_range").isNull()));
    if (!array) {
        if (reuse == "extend") {
            if (auto extended = extendedJob(job, store); !extended.isNull()) {
                result.extendedFrom = extended.at("extension_of").at("job").string();
                result.jobIds.push_back(store.submit(baseSubmission(extended, store)));
                return result;
            }
        }
        auto submission = baseSubmission(job, store);
        if (reuse == "identical") {
            if (const auto previous = store.findBySpec(submission.specKey)) {
                result.reusedJob = previous->id;
                return result;
            }
        }
        result.extensionCandidates = extensionCandidates(job, store);
        result.jobIds.push_back(store.submit(submission));
        return result;
    }

    const std::size_t total = campaignPointCount(job);
    const std::size_t size = chunk ? chunk : 1;
    const std::string label = job.at("label").string("campaign");
    dynsyslab::core::CampaignRegistry registry(database_);
    // Identity by content (QueuePlanRef.hpp): resubmitting a campaign returns it, resumed if it was
    // stopped or failed, and never registers a copy. An explicit campaign.id names it instead.
    const auto specHash = detail::campaignSpecHash(job);
    const auto explicitId = job.at("campaign").at("id").string();
    result.campaignId = explicitId.empty() ? detail::campaignIdOfSpec(specHash) : explicitId;
    if (explicitId.empty())
        if (const auto bound = registry.campaignForSpec(specHash); bound && registry.plan(*bound))
            result.campaignId = *bound;
    if (registry.plan(result.campaignId)) return resumeCampaign(result.campaignId, queue);
    // A sweep reuses every orbit the point store already holds and queues only chunks with new ones.
    std::vector<bool> known;
    json::Value resolvedSweep;  // the sweep with its continuation origins resolved
    if (sweep) {
        dynsyslab::core::SweepPointIndex index(database_);
        auto reuse = detail::planSweepReuse(job, index, result.campaignId);
        resolvedSweep = std::move(reuse.job);
        known = std::move(reuse.pointKnown);
        result.orbitCount = reuse.orbits;
        result.reusedOrbits = reuse.reused;
    }
    const json::Value& planned = sweep ? resolvedSweep : job;
    result.arrayId = "array-" + result.campaignId;
    json::Value plan = planned;
    plan.at("campaign").at("id") = result.campaignId;
    plan.object().erase("queue");
    dynsyslab::core::CampaignRegistration registration;
    registration.plan = {result.campaignId, label, planned.at("campaign").at("kind").string("control_sweep"), total,
                         json::dump(plan), {}};
    registration.specHash = specHash;
    const std::size_t maxConcurrent = count(queue.at("max_concurrent"), "queue.max_concurrent");
    // Consecutive chunks; a continuation sweep follows lines of its first axis, each chunk after the
    // one before it in its line (SweepDesign.hpp).
    // Chunks whose orbits are all known run here and now: they only publish a manifest and registry
    // record that point at the archives holding those orbits (campaign status/validate see them).
    if (sweep) {
        for (const auto& reused : detail::sweepChunkPlan(planned, total, size)) {
            bool all = true;
            for (std::size_t point = reused.first; all && point < reused.first + reused.count; ++point) all = known[point];
            if (!all) continue;
            json::Value child = planned;
            child.at("campaign").at("id") = result.campaignId;
            child.at("campaign").at("point_range") = json::Value(json::Value::Array{
                json::Value(static_cast<double>(reused.first)), json::Value(static_cast<double>(reused.count))});
            (void)detail::executeSweepChunk(child, archiveRoot_, {}, nullptr);
        }
    }
    // Each chunk job stores a reference to the plan (QueuePlanRef.hpp), not the plan, and has a
    // deterministic id, so the registration below is the same whoever writes it.
    const auto chunks = detail::sweepChunkPlan(planned, total, size, known);
    result.jobIds.assign(chunks.size(), std::string{});
    registration.chunks = chunkJobs(planned, result.campaignId, label, chunks, result.jobIds, maxConcurrent, store);
    // One transaction: plan, spec binding, chunk records and jobs. A concurrent submit of the same spec
    // that registered first wins; this one then returns that campaign.
    if (!registry.registerCampaign(registration)) return resumeCampaign(result.campaignId, queue);
    // A sweep's status file exists from submission on (Sweep.hpp).
    if (sweep) (void)refreshSweepStatus(archiveRoot_, result.campaignId, true);
    return result;
}

}  // namespace dynsyslab::workflow
