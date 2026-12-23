// Campaign-wide control, duplicate campaigns and the store migration (QueueControl.hpp).
#include <dynsyslab/workflow/QueueControl.hpp>

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/workflow/Queue.hpp>

#include "QueuePlanRef.hpp"

#include <algorithm>
#include <chrono>
#include <map>
#include <stdexcept>
#include <tuple>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;
using core::JobStatus;

fs::path databaseOf(const fs::path& root) { return root / L"job_manager" / L"state.sqlite"; }

core::CampaignPlanRecord requirePlan(const core::CampaignRegistry& registry, const std::string& id) {
    auto plan = registry.plan(id);
    if (!plan) throw std::invalid_argument("unknown campaign or sweep: " + id);
    return *plan;
}

json::Value countsByStatus(core::JobStore& store, const std::vector<std::string>& ids) {
    std::map<std::string, double> counts;
    for (const auto& id : ids)
        if (const auto state = store.state(id)) counts[core::jobStatusName(state->first)] += 1.0;
    json::Value::Object result;
    for (const auto& [name, count] : counts) result[name] = count;
    return json::Value(std::move(result));
}

double seconds(std::chrono::steady_clock::time_point since) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
}

}  // namespace

json::Value campaignControl(const fs::path& root, const std::string& id, const std::string& action) {
    const auto database = databaseOf(root);
    core::CampaignRegistry registry(database);
    (void)requirePlan(registry, id);
    core::JobStore store(database);
    const auto ids = detail::campaignJobIds(database, id);
    std::size_t changed = 0;
    if (action == "cancel") changed = store.cancelJobs(ids, "cancelled with campaign " + id);
    else if (action == "pause") changed = store.pauseJobs(ids);
    else if (action == "resume") {
        // Requeues stopped jobs and registers chunks an interrupted registration left out (Queue.hpp).
        const auto resumed = JobQueue(root).resumeCampaign(id);
        changed = resumed.jobIds.size();
        const auto all = detail::campaignJobIds(database, id);
        return json::Value::Object{{"schema", "dynsyslab.campaign-control/v1"}, {"campaign_id", id},
            {"action", action}, {"jobs", static_cast<double>(all.size())}, {"changed", static_cast<double>(changed)},
            {"registered_chunks", static_cast<double>(resumed.registeredChunks)}, {"status", countsByStatus(store, all)}};
    }
    else throw std::invalid_argument("campaign control is cancel, pause or resume");
    return json::Value::Object{{"schema", "dynsyslab.campaign-control/v1"}, {"campaign_id", id},
        {"action", action}, {"jobs", static_cast<double>(ids.size())}, {"changed", static_cast<double>(changed)},
        {"status", countsByStatus(store, ids)}};
}

json::Value campaignPriority(const fs::path& root, const std::string& id, int priority) {
    const auto database = databaseOf(root);
    core::CampaignRegistry registry(database);
    (void)requirePlan(registry, id);
    core::JobStore store(database);
    const auto ids = detail::campaignJobIds(database, id);
    const auto changed = store.setPriority(ids, priority);
    return json::Value::Object{{"schema", "dynsyslab.campaign-control/v1"}, {"campaign_id", id},
        {"action", "priority"}, {"priority", static_cast<double>(priority)}, {"jobs", static_cast<double>(ids.size())},
        {"changed", static_cast<double>(changed)}};
}

json::Value campaignWorkers(const fs::path& root, const std::string& id, const json::Value& targets) {
    if (targets.array().empty()) throw std::invalid_argument("name the workers: 'local', 'all' or host names");
    const auto names = detail::workerTargets(targets);
    const auto database = databaseOf(root);
    core::CampaignRegistry registry(database);
    (void)requirePlan(registry, id);
    core::JobStore store(database);
    const auto ids = detail::campaignJobIds(database, id);
    const auto changed = store.setWorkerTargets(ids, names);
    return json::Value::Object{{"schema", "dynsyslab.campaign-control/v1"}, {"campaign_id", id},
        {"action", "workers"}, {"workers", names.empty() ? "all" : names}, {"jobs", static_cast<double>(ids.size())},
        {"changed", static_cast<double>(changed)}};
}

namespace {

struct Candidate {
    core::CampaignPlanRecord plan;
    std::string hash;
    std::size_t published{}, completed{};
    std::vector<std::string> jobs;
};

// Spec hash of a stored plan; empty when the plan cannot be read.
std::string planHash(const core::CampaignPlanRecord& plan) {
    try { return detail::campaignSpecHash(json::parse(plan.planJson)); }
    catch (const std::exception&) { return {}; }
}

Candidate describe(const fs::path& database, core::CampaignRegistry& registry, core::JobStore& store,
                   const core::CampaignPlanRecord& plan) {
    Candidate item{plan, planHash(plan)};
    for (const auto& chunk : registry.chunks(plan.id)) item.published += chunk.manifestPath.empty() ? 0 : 1;
    item.jobs = detail::campaignJobIds(database, plan.id);
    for (const auto& id : item.jobs)
        if (const auto state = store.state(id); state && state->first == JobStatus::completed) ++item.completed;
    return item;
}

json::Value candidateJson(const Candidate& item, core::JobStore& store) {
    return json::Value::Object{{"campaign_id", item.plan.id}, {"label", item.plan.label},
        {"created_utc", item.plan.createdUtc}, {"published_chunks", static_cast<double>(item.published)},
        {"jobs", countsByStatus(store, item.jobs)}};
}

}  // namespace

json::Value campaignDedupe(const fs::path& root, const CampaignDedupeOptions& options) {
    const auto database = databaseOf(root);
    core::CampaignRegistry registry(database);
    core::JobStore store(database);
    std::map<std::string, Candidate> byId;
    std::map<std::string, std::vector<std::string>> groups;  // spec hash -> campaign ids
    for (const auto& plan : registry.plans(1000000)) {
        auto item = describe(database, registry, store, plan);
        if (!item.hash.empty()) groups[item.hash].push_back(plan.id);
        byId.emplace(plan.id, std::move(item));
    }
    // Pairs to settle: each group's survivor and its duplicates, then explicit pairs.
    std::vector<std::tuple<std::string, std::string, std::string>> pairs;  // duplicate, kept, reason
    json::Value::Array groupReports;
    for (auto& [hash, ids] : groups) {
        if (ids.size() < 2) continue;
        std::sort(ids.begin(), ids.end(), [&](const std::string& a, const std::string& b) {
            const auto& x = byId.at(a); const auto& y = byId.at(b);
            const bool keepX = options.keep.count(a) != 0, keepY = options.keep.count(b) != 0;
            if (keepX != keepY) return keepX;
            if (x.published != y.published) return x.published > y.published;
            if (x.completed != y.completed) return x.completed > y.completed;
            return std::tie(x.plan.createdUtc, x.plan.id) < std::tie(y.plan.createdUtc, y.plan.id);
        });
        json::Value::Array duplicates;
        for (std::size_t index = 1; index < ids.size(); ++index) {
            pairs.emplace_back(ids[index], ids.front(), "same spec hash " + hash);
            duplicates.push_back(candidateJson(byId.at(ids[index]), store));
        }
        groupReports.emplace_back(json::Value::Object{{"spec_hash", hash},
            {"kept", candidateJson(byId.at(ids.front()), store)}, {"duplicates", json::Value(std::move(duplicates))}});
    }
    for (const auto& [duplicate, kept] : options.duplicates) {
        if (!byId.count(duplicate) || !byId.count(kept))
            throw std::invalid_argument("--duplicate names an unknown campaign: " + duplicate + "=" + kept);
        pairs.erase(std::remove_if(pairs.begin(), pairs.end(),
            [&](const auto& pair) { return std::get<0>(pair) == duplicate; }), pairs.end());
        pairs.emplace_back(duplicate, kept, "declared duplicate");
    }
    json::Value::Array actions;
    for (const auto& [duplicate, kept, reason] : pairs) {
        const auto& item = byId.at(duplicate);
        std::size_t cancelled = 0;
        if (options.apply) {
            cancelled = store.cancelJobs(item.jobs, "duplicate of campaign " + kept);
            registry.markDuplicate({duplicate, kept, reason, {}});
            if (!item.hash.empty()) registry.bindSpec(item.hash, kept);  // its spec resubmitted returns the kept one
            const auto& keptHash = byId.at(kept).hash;
            if (!keptHash.empty()) registry.bindSpec(keptHash, kept);
        }
        actions.emplace_back(json::Value::Object{{"duplicate", duplicate}, {"kept", kept}, {"reason", reason},
            {"cancelled_jobs", static_cast<double>(cancelled)}});
    }
    // Point-store member rows of sweep ids with no registered plan: left by submissions that failed
    // before registering. Only planned-orbit rows go; computed orbits and archives stay.
    json::Value::Array orphans;
    {
        core::SweepPointIndex index(database);
        for (const auto& [sweep, rows] : index.memberCounts()) {
            if (byId.count(sweep)) continue;
            std::size_t removed = 0;
            if (options.apply && options.pruneMembers) removed = index.removeMembers(sweep);
            orphans.emplace_back(json::Value::Object{{"sweep_id", sweep}, {"member_rows", static_cast<double>(rows)},
                                                     {"removed", static_cast<double>(removed)}});
        }
    }
    json::Value::Array recorded;
    for (const auto& item : registry.duplicates())
        recorded.emplace_back(json::Value::Object{{"campaign_id", item.campaignId}, {"kept", item.keptId},
            {"reason", item.reason}, {"recorded_utc", item.recordedUtc}});
    return json::Value::Object{{"schema", "dynsyslab.campaign-dedupe/v1"}, {"applied", options.apply},
        {"campaigns", static_cast<double>(byId.size())}, {"groups", json::Value(std::move(groupReports))},
        {"actions", json::Value(std::move(actions))}, {"orphan_members", json::Value(std::move(orphans))},
        {"recorded_duplicates", json::Value(std::move(recorded))}};
}

json::Value queueMigrate(const fs::path& root, const QueueMigrationOptions& options) {
    const auto database = databaseOf(root);
    if (!fs::exists(database)) throw std::invalid_argument("no job store at " + database.u8string());
    std::error_code ignored;
    const auto bytesBefore = static_cast<double>(fs::file_size(database, ignored));
    auto started = std::chrono::steady_clock::now();
    core::JobStore store(database);  // adds the scheduler columns and indexes (JobReadiness.cpp)
    core::CampaignRegistry registry(database);
    const double schemaSeconds = seconds(started);

    // Spec bindings of campaigns registered before content ids: unambiguous hashes only (campaign dedupe
    // settles groups of several campaigns).
    std::map<std::string, std::vector<std::string>> byHash;
    const auto plans = registry.plans(1000000);
    for (const auto& plan : plans)
        if (const auto hash = planHash(plan); !hash.empty()) byHash[hash].push_back(plan.id);
    std::size_t bound = 0;
    json::Value::Array ambiguous;
    for (const auto& [hash, ids] : byHash) {
        if (ids.size() == 1) {
            if (!registry.campaignForSpec(hash)) { registry.bindSpec(hash, ids.front()); ++bound; }
            continue;
        }
        json::Value::Array members;
        for (const auto& id : ids) members.emplace_back(id);
        ambiguous.emplace_back(json::Value::Object{{"spec_hash", hash}, {"campaigns", json::Value(std::move(members))},
            {"bound_to", registry.campaignForSpec(hash).value_or("")}});
    }

    json::Value compaction;
    if (options.compact) {
        started = std::chrono::steady_clock::now();
        std::size_t checked = 0, rewritten = 0, mismatched = 0, skippedStatus = 0;
        double bytesOld = 0.0, bytesNew = 0.0;
        for (const auto& plan : plans) {
            json::Value planJson;
            try { planJson = json::parse(plan.planJson); } catch (const std::exception&) { continue; }
            std::vector<core::JobStore::ManifestReplacement> batch;
            for (const auto& id : store.arrayJobIds("array-" + plan.id)) {
                auto job = store.find(id);
                if (!job) continue;
                const bool finished = job->status == JobStatus::completed || job->status == JobStatus::failed
                    || job->status == JobStatus::cancelled;
                const bool unstarted = job->status == JobStatus::queued || job->status == JobStatus::paused
                    || job->status == JobStatus::reserved || job->status == JobStatus::quarantined;
                if (!finished && !(options.compactUnstarted && unstarted)) { ++skippedStatus; continue; }
                ++checked;
                json::Value manifest;
                try { manifest = json::parse(job->manifestJson); } catch (const std::exception&) { ++mismatched; continue; }
                if (detail::isPlanReference(manifest)) continue;
                const auto reference = detail::chunkReference(manifest);
                // Rewritten only when the reference expands to exactly the stored manifest.
                if (json::dump(detail::expandPlanReference(planJson, reference)) != json::dump(manifest)) {
                    ++mismatched;
                    continue;
                }
                auto text = json::dump(reference);
                bytesOld += static_cast<double>(job->manifestJson.size());
                bytesNew += static_cast<double>(text.size());
                batch.push_back({id, std::move(text), job->manifestJson.size()});
                if (batch.size() >= 100) { rewritten += store.replaceManifests(batch); batch.clear(); }
            }
            if (!batch.empty()) rewritten += store.replaceManifests(batch);
        }
        compaction = json::Value::Object{{"checked", static_cast<double>(checked)},
            {"rewritten", static_cast<double>(rewritten)}, {"not_reproducible", static_cast<double>(mismatched)},
            {"left_for_status", static_cast<double>(skippedStatus)}, {"manifest_bytes_before", bytesOld},
            {"manifest_bytes_after", bytesNew}, {"seconds", seconds(started)}};
    }
    json::Value vacuum;
    if (options.vacuum) {
        const auto space = fs::space(database.parent_path(), ignored);
        if (!ignored && static_cast<double>(space.available) < 1.1 * bytesBefore)
            throw std::runtime_error("VACUUM needs free space about the store's size; free disk space first");
        started = std::chrono::steady_clock::now();
        store.vacuum();
        vacuum = json::Value::Object{{"seconds", seconds(started)}};
    }
    return json::Value::Object{{"schema", "dynsyslab.queue-migration/v1"},
        {"database", database.generic_u8string()}, {"bytes_before", bytesBefore},
        {"bytes_after", static_cast<double>(fs::file_size(database, ignored))},
        {"schema_seconds", schemaSeconds}, {"campaigns", static_cast<double>(plans.size())},
        {"spec_bindings_added", static_cast<double>(bound)}, {"ambiguous_specs", json::Value(std::move(ambiguous))},
        {"compaction", compaction}, {"vacuum", vacuum}};
}

}  // namespace dynsyslab::workflow
