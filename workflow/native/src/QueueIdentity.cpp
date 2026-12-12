// Plans by reference and campaign identity from the public API (QueueControl.hpp).
#include <dynsyslab/workflow/QueueControl.hpp>

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/JobStore.hpp>

#include "CampaignDesign.hpp"
#include "QueuePlanRef.hpp"

#include <stdexcept>

namespace dynsyslab::workflow {
namespace {

std::filesystem::path databaseOf(const std::filesystem::path& root) {
    return root / L"job_manager" / L"state.sqlite";
}

}  // namespace

json::Value expandedJob(const std::filesystem::path& archiveRoot, const std::string& jobId) {
    const auto database = databaseOf(archiveRoot);
    const auto job = core::JobStore(database).find(jobId);
    if (!job) throw std::invalid_argument("unknown queue job: " + jobId);
    const bool reference = detail::isPlanReference(json::parse(job->manifestJson));
    return json::Value::Object{{"schema", "dynsyslab.queue-job-manifest/v1"}, {"job_id", jobId},
        {"reference", reference}, {"stored_bytes", static_cast<double>(job->manifestJson.size())},
        {"manifest", json::parse(detail::expandedManifest(database, job->manifestJson))}};
}

json::Value campaignIdentity(const std::filesystem::path& archiveRoot, const json::Value& spec) {
    // Hashed exactly as a submission hashes it (QueueSubmit.cpp): the resolved job.
    const auto job = detail::resolveJobDesign(spec);
    const auto hash = detail::campaignSpecHash(job);
    const auto explicitId = job.at("campaign").at("id").string();
    std::string id = explicitId.empty() ? detail::campaignIdOfSpec(hash) : explicitId;
    bool registered = false;
    const auto database = databaseOf(archiveRoot);
    if (std::filesystem::exists(database)) {
        core::CampaignRegistry registry(database);
        if (explicitId.empty())
            if (const auto bound = registry.campaignForSpec(hash); bound && registry.plan(*bound)) id = *bound;
        registered = registry.plan(id).has_value();
    }
    return json::Value::Object{{"schema", "dynsyslab.campaign-identity/v1"}, {"spec_hash", hash},
        {"campaign_id", id}, {"registered", registered}};
}

json::Value campaignJobs(const std::filesystem::path& archiveRoot, const std::string& campaignId) {
    const auto database = databaseOf(archiveRoot);
    if (!core::CampaignRegistry(database).plan(campaignId))
        throw std::invalid_argument("unknown campaign or sweep: " + campaignId);
    core::JobStore store(database);
    json::Value::Array jobs;
    for (const auto& id : detail::campaignJobIds(database, campaignId)) {
        const auto state = store.state(id);
        jobs.emplace_back(json::Value::Object{{"job_id", id},
            {"status", state ? core::jobStatusName(state->first) : std::string("missing")}});
    }
    return json::Value::Object{{"schema", "dynsyslab.campaign-jobs/v1"}, {"campaign_id", campaignId},
        {"jobs", json::Value(std::move(jobs))}};
}

}  // namespace dynsyslab::workflow
