// Campaign plans stored once, and campaign identity by content (QueuePlanRef.hpp).
#include "QueuePlanRef.hpp"

#include "SweepDesign.hpp"

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/Hierarchy.hpp>

#include <set>
#include <stdexcept>
#include <utility>
#include <variant>

namespace dynsyslab::workflow::detail {

namespace {
constexpr const char* kReferenceSchema = "dynsyslab.campaign-plan-ref/v1";
}

json::Value chunkReference(const json::Value& chunkJob) {
    const auto& job = std::as_const(chunkJob);
    const auto& campaign = job.at("campaign");
    return json::Value::Object{{"schema", job.at("schema")}, {"kind", job.at("kind")}, {"label", job.at("label")},
        {"campaign", json::Value::Object{{"enabled", true}, {"id", campaign.at("id")},
                                         {"point_range", campaign.at("point_range")}}},
        {"plan_ref", json::Value::Object{{"schema", kReferenceSchema}, {"campaign_id", campaign.at("id")}}},
        {"queue", job.at("queue")}};
}

bool isPlanReference(const json::Value& manifest) {
    return std::as_const(manifest).at("plan_ref").at("schema").string("") == kReferenceSchema;
}

json::Value expandPlanReference(const json::Value& plan, const json::Value& reference) {
    const auto& ref = std::as_const(reference);
    json::Value job = plan;
    job.at("label") = ref.at("label");
    job.at("campaign").at("id") = ref.at("campaign").at("id");
    job.at("campaign").at("point_range") = ref.at("campaign").at("point_range");
    if (!ref.at("queue").isNull()) job.at("queue") = ref.at("queue");
    return job;
}

std::string expandedManifest(const std::filesystem::path& database, const std::string& manifestJson) {
    // Cheap test first: most manifests are not references and need no parse here.
    if (manifestJson.find(kReferenceSchema) == std::string::npos) return manifestJson;
    const auto reference = json::parse(manifestJson);
    if (!isPlanReference(reference)) return manifestJson;
    const auto id = std::as_const(reference).at("plan_ref").at("campaign_id").string();
    core::CampaignRegistry registry(database);
    const auto plan = registry.plan(id);
    if (!plan) throw std::runtime_error("the campaign plan " + id + " referenced by a queue job is missing");
    return json::dump(expandPlanReference(json::parse(plan->planJson), reference));
}

std::string campaignSpecHash(const json::Value& submitted) {
    json::Value content = submitted;
    for (const char* key : {"label", "queue", "execution", "plan_ref"}) content.object().erase(key);
    if (!std::as_const(content).at("campaign").isNull()) {
        auto& campaign = content.at("campaign").object();
        for (const char* key : {"id", "point_range", "systems_per_job"}) campaign.erase(key);
        if (const auto found = campaign.find("sweep"); found != campaign.end()
            && std::holds_alternative<json::Value::Object>(found->second.storage())) {
            found->second.object().erase("origins");
            found->second.object().erase("status_interval_seconds");
        }
    }
    return sweepHash(content);
}

std::string campaignIdOfSpec(const std::string& specHash) { return specHash.substr(0, 16); }

std::string chunkJobId(const std::string& campaignId, std::size_t firstPoint, std::size_t pointCount) {
    return core::stableIdentifier(campaignId + "|chunk|" + std::to_string(firstPoint) + "|" + std::to_string(pointCount));
}

std::vector<std::string> campaignJobIds(const std::filesystem::path& database, const std::string& campaignId) {
    core::CampaignRegistry registry(database);
    std::vector<std::string> ids;
    std::set<std::string> seen;
    for (const auto& chunk : registry.chunks(campaignId))  // the current job of each chunk, in point order
        if (!chunk.jobId.empty() && seen.insert(chunk.jobId).second) ids.push_back(chunk.jobId);
    if (ids.empty()) ids = core::JobStore(database).arrayJobIds("array-" + campaignId);
    return ids;
}

}  // namespace dynsyslab::workflow::detail
