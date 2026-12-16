#pragma once
// Campaign registry: the original campaign plan and which queue job and manifest cover each
// chunk of its points. It lives beside the job store (job_manager/state.sqlite) so campaign
// status and validation can join plans, jobs and published manifests.
//
// Submission is idempotent: a campaign's id is a content hash of its normalized spec, recorded in
// campaign_specs (spec hash -> campaign id), and registerCampaign writes the plan, the spec binding,
// the chunk records and the queue jobs in one transaction. campaign_duplicates records campaigns
// found to repeat an earlier one (`campaign dedupe`); they are kept for provenance, never deleted.

#include <dynsyslab/core/JobStore.hpp>

#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct CampaignPlanRecord {
    std::string id;
    std::string label;
    std::string kind;
    std::size_t pointCount{};
    std::string planJson;  // the original campaign job, as submitted
    std::string createdUtc;
};

struct CampaignChunkRecord {
    std::string campaignId;
    std::size_t firstPoint{};
    std::size_t pointCount{};
    std::string jobId;         // empty when the chunk ran outside the queue
    std::string manifestPath;  // empty until the chunk publishes its manifest
    std::string updatedUtc;
};

// One queue job of a campaign registration: its chunk and its (deterministic) job id.
struct CampaignChunkJob {
    std::size_t firstPoint{};
    std::size_t pointCount{};
    std::string jobId;
    JobSubmission job;
};

struct CampaignRegistration {
    CampaignPlanRecord plan;
    std::string specHash;                // empty: no spec binding
    std::vector<CampaignChunkJob> chunks;
};

struct CampaignDuplicate {
    std::string campaignId;
    std::string keptId;
    std::string reason;
    std::string recordedUtc;
};

class CampaignRegistry {
public:
    explicit CampaignRegistry(const std::filesystem::path& database);
    ~CampaignRegistry();
    CampaignRegistry(const CampaignRegistry&) = delete;
    CampaignRegistry& operator=(const CampaignRegistry&) = delete;

    // Records a plan once; a second registration of the same id keeps the original.
    void registerPlan(const CampaignPlanRecord& plan);
    // Inserts or updates one chunk; empty job or manifest fields keep their stored value.
    void recordChunk(const CampaignChunkRecord& chunk);
    [[nodiscard]] std::optional<CampaignPlanRecord> plan(const std::string& id) const;
    [[nodiscard]] std::vector<CampaignPlanRecord> plans(std::size_t limit = 100) const;
    [[nodiscard]] std::vector<CampaignChunkRecord> chunks(const std::string& id) const;
    [[nodiscard]] std::vector<std::string> chunkManifestPaths(const std::string& kind) const;

    // One transaction: the plan, its spec binding, every chunk record and every queue job. Returns
    // false, writing nothing, when the plan id is already registered (a concurrent or earlier submit).
    bool registerCampaign(const CampaignRegistration& registration);
    // Completes a registered campaign whose registration was interrupted (before registration became one
    // transaction): adds, in one transaction, every chunk job whose first point has no chunk record.
    // Returns how many were added.
    std::size_t addMissingChunks(const std::string& campaignId, const std::vector<CampaignChunkJob>& chunks);
    // The campaign registered for a normalized spec hash, if any.
    [[nodiscard]] std::optional<std::string> campaignForSpec(const std::string& specHash) const;
    // Binds a spec hash to a campaign (replacing an earlier binding): migration and dedupe.
    void bindSpec(const std::string& specHash, const std::string& campaignId);
    void markDuplicate(const CampaignDuplicate& duplicate);
    [[nodiscard]] std::vector<CampaignDuplicate> duplicates() const;

private:
    struct Implementation;
    std::unique_ptr<Implementation> implementation_;
};

}  // namespace dynsyslab::core
