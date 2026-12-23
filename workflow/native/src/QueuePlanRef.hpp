#pragma once
// Campaign plans stored once (docs/architecture/JOB_QUEUE.md, "Plans stored once"). A campaign chunk's
// queue job holds a reference manifest, dynsyslab.campaign-plan-ref/v1: its label, campaign id, point
// range and queue block. The plan itself lives once in the campaign registry (campaign_plans). The full
// job is the plan with those four fields set, exactly as the chunk manifest was written before. Older
// jobs with full manifests stay readable unchanged.

#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

// The reference manifest of a chunk job (a full chunk job: the plan plus label, point range, queue).
[[nodiscard]] json::Value chunkReference(const json::Value& chunkJob);
[[nodiscard]] bool isPlanReference(const json::Value& manifest);
// The full job of a manifest: a reference is expanded from the registry in `database`; any other
// manifest is returned as it is. Throws when the referenced plan is missing.
[[nodiscard]] std::string expandedManifest(const std::filesystem::path& database, const std::string& manifestJson);
[[nodiscard]] json::Value expandPlanReference(const json::Value& plan, const json::Value& reference);

// Content hash of a campaign's normalized spec: the resolved job without label, queue, execution,
// campaign id, chunking (systems_per_job, point_range) and the sweep's resolved origins and status
// interval. Numbers are rounded to 12 significant digits (SweepKeys.cpp). Equal for a submitted spec
// and for the plan registered from it, so stored campaigns can be matched to resubmissions.
[[nodiscard]] std::string campaignSpecHash(const json::Value& job);
// The campaign id of a spec hash (its first 64 bits, 16 hex digits, like earlier campaign ids).
[[nodiscard]] std::string campaignIdOfSpec(const std::string& specHash);
// Deterministic queue job id of a campaign chunk.
[[nodiscard]] std::string chunkJobId(const std::string& campaignId, std::size_t firstPoint, std::size_t pointCount);

// queue.worker_targets as the store keeps it: lower-case names separated by commas; empty for "all" (or none named).
[[nodiscard]] std::string workerTargets(const json::Value& names);
// The queue jobs of a campaign: the current job of each registered chunk, in point order (a job that
// campaign repair or restructure replaced is left out); the job array's tasks when no chunk is recorded.
[[nodiscard]] std::vector<std::string> campaignJobIds(const std::filesystem::path& database,
                                                      const std::string& campaignId);

}  // namespace dynsyslab::workflow::detail
