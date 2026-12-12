// `sweep labels --submit` (Sweep.hpp): the labelling of sweep chunks as low-priority queue jobs on the
// archive root's job store. docs/architecture/SWEEP_COLOURING.md, "Backfill".
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/CampaignRegistry.hpp>

#include <algorithm>

namespace dynsyslab::workflow {
namespace fs = std::filesystem;
namespace {

json::Value labelsJob(const std::vector<std::string>& sweeps, const std::vector<std::string>& runs, int priority) {
    json::Value::Array sweepList, runList;
    for (const auto& sweep : sweeps) sweepList.emplace_back(sweep);
    for (const auto& run : runs) runList.emplace_back(run);
    return json::Value::Object{{"schema", "dynsyslab.compute-job/v1"}, {"kind", "sweep_labels"},
        {"label", "sweep labels"},
        {"sweep_labels", json::Value(json::Value::Object{{"sweeps", json::Value(std::move(sweepList))},
                                                          {"runs", json::Value(std::move(runList))}})},
        {"queue", json::Value(json::Value::Object{{"priority", static_cast<double>(priority)}, {"retry_limit", 1.0}})}};
}

}  // namespace

json::Value submitSweepLabels(const fs::path& archiveRoot, const std::vector<std::string>& sweeps,
                              const std::vector<std::string>& runs, std::size_t every, int priority) {
    const auto target = fs::absolute(archiveRoot);
    JobQueue queue(target);
    json::Value::Array ids;
    // Now: whatever is published. Then one job after every `every`-th chunk job of each sweep (and its
    // last), so labels follow the sweep as it publishes; each finds only the chunks still unlabelled.
    ids.emplace_back(queue.submit(labelsJob(sweeps, runs, priority)));
    core::CampaignRegistry registry(target / L"job_manager" / L"state.sqlite");
    for (const auto& sweep : sweeps) {
        const auto id = resolveSweepId(target, sweep);
        std::vector<std::string> pending;
        for (const auto& chunk : registry.chunks(id))
            if (!chunk.jobId.empty() && chunk.manifestPath.empty()) pending.push_back(chunk.jobId);
        for (std::size_t i = 0; i < pending.size(); ++i) {
            if ((i + 1) % std::max<std::size_t>(1, every) && i + 1 != pending.size()) continue;
            auto job = labelsJob({id}, {}, priority);
            job.at("queue").object()["depends_on"] = json::Value(json::Value::Array{
                json::Value(json::Value::Object{{"job", pending[i]}, {"condition", "afterany"}})});
            ids.emplace_back(queue.submit(job));
        }
    }
    return json::Value::Object{{"schema", "dynsyslab.sweep-labels-submit/v1"}, {"job_ids", json::Value(std::move(ids))},
                               {"priority", static_cast<double>(priority)}};
}

}  // namespace dynsyslab::workflow
