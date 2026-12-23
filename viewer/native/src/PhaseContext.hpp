#pragma once
#include "dynsyslab_viewer/Model.hpp"
#include <atomic>
#include <functional>
namespace dsl {
json::Value callPhaseSidecar(const json::Value &request, const std::filesystem::path &archives,
                             const std::atomic_bool *cancelled = nullptr);
// Runs any compute job (dynsyslab.compute-job/v1) in this process and returns the workflow result, whose "archives" it wrote.
json::Value callWorkflowJob(const json::Value& job, const std::filesystem::path& archives,
                            const std::atomic_bool* cancelled = nullptr);
json::Value callSweepSidecar(const json::Value& request, const std::filesystem::path& archives);
// Pauses, resumes or cancels a sweep. Resuming also submits chunks an interrupted submission left out.
json::Value callCampaignControl(const std::string& campaign, const std::string& action, const std::filesystem::path& archives);
using SweepCurveProgressSink = std::function<void(const std::string&, std::size_t, std::size_t)>;
json::Value callSweepCurvesSidecar(const json::Value& request, const std::filesystem::path& archives,
                                   const SweepCurveProgressSink& progress = {});
// Makes the sweeps of a diagram one and combines their files (workflow/Sweep.hpp, consolidateSweeps).
json::Value callSweepConsolidateSidecar(const json::Value& request, const std::filesystem::path& archives,
                                        const SweepCurveProgressSink& progress, const std::atomic_bool& cancelled);
json::Value callSweepLabelsSidecar(const json::Value& request, const std::filesystem::path& archives);
json::Value callSweepTrajectorySidecar(const json::Value& request, const std::filesystem::path& archives);
void appendPhaseSurfaces(Figure &, const json::Value &, std::size_t, double, double);
void appendPhaseContext(Figure &figure, const json::Value &metadata, const json::Value &result);
} // namespace dsl
