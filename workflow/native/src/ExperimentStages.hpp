#pragma once
// Experiment stage kinds beyond plain jobs (EXPERIMENTS.md, "Sweeps and selection"):
//
//   sweep   {"id": "delays", "sweep": {"variables": {"delays": [50, 100], "rank": [2, 4]},
//            "mode": "product" | "zip", "stages": [{"id": "basis", "job": {...}}, ...]}}
//           copies its block of stages once per point (product: first variable slowest), as
//           DELAYS_K_BASIS, with ${sweep.NAME} replaced by the point's value (a whole string
//           becomes the JSON value) and references to the block's own stages renamed.
//   select  {"id": "best", "select": {"sweep": "delays", "stage": "score", "object": "report",
//            "metric": "validation.crossings", "goal": "minimize", "reduce": "mean"}}
//           scores each point's STAGE output by a metadata path (or "array:NAME") of a
//           validation section and stands for the winner; ${best.archive} is its archive (or, with
//           "stands_for": INNER, the archive of that other stage of the winning point) and
//           ${best.manifest} the selection record (every candidate, its score, the rejects).
//   table   {"id": "flips", "table": {"sweep": "grid", "stage": "cascade", "columns": {"NAME": "path"}}}
//           one row per point of the sweep (or "candidates": [stage ids]): the point's variables and
//           the stage's results (an analytic stage's named outputs, or "columns" paths into its result
//           or its primary archive's metadata). ResultTable.cpp writes JSON, CSV and a figure NPZ.
#include <dynsyslab/workflow/Json.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>
#include <string>

namespace dynsyslab::workflow::experiment_detail {

// Replaces sweep stages by their copies and select stages by "select" jobs over the candidates;
// records the points under "sweeps".
void expandSweepsAndSelects(json::Value& expanded);

// The result document of a stage: an analytic result (its "result", named outputs, status) or the
// metadata of an archive.
struct StageResult {
    json::Value base, outputs;
    std::string status, error;
};
[[nodiscard]] StageResult loadStageResult(const std::filesystem::path& path);

// The "result_table" job a table stage stands for (rows reference ${member.result}).
[[nodiscard]] json::Value tableStageJob(const std::string& id, const json::Value& spec,
                                        const json::Value::Object& sweeps, const std::string& label);
// Runs a resolved "result_table" job: writes STEM.table.json and STEM.table.csv and a figure NPZ.
[[nodiscard]] RunResult runResultTable(const json::Value& job, const std::filesystem::path& archiveRoot,
                                       const std::filesystem::path& stem);

// Runs a resolved "select" job and writes its selection record to `record`.
[[nodiscard]] RunResult runSelect(const json::Value& job, const std::filesystem::path& record);

}  // namespace dynsyslab::workflow::experiment_detail
