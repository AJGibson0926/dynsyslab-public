#pragma once
// Job kind "analytic": one query of the CLI query commands, run as a job or experiment stage
// (docs/architecture/EXPERIMENTS.md, "Analytic stages and result tables").
//
// {"kind":"analytic", "command":"analytic" (default) | "koopman_spectral" | "observable" |
//   "krom_audit" | "special_function" | "periodic_analysis" | "lie_algebra" | "observable_closure" |
//   "mathematics" | "phase_space" | "research",
//  "query":{...the query JSON the command takes...},
//  "outputs":{"NAME":"dotted.path", ...} or ["dotted.path", ...],
//  "on_error":"fail" (default) | "record"}
//
// The result document (dynsyslab.analytic-result/v1) is written under
// <archive root>/campaigns/analytic/ and is the stage's manifest: the query, the full result, the
// named outputs (null where a path is missing, listed in "missing_outputs"), the build and the
// time taken. With "on_error":"record" a failed query is recorded (status "failed", its error)
// instead of stopping the experiment, so one bad point of a sweep does not lose the others.
#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>
#include <string>

namespace dynsyslab::workflow::detail {

[[nodiscard]] json::Value planAnalyticJob(const json::Value& job);
// `inputError`: the stage's references could not be resolved (an earlier query failed); with
// "on_error":"record" that is recorded as this query's failure, so a sweep point fails as a whole.
[[nodiscard]] RunResult executeAnalyticJob(const json::Value& job, const std::filesystem::path& archiveRoot,
                                           const std::string& inputError = {});

}  // namespace dynsyslab::workflow::detail
