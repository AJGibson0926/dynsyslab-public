#pragma once
#include <dynsyslab/core/Json.hpp>

#include <string>

namespace dynsyslab::workflow::detail {

// Identity of the pipeline that is running: a SHA-256 over the DynSysLab binaries loaded with this
// code (the module holding it and every dynsyslab* library beside it). Any rebuild changes it, so an
// experiment reuses a stage only when the same pipeline computed it: change a method, rerun the same
// experiment, and the changed stages recompute. Computed once per process.
[[nodiscard]] const std::string& pipelineFingerprint();

// The state of every existing file a job names (except its outputs, job_file and label): the content of
// files up to 16 MiB, the size and modification time of larger ones. Part of a result's identity.
[[nodiscard]] std::string inputFilesState(const core::json::Value& job);

}  // namespace dynsyslab::workflow::detail
