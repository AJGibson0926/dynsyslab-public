#pragma once
// Job kind "reference_learning": repeats a controlled solve and corrects the reference waveform its controller is given until the
// first state follows the wanted waveform (core/ReferenceLearning.hpp; docs/architecture/REFERENCE_LEARNING.md).
#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/Json.hpp>
#include <dynsyslab/workflow/Run.hpp>

#include <filesystem>

namespace dynsyslab::workflow::detail {
[[nodiscard]] json::Value planReferenceLearning(const json::Value& job);
[[nodiscard]] RunResult executeReferenceLearning(const json::Value& job, const std::filesystem::path& archiveRoot,
                                                 const std::filesystem::path& progressPath, const dynsyslab::core::ExecutionContext* execution);
}  // namespace dynsyslab::workflow::detail
