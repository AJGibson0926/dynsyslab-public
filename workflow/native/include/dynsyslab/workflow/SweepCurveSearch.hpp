#pragma once

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>

namespace dynsyslab::workflow {

[[nodiscard]] json::Value findSweepCurves(const std::filesystem::path& archiveRoot, const json::Value& request,
                                         const core::ExecutionContext& execution);

}  // namespace dynsyslab::workflow
