#pragma once

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/Json.hpp>

namespace dynsyslab::workflow {

json::Value evaluatePeriodicCurvesRange(const json::Value& request,
                                         const core::ExecutionContext* execution = nullptr);

}  // namespace dynsyslab::workflow
