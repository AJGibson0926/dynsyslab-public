#pragma once
// Solves of the one-dimensional maps of the system library (MapSolve.cpp, docs/architecture/INTERVAL_MAPS.md).

#include <dynsyslab/workflow/Json.hpp>
#include <dynsyslab/workflow/Solve.hpp>

#include <filesystem>

namespace dynsyslab::workflow {

[[nodiscard]] bool isMapSolve(const json::Value& job);
[[nodiscard]] SolveResult executeMapSolve(
    const json::Value& job, const std::filesystem::path& archiveRoot,
    const std::filesystem::path& progressPath = {},
    const dynsyslab::core::ExecutionContext* execution = nullptr);

}  // namespace dynsyslab::workflow
