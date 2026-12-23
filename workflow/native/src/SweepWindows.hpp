#pragma once
// "Search for coexisting attractors", the part that needs no lucky start: the windows of the range in which a cycle attracts
// (core/StableWindows.hpp), each followed by a small sweep of its own that starts on the cycle. docs/PARAMETER_SWEEPS.md.
#include <dynsyslab/core/LogDistanceAxis.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <string>

namespace dynsyslab::workflow::detail {

struct SweepWindowSearch {
    json::Value::Array sweeps;             // the submission of each window followed
    std::size_t found{}, shown{}, left{};  // windows in the range; those the diagram shows already; those beyond the limit
    std::size_t cycles{};                  // collected by Newton's method
};
// `job` is the refinement's plan; `points` its number of parameter values, shared out between the windows. Nothing for a system
// whose equations the period map cannot take, or one without a wrapped coordinate.
[[nodiscard]] SweepWindowSearch followStableWindows(const std::filesystem::path& archiveRoot, const std::string& source, double first, double last,
                                                    const json::Value& slice, std::size_t points, const json::Value& job);

}  // namespace dynsyslab::workflow::detail
