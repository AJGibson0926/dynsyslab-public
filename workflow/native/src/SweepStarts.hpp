#pragma once
// The starts of a refinement: those of the sweep it refines, and one on each attractor that the diagram already shows in the range.
//
// A sweep runs the same few starts at every parameter value, and an attractor whose basin holds none of them is missed there, however
// fine the values. A start on the attractor itself reaches it at the values around, as long as it is in its basin there: attractors
// move little with the parameter, their basin boundaries (Grebogi, Ott & Yorke 1987, Science 238) seldom that close.
#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

// `job` is the refinement's plan, `at` some parameter values across its range, `slice` null for one parameter axis. Returns how many
// starts were added; none for a sweep whose starts are not listed one by one or whose archive cannot tell the attractors.
std::size_t addKnownAttractors(const std::filesystem::path& archiveRoot, const std::string& source, const std::vector<double>& at,
                               const json::Value& slice, json::Value& job);

}  // namespace dynsyslab::workflow::detail
