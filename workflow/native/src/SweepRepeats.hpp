#pragma once
// Orbits of a diagram that show nothing new: at the same parameters as an orbit of another start or another sweep, on the same
// periodic cycle, point for point. The point store lists them (SweepPointIndex::recordCycles) and the diagram and the starts of
// the torus view leave them out; the samples stay where they are. Every chunk is examined when it is published, and
// consolidation examines what was published before. An orbit without a period up to 32 is never a repeat: its samples add to
// the picture. The distance is resources/settings/sweeps.json, repeats.distance.
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <functional>
#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

// The settings groups of one problem (core/SweepProblem.hpp), `settingsKey`'s own first.
[[nodiscard]] std::vector<std::string> problemSettings(const core::SweepPointIndex& index, const std::string& settingsKey);

// Examines orbits held by one chunk; returns how many repeat another.
std::size_t markRepeats(core::SweepPointIndex& index, const std::vector<std::string>& problem, const std::vector<core::SweepPointRecord>& orbits,
                        const core::SweepChunkRecord& chunk, std::size_t component, double wrap);

struct RepeatCount { std::size_t examined{}, repeats{}; bool cancelled{}; };
// Examines every orbit of the problem that was not examined yet, chunk by chunk.
RepeatCount markAllRepeats(core::SweepPointIndex& index, const std::filesystem::path& root, const std::vector<std::string>& problem,
                           std::size_t component, double wrap, const std::function<void(std::size_t done, std::size_t planned)>& progress,
                           const std::function<bool()>& cancelled);

}  // namespace dynsyslab::workflow::detail
