#pragma once
// The first bifurcation diagram of a driven system over its drive amplitude, from nothing but the system and its parameters:
//   1. theory (core/BifurcationMarks.hpp) gives the scale on which things change: the Melnikov threshold, the strong-drive bands;
//   2. a quick scout (largest Lyapunov exponent of the period map at a few hundred amplitudes) goes up from zero, one such scale
//      at a time, until the drive is well past the last chaos: this sets the range;
//   3. three sweeps of nested grids fill the range, coarse to fine, each at a higher queue priority than the next, up to the
//      density that a fully zoomed-out diagram can show. They are ordinary sweeps, saved and refined like any other.
// The end of chaos is numerical evidence at the scout's resolution: narrow windows and small basins can be missed.
#include <dynsyslab/core/Json.hpp>

#include <filesystem>

namespace dynsyslab::workflow {

// Request dynsyslab.sweep-starter/v1: system {name, parameters, driver {frequency_hz, phase_rad}}; optional starts, scale (the
// diagram shows amplitude / scale) and axis, last (skips the scout), points, label, submit (true), labels (true).
// Reply: theory, chaos {last, scouted_to, values}, range, passes (dynsyslab.sweep-submit/v1) and jobs (when submit is false).
// Defaults: resources/settings/sweeps.json, "starter".
[[nodiscard]] core::json::Value submitStarterDiagram(const std::filesystem::path& archiveRoot, const core::json::Value& request);

}  // namespace dynsyslab::workflow
