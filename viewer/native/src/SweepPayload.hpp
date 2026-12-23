#pragma once
// Parameter-sweep status files (dynsyslab.sweep-status/v1; docs/architecture/PARAMETER_SWEEPS.md) as
// a live bifurcation diagram, one page per value of a second axis, with the progress at the end of
// the title. Views: "sweep_bifurcation" scatters every section sample of the sweep's orbits against the
// first axis, coloured by start index (fixed palette, legend below when there are several starts);
// "sweep_bifurcation_mono" draws all starts in one colour; "sweep_union" draws every orbit the point
// store holds for the sweep's settings group, from any sweep, coloured by the sweep that computed it;
// "sweep_composite" (listed first) draws every orbit of the same problem, whatever its start, time grid or
// solver (settings groups equal but for initial_conditions, time, solver and block size), one colour per
// sweep, named by the sweep's label. The Viewer draws them with SweepPlot.hpp.
// Chunk archives are immutable and cached; a redraw reads only new ones.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

struct SweepSheetCatalog;

[[nodiscard]] bool isSweepStatus(const dynsyslab::core::json::Value& document);
[[nodiscard]] Payload buildMapShadowPayload(const dynsyslab::core::json::Value& document, const std::string& source);
// `source` is the status file's path: result files are relative to its folder.
[[nodiscard]] Payload buildSweepPayload(const dynsyslab::core::json::Value& status, const std::string& source,
                                        const std::string& view = "sweep_bifurcation", bool statusOnly = false);
// Categorical colours in fixed order: start (or sweep) i uses entry i modulo the size.
[[nodiscard]] const std::vector<std::string>& sweepPalette();
// Series colour `index`: the palette, then its hues darker and lighter in turn (distinct past 8 series).
[[nodiscard]] std::string sweepColor(std::size_t index);

// The status file's update_counter; nullopt when the file cannot be read right now (being replaced).
[[nodiscard]] std::optional<double> sweepUpdateCounter(const std::filesystem::path& statusFile);
// The views over several sweeps (sweep_composite, sweep_union) follow every sweep of the status file's
// archive root: the sum of all update counters in <root>/sweeps/*/status.json (rises when any sweep
// publishes, or a new sweep starts).
std::optional<double> sweepGroupCounter(const std::filesystem::path& statusFile,
    const SweepSheetCatalog* sheet = nullptr);

// Live refresh (Workbench timer): observe() returns true when the shown sweep's counter changed since
// the last observation of the same source; the first sight of a source only records it (it was just
// drawn).
class SweepRefresh {
public:
    bool observe(const std::string& source, double counter);
    // Whether a live redraw may start: `seconds` is the wall clock and `processor` the processor time this program has used, both in
    // seconds. Redraws (reading, colouring and rasters, on whichever threads) may keep `share` of one core busy on average, and
    // none waits longer than `longest`. A true answer starts the next measurement.
    bool due(double seconds, double processor, double share, double longest);
private:
    double begun_ = -1.0, used_{};
    std::string source_;
    double counter_ = -1.0;
};

}  // namespace dsl
