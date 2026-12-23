#pragma once
// Result documents for a program that shows them itself (the Solver's tray): what the Viewer would draw of one, and which
// parameter sweeps are the systems' bifurcation diagrams.
#include "dynsyslab_viewer/Model.hpp"

#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace dsl {

[[nodiscard]] Payload documentPayload(const std::filesystem::path& source, const std::string& view);
// Where sweeps are looked for: this archive, and the others listed in its management/sweep-archives.json
// ({"schema": "dynsyslab.sweep-archives/v1", "archives": [folders with a "sweeps" folder in them]}).
[[nodiscard]] std::vector<std::filesystem::path> sweepArchives(const std::filesystem::path& archiveRoot);
void addSweepArchive(const std::filesystem::path& archiveRoot, std::filesystem::path folder);
// The status file of the sweep that stands for each system's diagram: one axis before two, then the parameters with the most
// points over all their sweeps, then the most points of its own. For `system` with these `parameters` the sweep made at the same
// ones comes first: before all else a damped system gets no undamped sweep (nor the reverse) while there is another, and then the
// fewest parameters differ; the swept one is not compared. Sweeps of an unknown system are listed under their file.
[[nodiscard]] std::map<std::string, std::filesystem::path> bifurcationDiagrams(const std::filesystem::path& archiveRoot,
    const std::string& system = {}, const std::map<std::string, double>& parameters = {});

}  // namespace dsl
