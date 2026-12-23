#pragma once
#include "dynsyslab_viewer/SweepFigure.hpp"
#include <filesystem>
#include <string>
#include <vector>

namespace dsl {
// In the diagram's coordinate (amplitude / scale); empty when the catalogue does not know the sweep.
[[nodiscard]] std::vector<SweepFigure::SweepMark> sweepTheoryMarks(const std::filesystem::path& root, const std::string& settingsKey,
                                                                  double scale);
// The file of flips and merges that belongs to the settings group's system and parameters; empty when there is none.
[[nodiscard]] std::filesystem::path sweepClockFile(const std::filesystem::path& root, const std::string& settingsKey);
}  // namespace dsl
