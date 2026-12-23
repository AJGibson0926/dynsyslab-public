#pragma once
// family_certificate design's "level_frames" and "tilt":"auto" (LevelFrameQuery.cpp; core/LevelFrames.hpp).
#include <dynsyslab/core/LevelFrames.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <string>
#include <vector>

namespace dynsyslab::workflow {

// Flip parameters gamma_k from numbers or from a flip_cascade report's flips (amplitude / kappa, or parameter_value).
[[nodiscard]] std::vector<double> flipParameters(const json::Value& flips, double kappa);

struct LevelFrameResult {
    double gamma{0};
    std::vector<core::LevelFrameRow> rows;
    core::LevelChoice choice;
    json::Value json;   // the rows, in the levels_wu field names
    std::string stopped;   // why the rows end below max_level, if they do
    json::Value refinement;   // the accumulation refinement (null when amplitude.center was given)
    double radius{0};         // default amplitude radius R for the chosen level (0: fewer than four flips or no level)
};
[[nodiscard]] LevelFrameResult designLevelFrames(const json::Value& spec, const core::ChartOracle& map, const json::Value& amplitudeCenter,
                                                 const json::Value& levelRule);
[[nodiscard]] core::TiltChoice designTilt(const json::Value& spec, const core::ChartOracle& oracle, double gamma);

}  // namespace dynsyslab::workflow
