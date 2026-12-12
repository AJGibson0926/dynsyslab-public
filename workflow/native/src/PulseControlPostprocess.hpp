#pragma once
// pulse_response and control_map_audit (PulseControlPostprocess.cpp, docs/architecture/KROM_TOOLS.md).
#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

std::filesystem::path runPulseResponse(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                       const std::filesystem::path& root, const std::string& label);
std::filesystem::path runControlMapAudit(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                         const std::filesystem::path& root, const std::string& label);

// TrackingPredictionPostprocess.cpp, docs/architecture/TRACKING_PREDICTION.md.
std::filesystem::path runTrackingPrediction(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                            const std::filesystem::path& root, const std::string& label);

// ControllerLoopsPostprocess.cpp, docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md: the classical loop of a controller, frozen along its target.
std::filesystem::path runControllerLoops(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                         const std::filesystem::path& root, const std::string& label);

// ControllerFloquetPostprocess.cpp: the monodromy of the loop along a periodic target.
std::filesystem::path runControllerFloquet(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                           const std::filesystem::path& root, const std::string& label);

}  // namespace dynsyslab::workflow::postprocess_detail
