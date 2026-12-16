#pragma once
#include "dynsyslab_viewer/Model.hpp"
#include <dynsyslab/core/System.hpp>
#include <filesystem>
namespace dsl {
dynsyslab::core::SystemConfiguration archiveSystemConfiguration(const json::Value &metadata);
// The run whose states an archive was computed from: an echo, another observable or a history of one names its source, which is
// followed back to a state trajectory. The archive itself when it holds states, or when that run cannot be read.
std::filesystem::path stateTrajectory(const std::filesystem::path& source, const std::filesystem::path& projectRoot,
                                      const std::filesystem::path& archiveRoot);
void appendVerifiedEquilibria(Figure &figure, const json::Value &metadata);
} // namespace dsl
