#pragma once
// Shared by the panes of a picked sweep point and its movie (WorkbenchPointPane.cpp, WorkbenchPointMovie.cpp).
#include "TorusSectionData.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <memory>

namespace dsl {

inline double pointSetting(const char* path) { return dynsyslab::core::settings::number("torus-sections", path); }   // resources/settings

inline const Figure::TrajectoryTorus* torusOf(const std::shared_ptr<Payload>& frame) {
    return frame && !frame->figures.empty() && frame->figures.front().trajectoryTorus ? &*frame->figures.front().trajectoryTorus : nullptr;
}

}  // namespace dsl
