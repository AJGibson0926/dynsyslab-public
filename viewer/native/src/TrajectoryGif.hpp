#pragma once

#include "dynsyslab_viewer/PlotCanvas.hpp"

namespace dsl {

constexpr unsigned kTrajectoryFrameMilliseconds = 160;

std::vector<unsigned char> renderTrajectoryGif(
    const std::vector<std::shared_ptr<Payload>>& frames,
    const std::map<std::size_t, Plot3DCameraState>& cameras,
    unsigned frameMilliseconds = kTrajectoryFrameMilliseconds);

}  // namespace dsl
