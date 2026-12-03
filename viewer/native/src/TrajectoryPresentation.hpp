#pragma once
#include "DisplayCoordinates.hpp"
#include "dynsyslab_viewer/Model.hpp"
#include <optional>
namespace dsl {
void decorateTrajectory(Payload&,const json::Value&,const DisplayCoordinateTransform&,
    const std::vector<double>& time, std::optional<std::size_t> shownComponent = {});  // spectra of one state
}
