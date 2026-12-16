#pragma once

#include "dynsyslab_viewer/PlotCanvas.hpp"

#include <string>

namespace dsl::compute {

// Plot the planned input on a Viewer canvas: the solver's own samples of the waveform (workflow::sampleWaveform), or why
// the settings give none.
void setWaveformPreview(dsl::PlotCanvas& preview, const std::string& settings, double startTime, double stopTime);

}  // namespace dsl::compute
