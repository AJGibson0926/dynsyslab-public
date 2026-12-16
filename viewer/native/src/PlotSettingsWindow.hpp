#pragma once
// The window of a plot's display settings (PlotSettings.hpp): its sections as tabs, every change drawn at once.
#include "dynsyslab_viewer/PlotCanvas.hpp"

namespace dsl {
// Opens it for one panel of the canvas, or turns the one already open to that panel. It closes with the canvas.
HWND showPlotSettingsWindow(PlotCanvas& canvas, std::size_t figure, const theme::Fonts& fonts);
}  // namespace dsl
