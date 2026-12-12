#pragma once
// Banded scalar heat maps: a named colour map, the range cut into equal bands, values interpolated bilinearly to the
// screen and thin contour lines on the band edges (marching squares on the trace's own grid). Missing values stay clear.
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "dynsyslab_viewer/Theme.hpp"
namespace dsl {
// The colour at `fraction` (0 = low end, 1 = high end) of the trace's colour map, snapped to its band when it has bands.
Gdiplus::Color heatmapColor(const Trace& trace, double fraction);
void drawBandedHeatmap(Gdiplus::Graphics& graphics, const Trace& trace, const PlotTransform& transform);
// trace.contourLevels of trace.contourValues (on the trace's grid) as dark lines over the heat map.
void drawHeatmapContours(Gdiplus::Graphics& graphics, const Trace& trace, const PlotTransform& transform);
}  // namespace dsl
