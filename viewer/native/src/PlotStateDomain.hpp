#pragma once
// Marks of the physical part of a flat plot's state axes (StateDomain.hpp): red hatching over a radius below zero, and dashed
// lines where an angle wraps (its odd multiples of pi).
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>

namespace dsl {

void drawStateDomains(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& transform);
// The least value plotted on the x axis (or the y axis): whether a solution went below zero.
[[nodiscard]] double lowestPlotted(const Figure& figure, bool yAxis);
// Limits kept in the physical part of the figure's axes: what the canvas applies after every pan and zoom.
void keepPhysical(const Figure& figure, AxisLimits& limits);

}  // namespace dsl
