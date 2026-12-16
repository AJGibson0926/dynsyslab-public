#pragma once

#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>

namespace dsl {

// "(x, y)" or "(x, y, z)" of a probe, in the units of its axis.
std::wstring probeCoordinates(const Figure& figure, const CurveProbe& probe);

void drawCurveProbe(Gdiplus::Graphics& graphics, const Figure& figure,
                    const PlotTransform& transform, const CurveProbe& probe,
                    bool pinned, const theme::Fonts& fonts, bool selected = false);

}  // namespace dsl
