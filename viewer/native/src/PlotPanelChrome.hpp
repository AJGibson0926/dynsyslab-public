#pragma once

#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>
#include <windows.h>

namespace dsl {

RECT panelRectangle(const Gdiplus::RectF& area);
// A table figure (Figure::table): names left, values right, one row per entry.
void drawPlotTable(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                   const theme::Fonts& fonts);
// An explanation panel (Figure::prose).
void drawPlotProse(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                   const theme::Fonts& fonts);
void drawPanelChrome(Gdiplus::Graphics& graphics, const Gdiplus::RectF& card,
                     bool highlighted, const theme::Fonts& fonts);

}  // namespace dsl
