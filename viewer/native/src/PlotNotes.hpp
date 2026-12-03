#pragma once
// A figure's notes (Figure::notes): lines of text in a light box at the plot's top left.
#include "dynsyslab_viewer/Model.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include <windows.h>
#include <gdiplus.h>
namespace dsl {
void drawPlotNotes(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& plot, const theme::Fonts& fonts);
}
