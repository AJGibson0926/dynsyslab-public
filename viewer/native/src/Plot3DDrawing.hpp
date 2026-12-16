#pragma once

#include "dynsyslab_viewer/Plot3D.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>
#include <cmath>

namespace dsl {

void drawPlot3DOrientation(Gdiplus::Graphics& graphics, const Plot3DViewport& viewport,
    const Plot3DCamera& camera, float scale = 1.0f, Plot3DControl highlighted = Plot3DControl::none);

inline Gdiplus::Color wrappedSurfaceFill(bool front, double facing) {
    return Gdiplus::Color(static_cast<BYTE>((front ? 5 : 8) + 7 * std::abs(facing)), 124, 154, 183);
}
inline Gdiplus::Color wrappedSurfaceGrid(bool front) {
    return Gdiplus::Color(front ? 110 : 43, 105, 135, 165);
}
inline Gdiplus::Color wrappedSurfaceRim(bool front) {
    return Gdiplus::Color(front ? 169 : 82, 94, 124, 156);
}

void drawPlot3D(Gdiplus::Graphics& graphics, const Figure& figure,
                const Plot3DViewport& viewport, const Plot3DCamera& camera,
                Plot3DControl hoveredControl, const theme::Fonts& fonts);

}  // namespace dsl
