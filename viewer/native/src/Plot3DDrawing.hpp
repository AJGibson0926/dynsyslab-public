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

// The torus of a sweep point's trajectory (TrajectoryTorusDrawing.cpp) and its turnable section plane.
void drawTrajectoryTorus(Gdiplus::Graphics& graphics, const Figure& figure, const Plot3DViewport& viewport,
    const Plot3DCamera& camera, Plot3DControl hovered);
// Whether the pixel lies on the section plane, and the drive angle (radians) whose point on the torus' centre circle is
// nearest the pixel: the angle a drag of the plane turns it to.
[[nodiscard]] bool torusPlaneHit(const Figure& figure, const Plot3DCamera& camera, const Plot3DViewport& viewport, double x, double y);
[[nodiscard]] double torusAngleAt(const Figure& figure, const Plot3DCamera& camera, const Plot3DViewport& viewport, double x, double y);

void drawPlot3D(Gdiplus::Graphics& graphics, const Figure& figure,
                const Plot3DViewport& viewport, const Plot3DCamera& camera,
                Plot3DControl hoveredControl, const theme::Fonts& fonts);

}  // namespace dsl
