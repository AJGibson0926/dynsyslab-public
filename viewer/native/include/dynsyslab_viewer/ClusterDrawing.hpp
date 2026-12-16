#pragma once
// Drawing a whole cluster of points on a point board (PointBoard.hpp): a curve with the mouse, then a probability law along it.
//
//   centre   a click puts the centre down
//   shape    the pointer's distance and direction from the centre size and turn the curve; Shift aligns it with the nearest axis and
//            the wheel changes an ellipse's width; a click fixes it
//   place    the plot tilts into three dimensions, the plane at its base and the probability density rising above the curve; the
//            mean (or peak, or start) follows the pointer along the curve; a click fixes it. A uniform law ends here
//   spread   the distance from the mean along the curve is the standard deviation (or half width, or decay length); a click ends it
//
// Escape leaves at any stage and nothing is added. The curve and the density are those of core/CurveDistribution.hpp, which
// the solve then samples.
#include <dynsyslab/core/CurveDistribution.hpp>

#include <windows.h>

#include <functional>

namespace dsl {

struct ClusterTool {
    dynsyslab::core::CurveShape shape{dynsyslab::core::CurveShape::circle};
    dynsyslab::core::CurveLaw law{dynsyslab::core::CurveLaw::uniform};
};
enum class ClusterStage { none, centre, shape, place, spread };
struct ClusterDrawingEvents {
    // The curve and the two states whose plane it lies in. The board has left the drawing.
    std::function<void(const dynsyslab::core::CurveSpecification&, std::size_t xState, std::size_t yState)> finished;
    std::function<void()> cancelled;
    std::function<void(ClusterStage)> stage;   // on entering each
};

bool beginClusterDrawing(HWND board, ClusterTool tool, ClusterDrawingEvents events);   // false when the board shows no plane
void setClusterTool(HWND board, ClusterTool tool);   // while drawing: a new law starts again at its first stage
void cancelClusterDrawing(HWND board);
[[nodiscard]] ClusterStage clusterDrawingStage(HWND board);

}  // namespace dsl
