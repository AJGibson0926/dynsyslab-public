#pragma once
// The grid lines a flat plot draws (PlotFigureDrawing.cpp), and snapping a dragged point to them: with Shift held, a point being
// dragged on its own catches on a grid line it comes within reach of, and on a crossing when it is near two (PlotGestures.hpp).
#include "dynsyslab_viewer/PlotInteractionModel.hpp"

#include <vector>

namespace dsl {

// Round values (1, 2 or 5 times a power of ten) across [low, high], about `target` of them; also -pi and pi where the range ends at them.
[[nodiscard]] std::vector<double> roundTicks(double low, double high, double target);
// -1 at -pi, 1 at pi, else 0: such a tick is labelled with the symbol.
[[nodiscard]] int piEnd(double value);
// The values of the grid lines across a plot `pixels` wide (vertical: up a plot that tall), as drawn at this text scale.
[[nodiscard]] std::vector<double> plotGridValues(double low, double high, double pixels, double textScale, bool vertical);

struct GridSnap { double x{}, y{}; bool onX{}, onY{}; };   // onX: x sits on a vertical grid line
// (x, y) moved onto the nearest grid line of each axis within `reach` pixels; a coordinate with none in reach stays.
[[nodiscard]] GridSnap snapToGrid(const PlotTransform& plot, double x, double y, double textScale, double reach);

}  // namespace dsl
