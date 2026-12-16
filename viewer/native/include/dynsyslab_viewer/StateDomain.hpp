#pragma once
// The physical part of a state axis, read from its label (axisSymbol in MathText.hpp), for every plot of states: the initial
// conditions (PointBoard.hpp) and the Viewer's plots of a solution (PlotCanvas.hpp).
//   positive  a radius (r, R, with an index or a unit): only r > 0 is physical. The view does not pan or zoom past zero unless
//             the data have gone there; that region is then hatched in red (PlotStateDomain.cpp).
//   angle     an angle (\theta, \phi, \varphi, with an index or a unit): 2 pi periodic. The initial conditions are kept in, and
//             their plots zoom out no further than, (-pi, pi]; a solution that turns over is drawn on its other branches, with a
//             dashed line at each odd multiple of pi.
#include <string>
#include <vector>

namespace dsl {

enum class AxisKind { plain, positive, angle };
[[nodiscard]] AxisKind axisKind(const std::string& label);

// [low, high] moved (and, for a wrapped angle, shrunk) into the physical part of the axis. `dataLow`: the least value plotted
// on it (a solution below zero may be looked at); `wrap`: an angle stays within [-pi, pi].
void keepPhysical(AxisKind kind, double& low, double& high, double dataLow, bool wrap);
// The odd multiples of pi strictly inside (low, high): where an angle wraps.
[[nodiscard]] std::vector<double> branchCuts(double low, double high);
// An angle wrapped into (-pi, pi].
[[nodiscard]] double wrapAngle(double angle);

}  // namespace dsl
