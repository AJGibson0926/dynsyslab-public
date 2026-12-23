#pragma once
// Editable points of a state space: one square Viewer plot for every pair of axes, side by side. Dragging a point moves it in
// every plot (with Shift held it catches on a grid line or crossing within a few pixels, PlotGrid.hpp), a click adds one, the
// wheel zooms (Ctrl: y only, Alt: x only), dragging the background pans and a double click restores a plot's range.
//
// Shift gives the wheel to the selected points, as on every plot (PlotGestures.hpp): Shift spreads or concentrates them, with
// Ctrl in x only, with Alt in y only, with both it turns them. Ctrl and a drag work on all of them at once (PointGroup.hpp):
//   Ctrl + drag                moves them              Ctrl + double click   selects the point's whole cluster
//   Ctrl + Alt + drag          rotates them
//   Ctrl + Alt + Shift + drag, or a drag with the middle button, rotates and scales them together
// All but the first keep the centre of mass fixed. Dragging a point outside the selection selects at the same level first.
// A curve can be shown with the points, for instance the target of a controller. A movable one takes the keys: a drag on it
// moves it (its centre catches on an axis it passes close to), and anywhere in the plot a drag with Shift sizes it, with Ctrl
// in x only, with Alt in y only, with Ctrl + Alt turns it, and with all three or the middle button turns and sizes it; the wheel
// does the same with Shift added. The pointer shows which.
// The Solver embeds it for initial conditions; the plots are drawn by the Viewer's own figure code (PlotFigureDrawing.hpp).
#include "dynsyslab_viewer/PointGroup.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <array>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace dsl {

struct PointBoardCurve {
    PointSet path;                     // states along it; a single one is a fixed point, drawn as a star
    std::vector<double> centre;        // what turning and sizing keep in place
    bool movable = false;              // drawn solid; otherwise dashed, and the mouse does not reach it
};
struct PointBoardContent {
    std::vector<std::string> axes;     // state labels, drawn as mathematics (axisSymbol in MathText.hpp)
    std::vector<double> reference;     // centre of the plots and the other coordinates of an added point
    PointSet points;
    std::wstring message;              // shown instead of plots
    std::vector<std::size_t> groups;   // colour of each point; a legend names them when there are several
    bool allowAdd = true;
    std::vector<std::size_t> selected; // the points Ctrl works on; empty means all. The others are drawn hollow
    PointBoardCurve curve;             // none when its path is empty
    bool starts = false;               // the points are where runs start: black dots; and the plots close in on what they show
};

HWND createPointBoard(HWND parent, const theme::Fonts& fonts, std::function<void(const PointSet&)> commit, int controlId,
    std::function<void(std::size_t point, bool cluster)> select = {}, std::function<void(const CurveMotion&)> moveCurve = {});   // a point, or the whole cluster it is in, was chosen
void setPointBoard(HWND board, PointBoardContent content);
// The width at which a board of this height shows its plots without empty space: all of them, at most `available`.
int pointBoardWidth(HWND board, int height, int available);
// Where a state is in one of the plots, in the board's client coordinates; none off the plot.
std::optional<POINT> pointBoardPosition(HWND board, std::size_t plot, const std::vector<double>& state);

}  // namespace dsl
