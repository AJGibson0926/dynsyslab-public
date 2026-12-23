#pragma once

#include <windows.h>

// One set of mouse rules for every plot: the canvases, the sweep boards, the initial conditions and the target.
//
//   the view      wheel: zoom                 Ctrl: y only      Alt: x only      Ctrl+Alt: z only (3-D)
//                 drag: pan (2-D and 3-D)     Ctrl+drag: zoom into a box (2-D), turn (3-D); the pointer shows which
//                 a sweep point's torus: drag turns it, Shift+drag pans it, a drag of its section plane turns the plane
//                 double click: show all the data
//   the bifurcation diagram and the Poincare section have no object, and Shift takes the place of Alt:
//                 wheel: zoom                 Ctrl: y only      Shift: x only
//                 drag: pan                   Shift+drag: zoom into a box
//   the red line  drag: moves it (an open hand over it, a closed one while held)
//                 Ctrl, pressed before or during the drag: it snaps to the marks near it
//   the object    (a target, a group of initial conditions) the same wheel keys with Shift added:
//                 Shift+wheel: size           Ctrl+Shift: height  Alt+Shift: width    Ctrl+Alt+Shift: turn
//                 drag: move   Shift: size    Ctrl: width         Alt: height         Ctrl+Alt: turn
//                 a single point (an initial condition) dragged with Shift snaps to the grid lines and crossings near it
//
// The pointer shows what a press or the wheel will do, also while the keys change and the mouse rests.
namespace dsl::gesture {

constexpr unsigned kControl = 1u, kAlt = 2u, kShift = 4u;
constexpr unsigned kKeys = kControl | kAlt | kShift;

// The modifier keys held now; a synthetic message may carry keys of its own (MK_CONTROL, MK_SHIFT).
[[nodiscard]] unsigned modifiers(WPARAM mouseKeys = 0);

enum class Axis { all, x, y, z };
[[nodiscard]] Axis wheelAxis(unsigned modifiers, bool threeD);
[[nodiscard]] Axis diagramWheelAxis(unsigned modifiers, bool threeD);   // the bifurcation diagram and the Poincare section

// The factors a zoom by `factor` gives the axes.
struct AxisFactors { double x = 1, y = 1, z = 1; };
[[nodiscard]] AxisFactors axisFactors(Axis axis, double factor);

enum class Action { none, move, size, width, height, turn };
[[nodiscard]] Action objectWheel(unsigned modifiers);   // none: the wheel is the view's
[[nodiscard]] Action objectDrag(unsigned modifiers);

enum class Pointer { arrow, hand, add, move, size, width, height, depth, turn, box, openHand, closedHand };   // the hands: a line that can be taken, and one that is held
[[nodiscard]] Pointer pointerFor(Action action);
[[nodiscard]] Pointer pointerFor(Axis axis);             // all: arrow
void show(Pointer pointer);

// Tells a window under the resting mouse that the modifier keys changed. Call `watch` on each mouse move with a timer id
// of the window's own; on that timer, `changed` says whether to set the pointer again and ends the timer once the mouse left.
class KeyWatch {
public:
    void watch(HWND window, UINT_PTR timer);
    [[nodiscard]] bool changed(HWND window, UINT_PTR timer);
private:
    unsigned last_ = 0;
};

// Whether a message is Alt on its own. A window with plots consumes it: the system would open the window's menu and take
// the next wheel or key.
[[nodiscard]] bool altAlone(UINT message, WPARAM wparam, LPARAM lparam);

}  // namespace dsl::gesture
