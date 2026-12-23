# The mouse on a plot

One set of rules holds for every plot of the Viewer, the Solver and the Post-processor, the bifurcation board included. They are
in `PlotGestures.hpp`; a window asks it what a message means and never reads the keys itself. The pointer's shape shows what the
keys that are held would do, before the button goes down.

## The view

| Mouse | Two dimensions | Three dimensions |
|---|---|---|
| wheel | both axes, about the pointer | all axes |
| Ctrl + wheel | the vertical axis | the y axis |
| Alt + wheel | the horizontal axis | the x axis |
| Ctrl + Alt + wheel | both axes | the z axis |
| drag | moves the view | moves it (the four-way pointer) |
| Ctrl + drag | zooms to a box | turns it (the turning pointer) |
| Alt + drag | | zooms |
| double click | the whole plot again | the whole plot again |

The torus beside the bifurcation diagram is there to be turned: a plain drag turns it (the turning pointer), Shift + drag moves it,
and a drag that starts on its section plane turns the plane.

A state axis keeps to its physical part (`StateDomain.hpp`): a radius's view does not pan or zoom below zero unless a solution
went there, and that region is then hatched in red; an angle's initial conditions stay within a turn, whose plots zoom out no
further, and a solution that turns over is drawn on its other branches with a dashed line at each odd multiple of π.

A pinned reading is a placed point: a click selects it (a ring), Delete removes it, and a right click on it opens its own menu
(Copy coordinates, Delete point) instead of the plot's. Its coordinates are plain text beside it, on no backing.

A plot with the setting `interaction: none` is a picture, and `view` leaves only the rules above ([PLOT_SETTINGS.md](PLOT_SETTINGS.md)).
Three-dimensional plots have no buttons for this: the keyboard (arrows, `+`, `-`, `P`, Home) does the same.

## What is drawn: a target, initial conditions

Shift gives the wheel to the object instead of the view.

| Mouse | Effect on the object |
|---|---|
| Shift + wheel | its size (a group of points gathers or spreads) |
| Ctrl + Shift + wheel | its height |
| Alt + Shift + wheel | its width |
| Ctrl + Alt + Shift + wheel | turns it |

Dragging with a key held works anywhere in the plot:

| Drag | Target | Selected initial conditions |
|---|---|---|
| on the curve or a point | moves it | moves the point |
| Ctrl | its width | moves the group |
| Alt | its height | |
| Shift | its size | |
| Ctrl + Alt | turns it | turns the group |
| Ctrl + Alt + Shift, or middle button | turns and sizes it | turns and sizes the group |
| Shift, on a single point | | snaps it to a grid line or crossing within a few pixels (`PlotGrid.hpp`) |

## Bifurcation diagram (sweep plot)

In the two-dimensional sweep plot, and in the Poincare section beside it, **Shift + wheel** zooms the parameter (horizontal) axis,
not Alt; Ctrl + wheel zooms the vertical one. **Shift + drag** zooms to a box (the Box zoom button does the same).
A **click** on a curve or region selects its connected component, **Ctrl + click** one visible piece of it; Shift adds, Alt removes, and
a click on a white place clears the selection (`DIAGRAM_COMPONENTS.md`).
With Select point on, **holding Ctrl auto-adheres**: the red parameter line under the mouse snaps to the nearest flip, merge,
accumulation point, zero-flip, zero-merge or clock mark and stays there until the pointer has moved a further 18 pixels (it
captures within 8). Switching Select point off clears the red line and closes the trajectory pane.
While Select point is on, a plain drag moves the red line and the torus and Poincare section follow it; **Shift + drag** sweeps
out a range and computes its movie (`TORUS_SECTIONS.md`). Over the line the pointer is an open hand, which
closes while the line is held. Ctrl snaps the line in a drag as well, whether it is pressed before the drag or during it.
The Λ strip (below) answers the wheel and a drag on the parameter axis only.
