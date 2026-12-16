# The mouse on a plot

One set of rules holds for every plot of the Viewer, the Solver and the Post-processor, the bifurcation board included. They are
in `PlotGestures.hpp`; a window asks it what a message means and never reads the keys itself. The pointer's shape shows what the
keys that are held would do, before the button goes down.

## The view

| Mouse | Two dimensions | Three dimensions |
|---|---|---|
| wheel | both axes, about the pointer | all axes |
| Ctrl + wheel | the horizontal axis | the x axis |
| Alt + wheel | the vertical axis | the y axis |
| Ctrl + Alt + wheel | both axes | the z axis |
| drag | moves the view | moves it (the four-way pointer) |
| Ctrl + drag | zooms to a box | turns it (the turning pointer) |
| Alt + drag | | zooms |
| double click | the whole plot again | the whole plot again |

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
| Ctrl + Shift + wheel | its width |
| Alt + Shift + wheel | its height |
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
