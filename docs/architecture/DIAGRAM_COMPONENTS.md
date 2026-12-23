# Selecting components of a bifurcation diagram

While Select point, Box zoom and Issue sweep are off, the diagram's own curves and regions answer the mouse. The pointer becomes a hand over them.

| Mouse | Effect |
|---|---|
| click | selects the connected component under the pointer |
| Ctrl + click | selects one piece of it: a branch between two flips, a periodic window, or an unbroken chaotic region |
| Shift with either | adds it to the selection |
| Alt with either | takes it out |
| click on a white place | clears the selection |

The selection is drawn darker and thicker over the diagram, and stays when Select point is switched on. The torus and the Poincare section then show only the selected attractors at the picked parameter; where none of them exists, the legend says so. *All attractors* shows every one regardless; switching it off again returns to the selection. Making a selection switches it off.

## Attractors, links and components

`core/AttractorGraph.hpp` works on the plotted ordinates alone, so it holds for any system and section. The runs at one parameter value are grouped into attractors. Each attractor is matched to one at the next value on either side: at least 9 in 10 of the *pairs* of successive ordinates of one must lie near pairs of the other. Pairs are a delay embedding (Takens 1981, *Lecture Notes in Mathematics* 898), and separate two attractors whose ordinates overlap. A match in one direction is enough, since an attractor may grow suddenly at a crisis (Grebogi, Ott & Yorke 1982, *Phys. Rev. Lett.* 48, 1507). Where no run landed on a branch, the search goes on to the next value that has it, up to a set fraction of the swept range. The connected components of these links are what a click selects.

This follows what was computed: branches farther apart than that, or an attractor that no run found, are not joined.

## Pieces depend on the zoom

`visiblePieces` looks at each attractor at the present scale. It is $n$ lines when its ordinates fall into $n$ groups that are separated by visible gaps and are each no wider than a line; otherwise it is a region. Neighbours with the same look are one piece. A piece too short to be seen joins the region or branch beside it, so a click on a period-256 line within what looks like a solid mass takes the mass, and the same line zoomed in is a branch of its own.

## Cascades and the log axis

A diagram can have many accumulation points: every periodic window ends in a cascade of its own, and doublings are often undone again by a cascade in the other direction (S. P. Dawson, C. Grebogi, J. A. Yorke, I. Kan & H. Kocak 1992, *Phys. Lett. A* 162, 249). `diagramCascades` finds those that the computed values resolve, at least three successive doublings whose distances shrink by a factor between 2.5 and 8, and extrapolates $\gamma_\infty$ with Feigenbaum's $\delta= 4.669$ and an uncertainty.

They are partially ordered: a cascade is below another when it lies in a window of the chaos that the other opens. Tier 1 is below none, and cascades that do not contain each other are not comparable. How far a cascade's chaos goes is judged from the diagram: up to a regular stretch longer than half the distance from its accumulation point.

The log-distance axis (`core/LogDistanceAxis.hpp`) is about at most three of them, chosen when it is switched on: those of the selection, else those in view; of these the outermost tier, widest first. Every value is shown by its distance from the nearest centre, and the stretches meet without a break halfway between two centres. To change the centres, switch the axis off, select or zoom to other cascades, and switch it on again. A sweep issued on that axis is spaced about the same points (`log_centers`) and resolves them further. Distances below a centre's uncertainty are not spread out.

Any smooth curve $y(\gamma)$ bends on this axis. With $\gamma= \gamma_\infty\pm10^{u}$ it is $y \approx y_\infty\pm y' \thinspace10^{u}$, flat towards the centre and curved in opposite ways on its two sides, even where $y$ is a straight line.

## Settings

`resources/settings/attractor-graph.json` holds the tolerances, the least visible sizes in pixels, and the selection's reach, width and darkness ([SETTINGS.md](SETTINGS.md)).

Tests: `dynsyslab_attractor_graph_tests`, `dynsyslab_diagram_selection_tests` (the logistic map with a second attractor beside it).
