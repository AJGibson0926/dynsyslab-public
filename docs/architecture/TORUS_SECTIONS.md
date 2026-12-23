# Torus sections of a sweep point

The panes beside the bifurcation diagram (Select point) show one point of the sweep: the driven torus with the trajectory on it, the Poincare section of that trajectory at the section plane's angle in a plot of the same size below it, and a legend strip between them. Turning the plane in the torus (a drag on the plane; the pointer turns into the rotation arrow over it) moves the section live. All numbers come from the native core; the Viewer only draws them.

## What is drawn

- **Torus.** The drive angle $\psi = 2\pi t/T + \phi_0$ runs around the vertical axis (which rises above the torus, where $\omega$ and a curved arrow wind around it in the drive's direction) and the plotted wrapped coordinate (the pendulum's angle) runs around the tube. Every attractor is drawn, the picked one with a heavier line, with its crossings of the section plane. The phase $\psi$ of the plane stands at the top left. The torus opens at azimuth 40 and elevation 25 degrees; a drag turns it and Shift + drag moves it.
- **Colours.** Whatever the diagram draws has the colour its present colour mode gives it there, in the torus, the section and the legend, and follows a change of the mode (`SweepPlot::pointColours`): among the recorded orbits nearest in parameter, the one that passes through the attractor's section points at $\phi_0$ colours each of them by its nearest sample. In the Address mode the points of different bands differ, and a curve changes colour from one forcing period to the next. Unstable orbits are not in the diagram and are coloured by their stability.
- **Section plane.** The half-plane at $\psi$. Dragging it turns it about the vertical axis (the nearest point of the torus' centre circle to the pointer sets $\psi$). While the plane is held the movie waits; it resumes on release, and the angle is kept across frames.
- **Section plot.** The points $x(t = (k + \varphi)T)$, $k = 0, 1, \dots$ with $\varphi = (\psi - \phi_0)/2\pi{}$: an orbit of period $p$ has $p$ points, a chaotic attractor a cloud.
- **Legend strip** (`TorusLegend.hpp`). One line for each orbit drawn (period, type, Floquet multipliers $\mu$ and the bifurcation they indicate: $\mu \approx -1$ flip, $\mu \approx +1$ fold or pitchfork, a complex pair on the unit circle Neimark-Sacker), and six options. An option that finds nothing to show takes no room; a movie keeps the lines of its fullest frame:
  - *All attractors* (on at first): every attractor the diagram shows at the parameter, not only the picked one. A pendulum with the drive $\cos t$ has the symmetry that sends $\theta$ and $\dot\theta$ to their negatives and $t$ to $t + T/2$, so past the symmetry-breaking fork attractors come in mirror pairs (the "top" and "bottom" branches of the diagram). Two mirror orbits of period 1 are not one orbit of period 2.
  - *Unstable orbits*: the saddles (open diamonds, dashed on the torus) and sources (open circles) found by the seed search. They are periodic orbits no trajectory settles on, not chaotic ones. "Unstable since a period doubling" is the orbit of period $p$ that period-doubled into the attractor of period $2p{}$.
  - *Directions*: the real eigen-directions of the orbits shown, transported along the orbit to the plane. Nearby states approach along the green arrows ($|\mu| < 1$) and leave along the red ones ($|\mu| > 1$).
  - *Basins*: behind the points of the Poincare section, the colour of each state tells which attractor it settles on; grey states
    had not settled after 400 periods. A cell stands for the state at its centre, so basins finer than a cell show as speckle, and an
    attractor the diagram does not show is looked for from the states that settle on none of the others. They are drawn at the diagram's own phase only: the states of another phase
    are another section. Method: `core/AttractorCensus.hpp`; grid and limits: `basins` in `torus-sections.json`.
  - *All phases*: the curves the points follow as the plane turns ("The section plot's axes" below).

A plain drag of the red line in the diagram takes the trajectory with it; Shift + drag sweeps out a range and computes a movie (up to four frames at once; "The tray" below). The panes count the frames while they are solved; the movie starts when all are there, so that it plays evenly, and repeats. Save is grey until the file has been encoded.

## Contract `dynsyslab.torus-sections/1`

Request to `sweepTrajectory` (the C ABI's `dsl_workflow_sweep_trajectory_json`) with `"contract": "dynsyslab.torus-sections/1"`, `source`, `parameter`, `ordinate` (the picked value, to choose the highlighted attractor), `slice` for two-axis sweeps, `coexisting` (also solve the other attractors; default true), and optionally `periods` (recorded forcing periods, default 160), `phases` (drive-phase samples per period, a divisor of 256, default 128), `search` (look for the unstable orbits; default true), `basins` (default false; implies `coexisting`). The reply (`workflow::sweepTorusSections`):

```
contract, parameter, period (T, model time), drive_phase (phi_0), wrap, component, dimension, phases,
major_radius, minor_radius, coexisting, search (as asked), archive (the stored file), reused,
attractors: [ { selected, period (0: none found), grid } ],   the picked one first, then each distinct other one
orbits: [ { period, stability ("sink"|"saddle"|"source"|"nonhyperbolic"), critical ("flip"|"fold"|"neimark-sacker"|""),
            instability (the same, "" for a sink), attractor, selected, multipliers: [[re, im]...],
            loop: grid (the orbit over `period` forcing periods),
            directions: [ { multiplier, field: grid } ] } ]
grid: { phases M, dimension n, periods K, states: [(K*M + 1) * n numbers, time-major, angles unwrapped] }
```

The starts come from the sweep's own archive (`SweepSeeds.hpp`). A diagram draws every sweep of its problem together: the same system, section and swept parameters, whatever the starts, tolerances and run lengths. A line of it is one start of one of these sweeps followed along the parameter. `SweepPointIndex::nearLines` returns the nearest orbit of every line on each side of the parameter, within 2 % of the swept range, so an attractor that the diagram shows there is among them, however many orbits its neighbours have. These orbits are grouped by attractor from their archived section samples, without integrating anything: two periodic ones when each point of one has a neighbour on the other within the distance a branch may move between the two parameters, two irregular ones when 70 % of the samples of each lie on the other to within 5 % of its extent. One orbit of each group is then settled at the parameter with the Taylor period map until it is near a periodic orbit, which Newton's method then solves for (`settleAttractor`); the orbit is reported at its minimal period. Results that turn out to be the same attractor are merged. This matters just past a fork or before a flip, where a multiplier near $\pm 1$ makes hundreds of periods of plain settling look like many orbits of different periods. The attractor whose section passes nearest to the picked value is the selected one; with `coexisting` false only that one is solved. Whole solution archives shown in a diagram are not used as starts. An attractor with no periodic orbit up to period 32 is recorded for `periods` periods.

## Stored trajectories

Every reply is stored once, as `sweeps/<sweep id>/trajectories/<key>.npz`; the key is a hash of the system, controller and driver at the parameter, the starts and the request without the picked value: with every attractor asked for, all points of one parameter share one file, and only the choice of the selected attractor is made anew. New orbits near the parameter give a new key. The file is an ordinary solution archive (`time`, `values`, and `metadata_json` with the resolved job that repeats the run) plus the reply itself (`sections_json`). The next request with the same key reads it (`reused`: true). Like the sweep's chunks these files stay out of the archive catalogue, so dragging over the diagram does not fill the data tree.

## Core API (`core/TorusSections.hpp`, `core/SectionGrid.hpp`)

- `recordSectionGrid`: settle with the stroboscopic map $P$, then sample the DOP853 flow (256 steps per period) at $M$ phases for $K$ periods. `SectionGrid::section(phi)` returns the section at any phase: the Catmull-Rom cubic between grid samples, error $O((T/M)^4)$, below $10^{-5}$ for $M = 128$. Angles are stored unwrapped and wrapped only in the returned section; the Viewer draws in double precision up to the pixel.
- `settleAttractor`, `recordOrbitGrid`: the settled state with its minimal-period orbit, and a periodic orbit's grid from one integrated turn.
- `sectionOrbits`: each start is settled and its attractor's orbit found by multiple-shooting Newton on $P$ (Parker and Chua, *Practical Numerical Algorithms for Chaotic Systems*, 1989, ch. 4; Keller 1968, via `forcedOrbitShooting`); when `search` is on, unstable orbits up to period 2 are found by Newton from a grid of seeds on the Taylor period map and polished with DOP853. Floquet multipliers are the eigenvalues of the monodromy (planar saddles keep their small multiplier through the determinant, `productMultipliers`). The real eigen-directions are transported along the orbit by differencing the flow at $x_0 \pm \varepsilon v$ ($\varepsilon = 10^{-7}$), so $M v = \mu v$ after one orbit period holds to $10^{-5}$.
- `criticalMultiplierKind`, `instabilityKind`: which critical value of the multipliers (Kuznetsov, *Elements of Applied Bifurcation Theory*, 3rd ed., 2004, sec. 4.1-4.4: $-1$ flip, $+1$ fold, unit-circle pair Neimark-Sacker; Feigenbaum, J. Stat. Phys. 19:25, 1978, for the period-doubling cascade) an orbit is near or unstable through.

Numerical evidence only: orbits are located, not certified, and the seed search may miss some orbits (higher periods, narrow basins); the table says "found", not "all". `CertifiedSaddle.hpp` certifies chosen ones.

Test: `dynsyslab_torus_sections_tests` (linear oscillator: sections equal the shifted-phase fixed points; the pendulum on both sides of its first flip, $\gamma_1 = 1.0663728624552$: critical multiplier, the period-1 saddle unstable through $-1$, mirror orbits, eigen-directions; the slowly attracting orbit just past the fork), `dynsyslab_sweep_tests` (the contract through the sweep point store, stored and read back) and `dynsyslab_torus_panes_tests` (the options, the plane under the pointer; with a real archive it times a point and writes the panes as PNG).

## The section plot's axes

The angle runs from $-\pi$ to $\pi$, as on the diagram, and what crosses an end comes in at the other. The mouse is the diagram's: the wheel zooms about the pointer, with Shift along the horizontal axis alone and with Ctrl along the vertical one; a drag moves the view, Shift + drag zooms to a box, and a double click shows everything again (`PlotView.hpp`). The view is kept while the plane turns and while a movie plays.

*All phases* draws, thin and light, the curves that the points follow as the plane turns through one drive period, in the colours of the points. An irregular attractor shows its last 40 periods.

## The tray

Above the torus stand the buttons of both plots: reset the views, and for a movie play or pause, save, and its number of frames. The frames are spread evenly over the range, or evenly in log-distance when the diagram's axis is logarithmic. Changing their number keeps the frames that both numbers have and solves the others only.

## Settings

`resources/settings/torus-sections.json` ([SETTINGS.md](SETTINGS.md)). Which attractors are shown can be chosen in the diagram: [DIAGRAM_COMPONENTS.md](DIAGRAM_COMPONENTS.md).
