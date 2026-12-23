# Run a parameter sweep unattended

This guide runs a bifurcation diagram for hours without supervision and watches it as it fills in.
The design is described in [architecture/PARAMETER_SWEEPS.md](architecture/PARAMETER_SWEEPS.md).
For a quick first computation, follow the [logistic-map tutorial](LOGISTIC_MAP_BIFURCATION.md).

## 0. The first diagram of a system

A new diagram over a drive amplitude starts with one command, which chooses the range itself:

```
dynsyslab-cli sweep starter examples/native/pendulum-starter.json --archive-root ROOT
```

1. **Theory** (`core/BifurcationMarks.hpp`) gives the scale: the Melnikov threshold and the strong-drive bands.
2. **A scout** computes the largest Lyapunov exponent of the period map at 24 amplitudes per scale, upwards from zero, until the
   drive is well past the last chaos. It takes about a minute. Its end of chaos is numerical and can miss narrow windows.
3. **Three sweeps** of nested grids fill the range, 1/20, 1/5 and then all of 6000 values, coarse first. Refine from there.

The request (`dynsyslab.sweep-starter/v1`) names the system, its parameters and the drive frequency. Optional: `starts`, `last` (the end
of the range; no scout), `points`, `scale`, `label`, and `submit: false` to see the jobs only. Systems other than the pendulum need
`starts`, and `unit` when theory has no scale for them. Defaults: `starter` in `resources/settings/sweeps.json`.

## 1. Write the spec

Start from `examples/native/pendulum-cascade-sweep.json`. It sweeps the driven pendulum
θ'' + 0.75θ' + 2.25 sin θ = 2.25γ cos t over 1601 values of γ in [1.06, 1.10], and samples it
stroboscopically after a 500-period transient. Change these fields for your own sweep:

- `system`, and `system.driver` for the forcing;
- `campaign.axes`: one or two axes, with `start`/`stop`/`points` or `values`. Use `scale` when the
  applied value is a multiple of the plotted one;
- `time.transient_cycles` and `retained_cycles`;
- `campaign.sweep.sampling`: `stroboscopic`, or `poincare` with a `section`;
- `campaign.sweep.continuation`. A decreasing axis (`start` > `stop`) continues downward; run it up
  and down to see hysteresis;
- `initial_conditions`: several starts (`count` and `values`, or `mode: "grid"` with `ranges` and
  `points`). Every start is followed at every point; with continuation each start continues its own
  orbit. `examples/native/pendulum-multistart-sweep.json` follows four starts;
- `campaign.systems_per_job`, the number of points per chunk. A chunk is the unit that is published
  and the unit that is redone after a crash.

Check the spec before submitting it:

```
dynsyslab-cli sweep plan examples/native/pendulum-cascade-sweep.json
```

`sweep plan` reports the queue tasks, the result size and, under `sweep_reuse`, how many orbits
(point × start) are already known and how many are left to compute.

## 2. Submit it

```
dynsyslab-cli sweep submit examples/native/pendulum-cascade-sweep.json --detach --workers 4
```

`sweep submit` (and `sweep run`, `sweep refine`) also queues the labelling of the new sweep: `sweep_labels` jobs at
priority -10, one now and one after every 8th chunk, so the Lyapunov exponent, Floquet multiplier, period and
band labels (SWEEP_COLOURING.md) fill in behind the sweep and the Viewer's Lyapunov strip needs no back-fill. The
result carries them under `labels`. Options: `--no-labels`, `--label-every N`, `--label-priority P`. The jobs
are local queue jobs, so the root's scheduler needs at least one local worker (`--workers`); a coordinator-only
scheduler computes the chunks remotely but leaves the labels queued.

The command prints the `sweep_id`, the `status_file` and the process id of the detached server.
The server keeps running after the terminal closes and logs to `sweeps/<id>/serve.log`. To serve
in the foreground instead, use `sweep run spec.json` or `sweep serve ID`.

With continuation, the chunks of one line of γ run one after another. Extra workers speed up only
sweeps without continuation, or the second axis of a two-axis sweep.

Results are additive. Every computed orbit is recorded in the archive root's point store, and a
later sweep with the same system and settings reuses it instead of computing it again. Repeating a
sweep queues nothing; a sweep that overlaps an earlier one, or a denser grid inside its range,
computes only the new values. `sweep submit` prints `reused_orbits` and `orbits_to_compute`. A
continuation line joins a known branch that reached its first value (or a value upstream of it), so
its known values are reused and new ones continue that branch.

The scheduler checks unpublished orbit keys when it leases a chunk. When another active chunk
is computing a shared key, the second chunk waits and can reuse the first result after publication.
Queue readiness reports this as `sweep_overlap` with the active chunk's ID. Different initial
states, solver or sampling settings, and continuation branches can legitimately share the same
parameter value. Attractor searches choose multiple starts, and density sweeps keep the starts
and retain more cycles.

## 3. Check progress

```
dynsyslab-cli sweep status <sweep id>
dynsyslab-cli sweep list
```

The Solver shows a system's sweep beside its initial conditions, and the Viewer lists one diagram for each system under
**Bifurcations**. Sweeps that are in another archive are found once it is listed in `<archive root>/management/sweep-archives.json`
(`{"schema": "dynsyslab.sweep-archives/v1", "archives": ["<other archive root>"]}`), which **Add sweeps…** in the Solver writes.

You can also read `<archive root>/sweeps/<sweep id>/status.json` directly. It reports:

- points done/total, the ETA and the chunk counts;
- worker liveness, and the result files so far.

`state` takes one of these values:

| State | Meaning |
| --- | --- |
| `queued`, `running` | Waiting to run, or running. |
| `completed` | Every point is done. |
| `stalled` | No live worker. Start a server. |
| `failed` | Something failed. See `problems`, then run `dynsyslab-cli campaign repair <sweep id>`. |

## 4. Watch it in the Viewer

```
DynSysLabViewer --sweep <sweep id>
DynSysLabViewer --sweep <archive root>/sweeps/<sweep id>/status.json --sweep-poll-seconds 10
```

Every sweep is also listed under **Sweeps** in the catalog. Its views:

- **All sweeps of this problem** (the default): every orbit in the point store from any sweep of the
  same system, fixed parameters, axes and section, whatever its starts, time window, retained cycles,
  transient or solver. One colour per sweep, named by the sweep's `label`. It reloads whenever any
  sweep in the archive root publishes or reports progress, keeping your zoom, Back history and hidden
  series.
- **This sweep**, coloured by start;
- **one colour**, the same with every start in one colour;
- **All known orbits**, the union of every sweep with the same settings, coloured by the sweep that
  computed each orbit.

The plot looks and behaves like the published HTML explorer:

- every source contributes to the diagram. The display combines samples that
  land within a screen pixel and caps the opacity of dense bands, leaving
  room to see faint branches. Zooming uses the original indexed samples to
  reveal features at the new scale;
- **wheel** zooms both axes about the cursor. Outward zoom stops when a wrapped
  value axis spans its full period. **Alt+wheel** zooms the parameter only and
  **Ctrl+wheel** zooms the value only;
- **drag** pans; **Ctrl+drag** (or the **Box zoom** toggle) zooms to the rectangle;
- **Select sweep** (or **S** with the plot focused) lets you drag horizontally
  across a parameter range. Choose a sweep target and sampling order, then enter
  the number of parameter values. **Esc** cancels. The scheduler inherits the model, section,
  and current slice. Compatible orbits are reused. The job board shows queued
  sweeps and the composite incorporates their published chunks;
- Hover over a viewing icon for its name and shortcut. With the plot focused,
  **F6** focuses the toolbar, the arrow keys move between icons, and **Enter**
  activates the focused control. **Select sweep** has its own group;
- **Back** (the button, Backspace or the mouse back button) undoes the last view change, up to 50 steps;
- **Reset**, a double-click or Home returns to the whole diagram;
- the radio buttons choose what colour means: **Sweep** (which sweep or run computed the sample),
  **Address** (the mixed-radix address n mod p1·p2·...: the first digit as a hue, the later digits as
  lightness, followed through each doubling and window; single-piece orbits pale grey), **Band count**
  (period, or number of chaotic bands), **Slowest resonance** (|z| of the leading Floquet multiplier;
  chaotic orbits by Lyapunov exponent) and **Attractor identity** (oscillating or rotating attractors,
  mirror twins in two shades of one hue). A compact key after the buttons explains the selected mode;
- a faint grey strip covers each running sweep's planned range until it finishes, and a green strip each
  parameter range a worker is computing now, with its % at the top of the plot (a host tag for a remote
  worker); it moves on as chunks publish. A failing chunk turns red with its failure (`stalled 6 min`,
  `crashed – requeued`, `retry 2/3`, `remote stalled 3 min`);
- the job board in the band above the plot, beside the Dimensionless/Dimensional and scale controls,
  shows queued and running sweeps, progress, ETA and worker activity. Drag
  the board or use its horizontal scrollbar to reach every card. Click its
  header to fold or open it. `DynSysLabViewerCli sweep-board
  status.json` prints the same as JSON;
- **Ψ-clock** shades every other interval between flips and merges, and **log |γ − γ∞|** spreads the
  cascade evenly about its accumulation point (both need `sweep clock`, below);
- the strip below gives γ and θ under the cursor, the parameter range shown and the number of
  points in view.

A zoom or pan shows the new view at full resolution within a few hundredths of a second, drawn from a sample of
the orbits, and refines it many times a second until every point in view is included. The first visit to a region
reads its archives and takes longer; later ones use a compact local copy (at most 6 GB in the temporary folder, safe
to delete). Reset and Back are immediate. See [SWEEP_DISPLAY.md](architecture/SWEEP_DISPLAY.md).

The file tree on the left is resized by dragging its splitter, down to a 48 px strip; the tab in the
middle of the splitter shelves it (and brings it back at its width). Width and state are remembered.

The diagram redraws when new chunks are published. It keeps your zoom, colour mode and Back
history, and follows the growing diagram only while you have not moved the view. To save a PNG without a window:

```
DynSysLabViewerCli render --source <archive root>/sweeps/<sweep id>/status.json --view sweep_composite --output cascade.png
```

Opening a sweep shows it at once; the rest of the archive catalogue loads behind it. To open the
whole problem of an archive root, give the root with any of its sweeps:

```
DynSysLabViewer --archive-root <archive root> --sweep <archive root>/sweeps/<sweep id>/status.json
```

`--sweep-mode bands` (or `sweep`, `address`, `resonance`, `attractor`, `ergodic`, with `+clock`, `+log` and
`+constants` as wanted, and `+runs` to open the job board) opens the plot in that mode; `render --view sweep_composite:bands+clock` does
the same for a PNG. Every flag and the full grammar are in [SWEEP_COLOURING.md](architecture/SWEEP_COLOURING.md#viewer).

### Plot slices in 3D

The bifurcation Viewer opens in **2D**. Click **2D** to open the 3D view,
and click the depth-axis button to cycle through the other system parameters.
**Reset view** returns to the 45° azimuth and elevation. Drag to pan, Ctrl+drag
to orbit, and use the wheel to zoom. A sweep opened in the Viewer has a tab of
its own, **Bifurcations**, in place of Main.

The original parameter and section value keep their units. Sweeps at
different fixed values of the depth parameter lie on parallel sheets.

In the 2D composite, use the arrows around the parameter name to choose which
fixed parameter to browse. Use the arrows around its value, or choose a value
from the list, to turn to another sheet. Each sheet holds the remaining fixed
parameters at their current values. The job board shows the sweeps for the
selected sheet, including sweeps queued before their first publication.
Sweeps along depth at a fixed value of the original parameter form crossing
sheets. For the pendulum, the depth button includes damping and driving
angular frequency in radians per second. Other model and section settings
must match. A bounded display sample keeps the 3D view interactive.

On a periodic ordinate, **Domain R** opens the circular domain `T¹`. The 2D
section wraps onto one cylinder and can be orbited. In 3D, damping controls the
radius of nested cylinders. Choosing drive frequency switches to Cartesian **Domain R**.
The domain switch stays visible and disabled for incompatible depth axes.

### Sweep strategies

| Strategy | What the scheduler does |
| --- | --- |
| Evenly spaced values | Uses a new evenly spaced parameter grid over the range with the source sweep's settings, whatever has been computed there. |
| Where the band count changes | Puts most new values between neighbours whose attractors have no band count in common, or where one is a cycle and the other chaotic: around flips, band merges and the edges of periodic windows. Repeating it closes in on them, halving each such gap or better. It reads the stored labels, so orbits still without one weigh less; coexisting attractors found at one value only can look like a change (`bands` in `sweeps.json`). |
| Even out the density | Puts the new values where the computed ones are farthest apart, so that the largest gap becomes as small as that number of values can make it. Gaps are measured on the axis the diagram shows, linear or log-distance. Every sweep of the diagram counts; values still waiting in the queue do not. |
| Search for coexisting attractors | Restarts independently at every parameter value. The pendulum uses 24 angle–velocity starts; other systems use the source sweep's existing ensemble. Settling uses at least 750 cycles. A finite ensemble can miss small basins, so the search first looks for attracting cycles without settling on them (below). |
| Increase density | Keeps the source starts and sampling section, and retains at least 2,048 driver cycles or twice the previous count, whichever is greater. |
| Trace a cascade | Uses one sequential continuation chain for each start, at least 1,500 settling cycles and 256 retained cycles. Use a narrow range and many parameter values to resolve nearby splits. |
| Follow in the opposite direction | Reverses the source parameter direction and continues each branch. Comparing both directions can expose hysteresis and branches reached from different ends. |

**Attractors with tiny basins.** A run finds an attractor only if it starts in its basin. An attracting cycle of period p is also a
fixed point of the p-th iterate of the period map, and Newton's method converges to it from nearby whatever the size of its basin.
The search for coexisting attractors therefore

1. collects the cycles up to period 6, stable and unstable, at five values of the range;
2. follows each along the parameter and round its folds (pseudo-arclength continuation, Keller 1977), because the curve of an
   unstable cycle leads to the window where its partner attracts;
3. keeps every stretch on which the cycle attracts, leaves out those the diagram already shows, and starts a small sweep *on* the
   cycle in each of the others, up to 24, the widest first. A window born in a fold is followed to 9/4 of the distance between its
   fold and its first period doubling, where its attractor is expected to end in a crisis (Yorke, Grebogi, Ott & Tedeschini-Lalli
   1985, Phys. Rev. Lett. 54:1095).

The numbers are in `resources/settings/sweeps.json` (`coexisting`). The reply's `stable_windows` says how many windows were found,
shown already, followed and left out; `"stable_windows": false` in the request switches this part off. It works for periodically
driven systems with a full-turn angle on the plot. It is no proof of completeness: cycles of higher period are not collected, and near a
homoclinic tangency there can be infinitely many attracting ones (Newhouse 1974, Topology 13:9). Code: `core/StableWindows.hpp`,
`workflow/native/src/SweepWindows.cpp`.

The JSON request for `dynsyslab-cli sweep refine` accepts an optional
`strategy` of `grid`, `even`, `attractors`, `density`, `cascade`, or `reverse`.
When omitted, the scheduler uses `grid`.

After selecting a range, enter 2 to 100,000 parameter values. **Sequential** follows the source
direction across the final grid. **Progressive** submits up to three disjoint passes over that
same grid, spaced roughly four, two, and one final grid intervals apart. The queue dispatches
coarser chunks first. Fine chunks can start while earlier chunks are still running. Each
parameter value in a progressive sweep starts independently. Cascade and reverse tracing
use sequential continuation. The JSON request field is `order`, with values `sequential` or
`progressive`.

Wrapped ordinates stay within one physical period under zoom and pan. For the pendulum plot
the bounds are −π and π radians.

The circular view wraps the same cached composite and colour layers onto the cylinder.
The 3D view displays that composite at its fixed parameter value and fetches only the
additional compatible slices. The colour key, curve overlays, job board and sweep selection
remain available. In the spatial views, drag along the projected parameter axis to select a
sweep interval. Box zoom adjusts the camera. The logarithmic parameter transform applies to the flat view.

Above the plot, each active sweep has its own coverage track and range markers.
The track fills as results publish. The plot background clears wherever every active
sweep covering the interval has published its planned points.

Use the worker dropdown next to the view selector to filter the job board. **All** shows
every sweep. **Local** and the named remote workers show their assigned chunks. The
filter leaves the composite data available for exploration. **Default workers** sets the
routing for new sweeps in this archive. A fresh archive uses **Local**. Worker setup is
available through the coordinator and worker commands in the [remote worker runbook](architecture/REMOTE_WORKERS.md).

Right-click a sweep card to pause dispatch, resume paused chunks, or change its place in
the queue. A running chunk pauses at its next safe boundary. **Show chunk details** reports
the scheduler's latest message and attempt count. **Retry failed or quarantined chunks**
gives those chunks a fresh retry budget. **Recover stale remote chunks** checks the selected
sweep for expired leases and applies the scheduler's normal recovery rule.

**Select point** inspects a driven trajectory from the flat diagram. Move the cursor to
preview the parameter, then click to pin the red marker and open a rotatable torus plot.
The major angle follows the drive phase and the minor angle follows the wrapped ordinate.
The Viewer reuses a compatible continuous solution from the archive. When it needs a new
solution, it can seed the solve from a nearby stroboscopic state and saves the resulting
continuous trajectory in the solutions archive. Closing the trajectory window clears the marker.

The Address and Attractor identity keys show how many displayed orbits have usable labels.
Grey marks unavailable labels. One-piece addresses and attractors with too few linked orbits
have their own entries. Label published data directly or queue labelling at low priority.

```
dynsyslab-cli sweep labels <sweep id>... [--runs "long runs"] [--threads N] --archive-root <archive root>
dynsyslab-cli sweep labels <sweep id>... --submit --archive-root <archive root>
dynsyslab-cli sweep clock merges.json --sweep <sweep id> --key pendulum --archive-root <archive root>
```

See `docs/architecture/SWEEP_COLOURING.md` for what each label means and how it is computed.
The archive follower can label new publications automatically when run with
`--follow --label-cli <path-to-dynsyslab-cli>`. The label process runs separately
from archive writes and stores derived labels without altering the sample files.

### Overlay critical or periodic curves

The `analytic` CLI takes a request with `schema` set to `dynsyslab.analytic-query/v1`.
Use `q_curves` for critical-point iterates. Set `family.name` to `myrberg` for
`x² + c` or `negative_sine` for `c sin(x)` with negative `c`. The negative-sine
query gives both `Q_n = f_c^n(π/2)` and `K_n = f_c^n(−π/2)`. Other supported
critical-orbit families are `logistic`, `quadratic`, `sine`, and
`quartic_quadratic`. Supply `first`, `last`, and optionally `points` and `iterates`.

For the Myrberg, negative-sine, and logistic maps, `map_shadow_curves` puts orbit
samples and both overlays into one Viewer document. Use `orbit_initial`,
`orbit_transient`, and `orbit_samples` to choose the trajectory that supplies
the orbit diagram. To compute both negative-sine orbit diagrams, run it from
`π/2` and again from `−π/2`.

Use `map_p_curves` for periodic points, including repellers. It brackets the
roots of `f^p(x) − x` on intervals separated by critical preimages and stationary
points. Each trace includes the signed multiplier and its absolute value.
Set `max_period` for all prime periods up to 12. For selected periods, supply
`periods` as a list of positive integers. Periods 13 through 20 require a finite
`state_first`, `state_last` and at most 1,201 parameter columns. Use finer
parameter sampling to resolve narrow windows.

See the [paper reproduction](SHADOW_CURVE_REPRODUCTION.md) for runnable
examples and the landmarks for comparison.

The driven pendulum has a two-dimensional return map. Use `periodic_curves` to trace
a periodic orbit with numerical continuation under the amplitude. Supply the sweep's
`system` and its sinusoidal driver, the `first` and `last` displayed amplitude values,
its `amplitude_scale`, the orbit `period`, and one or more seed states in `seeds`.
For the wrapped pendulum ordinate use `angle_components: [0]`, `value_component: 0`,
and `wrap_period: 6.283185307179586`. Periodic curves use widely spaced dashes
and a colour key by period. Shorter dashes mark computed Floquet spectral radius
above one. A failed continuation leaves a gap.

Use `seed_at` when a known periodic seed lies inside its requested interval.
The solver then continues from that seed in both directions. A `branches`
array combines searches for several prime periods and coexisting cycles
into one overlay. Each branch supplies its own interval, seeds, and period.

To use an output as a Viewer overlay, include the matching `settings_key` from the sweep
status in the request and save the output as `sweep-curves.json` beside that sweep's
`status.json`. The **P-curves** icon and **Q-curves** toggle are independent.
On a wrapped-angle pendulum amplitude sheet, **Find curves** looks for periodic
orbits and validated critical images from its archived stroboscopic trajectories.
The button shows a clock while the search runs. The status area counts candidate
positions examined and identifies the current continuation or validation step.
The counts measure work inspected. The time per position can vary substantially.
A `sweep-q-curves.json` sidecar can supply a Q layer alongside
`sweep-curves.json`. Use `+curves` or `+qcurves` in the sweep mode options to
start with the corresponding overlay shown.

For a driven-pendulum sweep with full strobe states retained, use the local scalar
return-map workflow (Python with NumPy and SciPy). Save the resulting overlay beside
the status file for a sweep with the same settings key:

```
python tools/pendulum_return_curves.py <archive-root> <source-sweep-id> 1.082 1.098 sweep-q-curves.json --stride 3
```

The workflow fits one trajectory at a time and holds back its final third. It checks
scalar prediction, state reconstruction and expansion. It brackets the turning
point using the derivative from the full pendulum variational equations and
compares the resulting orbit under tighter
integration tolerances and nearby seeds. The overlay breaks where those checks fail.

[Q-curves paper by Ross, Odell, and Cremer](https://abacus.bates.edu/~sross/Shadow%20Curves%2047022900.pdf)

### Add sweeps and runs computed elsewhere

The composite draws what the root's point store knows. Sweeps that ran before the store existed, or in
another archive root, and single long runs, are added by reference; nothing is copied or changed:

```
dynsyslab-cli sweep index <other root>/sweeps/<sweep id> ... --archive-root <archive root>
dynsyslab-cli sweep index-archives <runs>/*.npz --like <archive root>/sweeps/<sweep id> --last 1024 --label "long runs" --archive-root <archive root>
```

`sweep index` keys each orbit exactly as the sweep did (from its plan in the campaign registry of the
root it ran in), so later sweeps reuse them. `sweep index-archives` takes solution archives sampled once
per drive period, of the same system and fixed parameters as the `--like` sweep. Each becomes one point
at its swept value (divided by the axis scale), with its last `--last` samples. Other archives are
skipped with a reason. Indexing a label again replaces its runs, so a narrower glob drops check and test
runs from the drawing.

## 5. After a crash or reboot

Run `dynsyslab-cli sweep serve <sweep id>` (add `--workers N` if you want more than one). Jobs left
"running" by the dead process are requeued. Each unfinished chunk restarts from its first point.
Published chunks are kept.

## Results

To list what is known:

```
dynsyslab-cli sweep points --system nonlinear_pendulum          # settings groups and their keys
dynsyslab-cli sweep points --settings <key or prefix>            # orbits, with the sweep of each
dynsyslab-cli sweep points --settings <key> --output samples.csv # every sample, as CSV
```

Each finished chunk is one immutable archive, `sweeps/<id>/chunks/points-AAAAAA-BBBBBB.npz`. It
holds the orbits that chunk computed: the sampled states, the plotted `value`, the `coordinates` and
start index of each sample, and each orbit's initial and final state. Orbits reused from earlier
sweeps stay in those sweeps' archives. A sweep of 1601 points with 128 retained cycles each takes a few megabytes.

**Log-distance.** With the log axis on, *Issue sweep* spaces the new values evenly in log-distance from the accumulation point, so the later doublings get as many values as the first ones. The dialog says so.

**Consolidate sweeps** (beside *Issue sweep*, or `sweep consolidate <sweep>`) treats every sweep of the diagram as one and combines their files for faster loading. Other parameter sets are not touched.
