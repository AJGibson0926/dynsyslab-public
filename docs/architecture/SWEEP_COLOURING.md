# Colouring the sweep bifurcation diagram

The Viewer's sweep plot (`viewer/native/src/SweepPlot*.cpp`) draws every source of a problem at once:
sweeps, sweeps indexed from other roots and indexed long runs (PARAMETER_SWEEPS.md). Nothing is toggled
per source. One colour mode is chosen at a time with radio buttons, and two overlays are independent
toggles. Each mode has a compact key of one or two lines in the control bar: hue families, a small
lightness ramp and the two neutral classes. It never takes rows from the plot.

| Mode | Colour of a sample | Source |
|---|---|---|
| Sweep | the sweep or run that computed it (provenance; the explorer's palette, shaded past eight) | point store |
| Address | its mixed-radix address n mod p within its orbit, aligned along continuation: the first digit picks a hue of the categorical palette in order, later digits step the lightness; the key names the radix patterns (2·2·2, 3·2, 5, ...) | labels: bands, radices, centroids |
| Band count | p: the period of a periodic orbit, else the number of cyclically permuted chaotic bands; a viridis-like ramp for 1, 2, 4, ... starting at a mid-tone violet for 1, distinct hues for windows (3, 5, 6, ...) | labels: period, bands |
| Slowest resonance | the leading Floquet multiplier z of D P^p: strength = abs(z) in tenths; blue z > 0, red z < 0, violet complex; chaotic orbits on a separate grey ramp of the largest Lyapunov exponent per drive period | labels: resonance |
| Attractor identity | the attractor: oscillating attractors in blue-green hues, rotating ones in orange-red, running ones in grey; mirror twins share a hue (+ lighter, − darker) | labels, identity |

Toggles:

- **Ψ-clock.** Faint stripes on every other interval between successive flip and merge parameters.
- **log |γ − γ∞|.** The axis x' = sgn(d) · max(0, log10 |d| + 7), with d = γ − γ∞. The geometric cascade (flips below γ∞, merges above) is then evenly spaced. Ticks read ±1e-k, the point at 0 is γ∞, and the readout still gives γ.

Both toggles appear only when the archive root has a clock (`sweep clock`, below).

Two neutral classes: **not labelled yet** (a cool slate, #8fa3b8, every mode) and, in Address, **one
piece (trivial address)**, p = 1, a period-1 orbit or one-band chaos (a pale warm grey, #d3cec5).

## Mixed-radix address

An orbit of period (or band count) p is an odometer of radices (p1, ..., pk) with p1 ... pk = p, one
radix per renormalization. The main cascade is (2, 2, ...). The cascade of a period-3 window is
(3, 2, 2, ...), a period-5 window (5, ...), and a period-3 window inside two-band chaos (2, 3). The
address n mod p has digits d1 = n mod p1, d2 = (n / p1) mod p2, and so on. The first digit is the
piece of the first renormalization (Feigenbaum 1978; Collet & Eckmann 1980 for windows as
renormalizations; Misiurewicz 1981 for the odometer at the accumulation point).

The radices come from each orbit's continuation history (`core::addressRadices`, `continueRadices`):

- The same p keeps them.
- A merge or halving keeps the prefix with product p.
- A doubling appends 2.
- A window of period m inside q bands appends m.
- With no history (the chain's first orbit, a run, a change of rotation family, or an unrelated jump),
  `factorRadices(p)` puts the odd part first (the window's saddle-node period), then a 2 per doubling.

Chaotic band attractors use their band count's radices. The radices are stored with each orbit (below).
The Viewer only aligns the cyclic shift (`alignAddresses`) and maps digits to colours.

## Labels: computed once, stored per orbit

Every colour comes from stored labels. The Viewer computes no dynamics.

- **Core.** `core/OrbitLabels.hpp` labels one orbit from its stored stroboscopic samples and its last state.
  - **Period or band count.** The smallest p with x_{n+p} = x_n (to 1e-6 of the orbit's size). For a non-periodic orbit, the largest k at which the residue classes n mod k are each connected at the scale of their own longest minimum-spanning-tree edge and lie farther apart than that.
  - **Band centroids.**
  - **Dynamics.** One RK4 integration from the last sample (256 steps per period):
    - over p periods with the variational equation, for a periodic orbit: the leading multiplier of D P^p;
    - over 256 periods with a renormalized tangent vector, for a chaotic one: the largest Lyapunov exponent (Benettin et al. 1980).

    The same integration gives the time-averaged angle, its span and its winding. For chaotic orbits it also gives the distance between the stroboscopic samples and their mirror images −x(t + T/2).
- **Sidecars.** `core/SweepOrbitLabels.hpp` stores the labels in sidecars, one per chunk archive (or run archive), at `<root>/sweep_labels/<hash of the archive's path>.json` (`dynsyslab.sweep-orbit-labels/v1`).
  - A sidecar is written once. Chunks are never touched and no orbit is re-swept.
  - Each orbit also stores its sweep `start` and its address `radices`. These are additive fields of v1: a reader without them ignores them. The labeller computes the radices along each start in point order (continuation order), continuing from the previous chunk's last orbit. A sidecar written before radices existed gets `radices` and `start` once (`addSweepLabelRadices`), the only change a sidecar ever sees. The Viewer derives the radices the same way for any orbit that has none.
  - An orbit without a sidecar is drawn grey ("not labelled yet") until its sidecar appears. A live sweep's labels follow its chunks.
- **Derived when drawn.** What depends on neighbours is derived when drawn, by core functions, from the stored labels:
  - **`alignAddresses`.** Along each continuation chain (computing sweep and start), it picks the cyclic shift of the address so each band continues the band it grew from. After a doubling, the halves of band j get j and j + p. This is the odometer coordinate whose characters are the cascade's Koopman eigenvalues (research THEORY.md, Theorem A, Corollary A3 and section B; Misiurewicz 1981).
  - **`attractorIdentity`.** It joins orbits into attractors when either holds:
    - they sit at one parameter value with the same rotation family, mirror parity, period and position (several starts or sweeps on one attractor);
    - they are neighbours along a chain with no jump.

    It then pairs mirror twins: same family, opposite parity, overlapping range. Under the symmetry (θ, t) → (−θ, t + T/2) of the driven pendulum (Swift & Wiesenfeld 1984), a periodic orbit is asymmetric when its time-averaged angle is non-zero. A chaotic orbit is asymmetric when its mirror image lies more than three typical sample spacings away.

## Backfill

```
dynsyslab-cli sweep labels <sweep>... [--runs LABEL] --archive-root ROOT
dynsyslab-cli sweep labels <sweep>... --submit [--every 8] [--priority -10] --archive-root ROOT
dynsyslab-cli sweep clock flips-merges.json [--key pendulum] [--scale 1] --archive-root ROOT
```

`sweep labels` labels every published chunk that has no sidecar yet and adds radices to older sidecars. It is incremental, and a second run over a finished sweep does nothing. Adding radices to every sidecar of the sweep-trial root (about 23,000 orbits) took 75 s on 8 processes, almost all of it reading chunk headers for the orbits' starts.

With `--submit` it queues the same work on the root's job store as `sweep_labels` jobs at a negative priority, so the sweeps' own chunks always go first. It submits one job now and one more after every `every`-th unpublished chunk job of each sweep (`afterany`). The labels therefore follow a running sweep. Jobs with the same sweep list never run together (spec claim), so two of them never race for a sidecar.

`sweep clock` writes `<root>/sweep_labels/clock.json` (`dynsyslab.sweep-clock/v1`) from a file of flips and merges in either form:

- `{flips: [...], merges: [...] or {"2": x, ...}, inf}`;
- a flip_cascade report with `flips: [{amplitude}]`.

`--scale` converts driver amplitudes to the axis coordinate.

Cost (sweep-trial root, 2026-12-10): 19,044 orbits (13.9 million samples) took 2,519 core-seconds, 0.13 s per orbit, or 25 minutes on 10 processes. A 128-sample orbit takes about 70 ms and a 1,024-sample orbit about 0.2 s (the band test is quadratic in the samples).

Nearly all of the integration is the 256-period Lyapunov run of chaotic orbits: about 0.26 million right-hand sides with a tangent vector. A periodic orbit costs p periods, about 1,000 right-hand sides per period. The sweep itself integrates each orbit with about 98,000 accepted DOP853 steps (about 1.2 million right-hand sides) for its transient and samples.

So labelling costs about a fifth of the sweep for a chaotic orbit and well under 1 % for a periodic one. It runs at a lower priority than the sweeps.

## Viewer

Everything below can be driven without a person at the window: the launch flags open a sweep in a
chosen mode, the Viewer CLI renders the same picture to PNG, and `sweep-board` prints the job board
as JSON.

### Launch flags

| Flag | Meaning |
| --- | --- |
| `--sweep <id or status.json>` | Open that sweep at once (its default view, **All sweeps of this problem**). An id is looked up under `--archive-root`. |
| `--archive-root <root>` | The archive root whose catalogue loads behind the sweep (its sweeps, point store and labels). |
| `--sweep-mode <grammar>` | The colour mode and toggles of the first sweep plot shown (below). |
| `--sweep-poll-seconds <s>` | How often the status files are checked for progress (default 5). The plot and the job board reload when a status file's `update_counter` rises. |
| `--source`, `--catalog`, `--cache`, `--project-root`, `--archive-focus` | The Viewer's general flags ([VIEWER_CPP_WORKBENCH.md](VIEWER_CPP_WORKBENCH.md)). |

```
build/claude-viewer-bin6/DynSysLabViewer.exe --archive-root research/koopman-renormalization/sweep-trial --sweep research/koopman-renormalization/sweep-trial/sweeps/b1553a35d59ba274/status.json --sweep-mode address
```

### `--sweep-mode` grammar

`MODE[+clock][+log][+runs]`, in any order after the mode:

- `MODE` is one of `sweep`, `address`, `bands`, `resonance` or `attractor` (the five radio buttons);
- `+clock` turns on the Ψ-clock stripes (needs `sweep clock`);
- `+log` turns on the log axis about the accumulation point (needs `sweep clock` with `inf`);
- `+runs` opens the job board as a grid instead of its folded summary.

It applies once, to the first sweep figure that loads. The mode, the toggles, the board's state and
the view then survive every live reload. The Viewer CLI takes the same grammar after the view name:
`render --view sweep_composite:resonance+log+runs`.

### Job board

The board sits in the toolbar band above the plot, right of the Dimensionless/Dimensional and scale
controls (`PlotDragToolbar.cpp`, drawn by `SweepBoard.cpp`). It takes no height from the plot. A click
anywhere on it folds or opens it (the `[+]` / `[−]` marker).

- **Folded:** one line, `Running: <sweep>, <%>, ETA <t>, <n> chunks, <n> workers` (several sweeps are
  counted), followed by `<n> chunks failing` in red when any are, and a hosts line.
- **Open:** a head line (the summary and the hosts), then a grid with one cell per running sweep, as
  many columns (cells of at least 230 px) and rows as the band holds, with `+N more sweeps` in the last
  cell when they do not fit. Each cell has two lines:
  - the sweep: its label, overall % done, ETA, chunks and workers, and the sweep's status in red
    (`stalled`, `2 chunks failing`);
  - its current chunk: the parameter range, the chunk's % and ETA, `@ host` when the worker runs on
    another machine, and `+k more` when the sweep runs several chunks. A failing chunk shows its
    failure in red instead of % and ETA. A coloured bar on the cell's left is green, or red when
    anything in the sweep fails.
- **Hosts line:** `Hosts: archive-host 8 workers · compute-worker 4 workers (connected)`. This machine first by its
  name; a remote host is `(connected)` while any of its workers has a fresh heartbeat, else `(stale)`.

An exported PNG draws the same board (without the marker) between the bar and the plot: folded unless
`+runs` is given.

### Strips

Behind the samples, in the plot (`SweepPlotDraw.cpp`):

- **Grey:** each running sweep's whole planned range, from its first to its last grid point, half a
  grid step past each end. It stays until the sweep finishes (its status leaves `running`/`stalled`).
- **Green:** each running chunk's range, the same half step past its end points. It moves as chunks
  publish: the reload that brings a chunk's samples drops its strip and shows the next chunk's.
- **Red:** a chunk whose worker fails (below).
- **Labels:** at the top of the plot, above each green or red strip, a small label with the chunk's %
  (live), its failure text in red, or for a remote worker a short host tag first (`compute 42%`; the
  host name up to its first `-`, `.` or `_`, at most 10 characters). A label that would overlap its
  left neighbour is left out; the board lists every chunk.

### Failure states

From each entry of the status file's `workers[]`. The heartbeat's age is the larger of
`heartbeat_age_seconds` and now minus `heartbeat_utc`, so a sweep whose status writer is itself
suspended still ages. A worker is remote when its `host` differs from this machine's name (case
ignored). Stale means older than 120 s, the queue's own rule for remote workers.

| Condition | Strip and board text |
| --- | --- |
| remote, `alive` false or heartbeat stale | red, `remote stalled N min` |
| local, `alive` false (the process is gone; the queue requeues the orphan) | red, `crashed – requeued` |
| local, `alive` true, heartbeat stale (suspended or hung) | red, `stalled N min` |
| `attempts` > 1 | red, `retry A/L+1` with `L` = `retry_limit` (2 when absent) |
| otherwise | green, the chunk's % |

The rules are checked in this order. A sweep whose status `state` is `stalled` shows `stalled` in its
cell.

### Status-file fields read

`dynsyslab.sweep-status/v1` (written by `SweepStatus.cpp`), and nothing else: no job store and no
manifest.

- Top level: `label` (else `sweep_id`), `state`, `points.total`, `points.done`, `eta_seconds`,
  `elapsed_seconds`, `orbits.computed`, `archive_root`, `update_counter`.
- `sweep.axes[0]`: `first`, `last`, `points`, `path`; `sweep.value_component`. Point index `p` lies at
  first-axis index `p mod points`.
- `workers[]`: `worker`, `host`, `alive`, `chunk` `[first, last]`, `points_done`, `point_count`,
  `current_point_fraction`, `heartbeat_utc`, `heartbeat_age_seconds`, `attempts`, `retry_limit`.

A chunk's % is `(points_done + current_point_fraction) / point_count`. Its ETA is the remaining points
times the sweep's mean seconds per point and worker (`elapsed_seconds` × live workers /
`orbits.computed`). Composite and union views gather every status file under `<root>/sweeps` with the
same first-axis path and value component; the others read the shown sweep's file only.

### Board as JSON

```
DynSysLabViewerCli sweep-board <root>/sweeps/<id>/status.json [--all]
```

prints `dynsyslab.viewer.sweep-board/v1`: `summary` and `hosts` (the board's lines) and `runs[]`, each
with `label`, `fraction`, `eta_seconds`, `x0`, `x1` (the grey strip), `status`, `chunk_count`,
`worker_count` and `chunks[]` (`x0`, `x1`, `fraction`, `eta_seconds`, `worker`, `host` (empty: this
machine), `alive`, `failed`, `status`). `--all` covers every sweep with the same first axis, as the
composite view does. It reads the status files only and changes nothing.

### PNG renders

`DynSysLabViewerCli render` draws the figure the Viewer shows, without buttons or cursor, into a PNG.
The view names are `sweep_composite` (all sweeps of this problem), `sweep_bifurcation` (this sweep) and
`sweep_union` (all known orbits); the mode grammar follows a colon.

```
DynSysLabViewerCli render --archives <empty folder> --source <root>/sweeps/<id>/status.json --view "sweep_composite:sweep" --width 1400 --height 860 --output sweep.png
DynSysLabViewerCli render ... --view "sweep_composite:address" --output address.png
DynSysLabViewerCli render ... --view "sweep_composite:bands+clock" --output bands.png
DynSysLabViewerCli render ... --view "sweep_composite:resonance+log" --output resonance.png
DynSysLabViewerCli render ... --view "sweep_composite:attractor+runs" --x-range 1.06:1.10 --output attractor.png
```

Each writes one PNG and prints a JSON line with the output path. The picture has the colour line
(`Colour: Band count, Ψ-clock stripes`), the mode's compact key, the job board when sweeps are running
(the grid with `+runs`), the grey, green and red strips with their labels, and the readout strip (the
parameter range shown, points in view and the progress title). `--x-range a:b` and `--y-range a:b`
set the view.

### Labels and clock commands

`dynsyslab-cli sweep labels` and `dynsyslab-cli sweep clock` (section Backfill above) write the stored
labels and the Ψ-clock that the Address, Band count, Slowest resonance and Attractor modes and the two
toggles read. Without labels every sample is grey (`not labelled yet`); without a clock the two toggles
are absent.

## Large live diagrams

Large diagrams (over 50,000 samples across the payload) no longer keep every sample in
both the payload and the plot. `SweepDisplayData` builds an immutable, disk-backed spatial
hierarchy for each published chunk and displayed page. Chunk path, size, modification time,
selected orbit rows, plotted component and wrapping identify reusable geometry. Labels and
colour modes remain separate, so new classifications invalidate the image without rebuilding
the sample index. Metadata reads use the core `ArchiveSelection.hpp` stored-member API and
skip large sample arrays. When a chunk records the selected component and wrap period,
the Viewer can read its stored `value` member without decompressing the full state matrix.
Indexed trajectories reuse their recorded retained-sample counts.
Heartbeats share the same geometry and raster revision. New chunks extend
the display, preserving zoom, navigation history and colour mode.

`SweepLod` uses a balanced k-d hierarchy (Bentley, 1975, [Multidimensional binary search trees
used for associative searching](https://doi.org/10.1145/361002.361007)). An off-screen chunk is
rejected before reading its file. A node collapses to an original sample only when its bounding
box spans at most 0.75 display pixels on each axis; otherwise the query descends to original
double-precision samples. Counts include all samples represented by collapsed nodes. This is
a display approximation, never a change to the scientific archives or a certificate. Thin,
spatially separated branches remain distinct; colours within a subpixel cluster use its
representative's category. Zooming reveals the original samples and their categories.

One background worker serves each plot with one replaceable pending viewport. A newer gesture
cancels obsolete work. A publication at the same viewport lets the current frame finish and
queues only the newest revision. For large fits it renders four independent column ranges
with overlapping guard pixels. Publishing into one range can reuse the others. A zoomed
viewport without a covering raster can publish interim frames from the ongoing query.
The renderer projects the samples once and produces the colour layers together. Switching
modes changes the layer at the same plot bounds and leaves Reset available.
Painting clips and transforms the most recent image while the worker runs. The readout shows `refining detail` until a matching
raster finishes. Back can reuse a completed raster. Reset keeps a separate copy of the last
overview so the first paint covers more than the old zoomed region. Mouse input invalidates the
window for a later paint, and the toolbar caches static text and controls between gestures.
Sweep loading and indexing run on the payload worker. The first payload shows the controls,
job board and last complete fitted diagram from the Viewer's persistent cache. New single-axis
wrapped sections stream the archived values into a fitted raster in half-pixel vertical bins,
at 1600 by 1000 pixels, before constructing the exact indexes needed for deep zoom.
Address colours preserve their sample phase. The fitted image covers the whole parameter range.
The cache keeps fitted tiles so a publication rebuilds only the column ranges it changes.
A newly opened archive with an empty cache needs an initial source scan. The expanded board measures
each card's full text and lists all assigned chunks. Drag the cards horizontally or use the
scrollbar to view other sweeps. On a short window, the wheel also scrolls vertically when the
chunk details exceed the board height. Single-axis diagrams show batches
of indexed chunks as they become available. The raster is drawn at display resolution with
fractional pixel coverage and a density-weighted average where colours overlap. Composite change polling
also runs off the input thread, with only one status check outstanding.

Cache budgets are 16 MiB for decoded chunks, 16 MiB for chunk metadata, 32 MiB for disk pages
and 32 MiB of completed viewport rasters per plot. Four cached overview strips, the in-flight
raster, orbit metadata, and up to four chunks being decoded/indexed are additional working
memory. Interactive rasters are capped at two million pixels. The raster worker uses one
density sum and three colour sums per active mixed palette per pixel. A flat palette reuses
the shared density without allocating colour sums. Windows demand-maps small index files
while visiting them and falls back to the bounded page cache for larger files.
The full fit and its reusable strips are saved in the Windows Viewer user data directory.
Display indexes live under the system temporary directory's `viewer_compute_archive`.
Immutable archive indexes can be reused on restart, up to a 12 GiB disk cache budget.
A changed archive fingerprint, component, orbit selection, or index version requires a new index.
Old entries are pruned on startup. Windows keeps indexes pinned while an open plot uses them.

PNG rendering uses the same hierarchy synchronously at the requested image resolution.
SVG/HTML exports contain a bounded selection of original samples at the output resolution
(at most 2048 by 2048 cells) and identify the source sample count in the notes; zooming an
export cannot recover points omitted from that export. Use the native Viewer for deep exploration.

Validation: `dynsyslab_sweep_lod_tests` covers two million samples, thin branches, deep precision,
off-screen I/O, cache bounds, cancellation and live additions. `dynsyslab_sweep_streaming_tests`
publishes real chunk archives, checks heartbeat/index reuse, appended data, navigation preservation
and bounded vector export, and reports 1280 by 720 interactive paint timings during refinement.
Pass a sweep status file to that executable to probe the full composite, including pan, zoom,
refresh and Reset. Append `sweep_composite startup-cache` after the status file to time the
cached first frame in a new process. The native plot cursor test checks overflow scrolling and dragging the job board.
`dynsyslab_sweep_payload_tests` continues to cover small plots and all existing colour modes.

## Limits

- No itinerary colouring (the first symbol of one-band chaos in a fold partition). It needs a partition (the critical curve of the period map), which the labels do not hold.

- Labels are numerical classifications, not certificates.
- With 128 samples, band counting cannot see bands that are about to merge (no gap). Near a merge it undercounts, as a hull classifier does.
- Mirror parity uses the time-averaged angle. It assumes the drive-induced symmetry above and an angle component (the plotted, wrapped one).
- Dynamics are integrated in the sweep's coordinate system. Solution archives are labelled as dimensional runs of the like-sweep's system.
