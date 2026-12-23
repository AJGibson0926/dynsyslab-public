# Parameter sweeps (unattended bifurcation diagrams)

A parameter sweep integrates one driven ODE system at every point of a one- or two-axis parameter
grid, discards a transient, and keeps only the section samples of the retained cycles. The samples
form a bifurcation diagram. A sweep runs unattended on the native queue for hours, survives crashes
and reboots, and can be watched live in the Viewer. After submission every step is deterministic.

How-to: [docs/PARAMETER_SWEEPS.md](../PARAMETER_SWEEPS.md). Example:
`examples/native/pendulum-cascade-sweep.json`.

## Central bifurcation archive

Each archive root can contain a `bifurcations` directory with one SQLite file per dynamical
system and a small `catalog.sqlite`. The catalog maps immutable chunk paths to system files.
Each system file groups chunks by the swept axes, the section definition and the fixed system
parameters. Two damping values give two diagrams when damping is fixed. Starts, solver
choices and integration lengths can contribute to the same diagram.

The system file holds the original NPZ bytes, their SHA-256 digest, section values and
compact orbit headers used for startup. It also keeps a fitted Viewer image and its update tiles so a new
profile can open an existing diagram without a local display cache. The packer publishes
the latest two fitted views per system, including their tiles. Viewer opens the central files read-only.
Native readers can open the logical
chunk path directly from SQLite. The queue database continues to hold job and orbit indexes.

`python tools/pack_sweep_chunks.py <archive-root>` appends published chunks and verifies
the archived bytes. Use `--follow` on the archive host to keep the archive current during
publishing. `--restore-chunk sweeps/<id>/chunks/<name>.npz` restores
a chunk for a direct NPZ reader. Existing workers can finish against their current files
while pack-aware readers use SQLite.

Use `python tools/sweep_overlap_audit.py <archive-root>` for a read-only audit.
The report distinguishes sweep memberships that reuse an indexed orbit from
repeated orbit keys stored in distinct physical chunks. It also counts
byte-identical packed payloads by digest and reports how many repeated-key
chunks still have canonical index or sweep status references. Different initial
conditions, solver settings, and continuation branches can legitimately share
parameter coordinates. Legacy chunks without orbit keys are counted separately.
A repeated key identifies the intended computation and may have different
stored outputs, so the audit leaves every packed chunk and logical path intact.
Live writers can publish between the scheduler and archive snapshots.

Use `--retire-loose --dry-run` on the packer to verify cleanup candidates before
applying `--retire-loose`. Retirement verifies all candidates first, checks
active dependencies again, and removes only the loose copy of a verified
central payload. The original logical path remains readable and restorable.

Run `dynsyslab-cli queue audit-overlap --archive-root R` to inspect current
running and queued sweeps. It reports reusable orbit memberships, fully covered
queued chunks, and pending chunks that share unpublished work with an active
chunk. The scheduler holds exact overlaps while the first calculation runs.
After publication both local and remote execution use the archived result. The
coordinator finalizes a fully covered chunk itself using its original lease and
the normal publication path, so that chunk requires no worker transfer.
The background monitor checks every five minutes while there are at least
10,000 planned points in active campaigns or any sweep has been queued or
running for at least 30 minutes. To read its last report, pass `--latest`.
The monitor reads the scheduler index at low priority with a 75-second scan
budget and retries a busy or interrupted attempt in 30 seconds. The last
successful report stays available alongside the most recent attempt and its
retry timing. The on-demand archive audit above checks physical storage.

## Specification

A sweep is an ordinary `dynsyslab.compute-job/v1` solve job with `campaign.enabled` and a
`campaign.sweep` block. No new top-level format is needed: the axes, chunking, queue options and
registry are the campaign's ([JOB_QUEUE.md](JOB_QUEUE.md)).

| Key | Meaning |
| --- | --- |
| `campaign.axes[]` | 1 or 2 axes. `path` accepts `system.parameters.*`, `system.driver.*` (amplitude, frequency_hz, phase_rad), presets and initial conditions; `values` or `start`/`stop`/`points`. An optional `scale` multiplies the value applied to the job (`2.25` turns γ into the amplitude 2.25γ) while the recorded coordinate stays γ. `label` names the axis in plots. The first axis varies fastest. |
| `campaign.systems_per_job` | Points per chunk, which is one queue job. `sweep submit` defaults to 8. |
| `time.transient_cycles`, `retained_cycles`, `samples_per_cycle` | Required. Cycle-based time on the driver period T = 1/`frequency_hz`. |
| `sweep.sampling` | `stroboscopic` keeps the state at every whole driver period t₀ + kT of the retained cycles. `poincare` keeps every crossing of the section x_c = value in `direction` (1 rising, −1 falling, 0 both). It needs `samples_per_cycle` ≥ 4. |
| `sweep.section` | `{component, value, direction}` (poincare only). |
| `sweep.value_component`, `wrap_period`, `value_label` | The plotted value. `wrap_period` > 0 wraps it into [−P/2, P/2), which suits angles. |
| `sweep.continuation` | Every point after the first on a line of the first axis starts from the previous point's final state, start by start. |
| `initial_conditions` | One or more starts per point (`count`, `values`; or `mode: "grid"` with `ranges` [[lo, hi], ...] and `points` [n, ...] over a box, first state varying fastest). Every start is followed and kept; an orbit is one point × one start. |
| `sweep.transient` | Optional adaptive transient (see "Adaptive transient"): `{adaptive, tolerance, minimum_cycles, max_period, confirm_cycles, check_block_cycles}`, defaults `true`, 1e-8, 50, 16, 8, 16. `time.transient_cycles` becomes the maximum. Absent, every orbit runs the full transient and keys are unchanged. |
| `sweep.cycles_per_block` | Integration block length. It bounds the memory of one point (default 256 cycles). |
| `sweep.status_interval_seconds` | Minimum time between status rewrites (default 5, at least 1). |
| `solver.max_internal_steps` | Step budget per integration block. Set it large for long transients. |

A sweep has these restrictions:

- The system is a native ODE system.
- `controller.kind` is `none`; the forcing is `system.driver`.

Validation rejects anything else before a job is queued.

## Execution

```
sweep submit spec.json --detach
   └─ JobQueue::submitDetailed: registry plan + chunk jobs (job array); continuation chains
      chunk k → chunk k+1 of a line with depends_on afterok; first status.json written
queue serve (resident; `sweep serve ID` = queue serve that stops when the sweep settles)
   ├─ workers: runNext → executeCampaign → executeSweepChunk (SweepChunk.cpp)
   │     per point: axes set → cycle time → system → sampleSection (block by block)
   │     heartbeat sweeps/<id>/running/AAAAAA-BBBBBB.json, throttled status refresh
   │     end: chunk archive (immutable), campaign manifest, registry record, forced status
   └─ steward thread (every 5 s): JobStore::recoverOrphans, refreshActiveSweeps
```

### Section sampling

`core::sampleSection` (`native/src/SectionSampling.cpp`) integrates on an exact cycle grid
t₀ + (k + j/s)T. The grid is computed from the cycle index, so the clock does not drift over long
transients. It integrates in blocks of `cycles_per_block` cycles, and only the current block's
states are held.

- **Stroboscopic sampling** reads the grid points at whole periods.
- **Poincaré sampling** checks each grid interval for a sign change of x_c − value. It first
  brackets the crossing with the cubic Hermite interpolant of the two end states and their
  derivatives, using Illinois regula falsi. It then refines the crossing with Newton steps on short
  integrations from the interval start, with g′ = f_c. The crossing is therefore accurate to the
  integrator's tolerance, not the interpolant's. This follows Hairer, Nørsett & Wanner (1993,
  sec. II.6) on dense output, and Shampine & Thompson (2000) on event location.

If integration fails, the rows computed so far are kept and the termination is recorded. With
continuation, the next point then restarts from the specified initial conditions.

### Adaptive transient

With `sweep.transient`, the transient ends at the first whole cycle k ≥ `minimum_cycles` at which
the stroboscopic state x_k = x(t₀ + kT) repeats with some period p ≤ `max_period`:

  |x_j[i] − x_{j−p}[i]| ≤ `tolerance` · (1 + |x_j[i]|) for every component i and each of the last
  w = max(p, `confirm_cycles`) cycles j.

The value component is compared on the circle when `wrap_period` is set. The retained cycles start
at k, so the samples stay on whole driver periods. While it checks, the transient integrates in
blocks of at most `check_block_cycles` cycles; on convergence the rest of that block is discarded.
An orbit that never settles (chaos, a quasi-periodic torus, a period above `max_period`) runs the
full `time.transient_cycles`. This steady-state test on the sampled orbit follows Parker & Chua
(1989, sec. 2.5 and 6.1). It is a heuristic: a slowly converging orbit can pass the test early
when the tolerance is loose, so choose the tolerance well below the plotted resolution.

The transient used is recorded per orbit: `transient_cycles` (and `converged_period` when it
converged) in the chunk's orbit notes, and the `transient_cycles` column of `sweep_points`. The
rule is part of the orbit content, so adaptive orbits never reuse fixed-transient orbits or the
reverse.

### Continuation

With continuation, points follow lines of the first axis:

- Chunk boundaries never cross a line.
- The first point of a chunk takes the previous point's final state through the point store, from
  whichever immutable chunk archive holds that orbit.
- The queue dependency guarantees that this archive exists before the chunk starts.
- Lines of a second axis are independent and run in parallel.
- Each start continues its own orbit. Without continuation every point restarts from the same starts.
- A decreasing first axis (`start` > `stop`, or descending `values`) runs the continuation downward.
  An upward and a downward sweep over the same range are different branches, so hysteresis shows.

### Crash, reboot and resume

| Event | Recovery |
| --- | --- |
| Worker process dies (crash, kill, reboot) | The next `queue serve` steward requeues the job. A job is not charged for a dead worker until `attempts > retry_limit + 3`. A chunk restarts from its first point. |
| Chunk already published | A rerun finds its archive and does not recompute it. |
| Chunk failed or cancelled | `campaign repair ID` resubmits every unpublished chunk. For a continuation sweep the resubmitted chunks keep their order (afterok on the predecessor's new job). |
| Status file lost | `sweep status ID` rebuilds it from the registry and the chunk files. |

`campaign restructure` refuses continuation sweeps, because splitting a chunk would break the
chain of dependencies.

Threads and memory are bounded by the queue:

- `--workers N` sets how many chunks run concurrently.
- `--max-threads` and `--max-memory-mib` limit each job.
- A point holds one integration block, never a whole trajectory.

## Point store (additive results)

A sweep never recomputes an orbit that any earlier sweep under the same archive root computed. The
point store is three tables in the job-store database `job_manager/state.sqlite`
(`core/SweepPointIndex.hpp`); the chunk archives stay immutable and are only referenced.

| Table | Row | Key and indexes |
| --- | --- | --- |
| `sweep_points` | one computed orbit: settings key, branch key, coordinates, start index, start-state hash, origin, chunk archive (relative to the root) and orbit row, computing sweep, sample count, transient cycles used (NULL for orbits recorded before the column existed) | primary key `orbit_key`; indexes on `settings_key` and `branch_key` |
| `sweep_members` | one planned orbit of one sweep (sweep, point, start, orbit key) | primary key (sweep, point, start); index on `orbit_key` |
| `sweep_settings` | one settings group: key, system name, readable settings | primary key `settings_key` |

**Keys** (`SweepKeys.cpp`) are SHA-256 hashes (first 128 bits) of canonical JSON in which every
number is rounded to 12 significant digits, so grids that reach the same value by different
arithmetic share keys. An orbit's content is the system (name, parameters and driver, with the swept
values set), time (start, transient and retained cycles, samples per cycle, coordinate system),
solver (method, rtol, atol, step limits, state bounds) and section (sampling, Poincaré section,
cycles per block, and the adaptive-transient rule only when one is set). The plotted value component, wrap and label are not part of it: they only read
the stored section states.

- *Without continuation*: `orbit_key` = hash(orbit content, start state).
- *With continuation*: `branch_key` = hash(orbit content without the first-axis value, the line's
  seed state for this start, the direction of the first axis, its scale); `orbit_key` =
  hash(branch key, first-axis value, origin). The origin is the first-axis value where the branch
  was seeded.
- `settings_key` = hash(the job without its swept values, with the axis paths, scales and starts).
  It groups every sweep of one system and settings for the union view and queries.

**Reuse rule for continuation.** A known orbit is reused when its branch key, first-axis value and
origin match. Interior start states are not compared: on one branch, the orbit at a value is the one
reached by continuing from the origin, whatever spacing the earlier sweep used. Each orbit records
the hash of the state it actually started from, and its chunk metadata records the value it was
continued from (`continued_from`), for provenance. At submission each line and start chooses its
origin (`campaign.sweep.origins`): if the store holds an orbit of the same branch family at the
line's first value, or upstream of it, the line joins that branch (nearest value first; ties prefer
the branch seeded nearest). Otherwise the line seeds a new branch at its first value. A missing orbit
then continues from the nearest earlier orbit on its branch: the previous point of the line, or a
known orbit between it and this value, or, at a joined line's first point, the nearest known orbit
upstream. So a denser grid in a sub-interval computes only its new values, and an extension beyond
a known range continues the known branch.

**Planner.** `sweep submit` (and `queue submit` of a sweep) resolves the origins, keys every planned
orbit, records the members and looks them all up. It queues only chunks with a missing orbit. A chunk
whose orbits are all known is published at once: its campaign manifest and registry record point at
the archives that hold them, so `campaign status/validate` see a complete campaign. A continuation
chunk depends on the nearest queued chunk before it in its line. `sweep plan spec.json` reports the
same counts (`orbit_count`, `reused_orbits`, `orbits_to_compute`, `queue_tasks`) without recording
anything. A chunk job looks every orbit up again when it runs, so orbits published meanwhile by
another sweep are reused too, and it records the orbits it computed after publishing its archive.

**Scaling.** One row per orbit (about 300 bytes) and one member row per planned orbit. Lookups by
orbit key, branch or settings group are B-tree index searches, O(log n). A sweep's status reads its
members with one indexed join. 10^6 orbits take a few hundred MB in SQLite and lookups stay in the
microsecond range. Recording is one transaction per chunk.

### Indexing published results

`indexSweep` (`SweepIndex.cpp`, CLI `sweep index`) records a published sweep in another root's store.
It reads the sweep's plan from the campaign registry of the root it ran in, rebuilds the orbit keys
with `sweepOrbits` and records each chunk row by its path relative to the target root, then the
sweep's members. Indexing again changes nothing. `indexSolutionArchives` (`sweep index-archives`)
records single runs sampled once per drive period as one-point orbits of a `--like` sweep's problem,
under one settings group marked `solution archives`. Archives of another system, other fixed
parameters or another sampling are skipped with a reason. The label's members are exactly the archives
of the last call: index again with a narrower glob to drop runs (check and test runs) from the drawings;
their rows stay in the store.

## Results on disk

```
<archive root>/sweeps/<sweep id>/
  status.json                       dynsyslab.sweep-status/v1 (atomic replace)
  chunks/points-AAAAAA-BBBBBB.npz   dynsyslab.sweep-chunk/v2, one per chunk that computed orbits, immutable
  running/AAAAAA-BBBBBB.json        heartbeat of a running chunk (deleted when it publishes)
  trajectories/<key>.npz            solved trajectories of picked points (TORUS_SECTIONS.md), immutable
  serve.log                         output of a detached `sweep serve`
  status.lock                       present only while a writer refreshes the status
<archive root>/campaigns/*.campaign.json   campaign manifests (points[].solution_archives)
<archive root>/job_manager/state.sqlite    job store, campaign registry and point store
```

A chunk archive is written with `writeNpzAtomicNew`, so it appears complete or not at all and is
never overwritten. It contains these arrays:

- per orbit (O rows, only the orbits this chunk computed): `orbit_point`, `orbit_start`,
  `orbit_coordinates` (O × axes), `initial_state`, `final_state` (O × dim) and `sample_count`;
- per sample: `sample_orbit`, `sample_point`, `sample_start`, `coordinates`, `sample_time`,
  `section_state` and `value`;
- `metadata_json`: the sweep description, settings key, system, solver, time, and per orbit the
  start, how it started (`initial_conditions` or `continued`, and `continued_from`), its orbit key,
  cycles completed, transient cycles used (`transient_cycles`, and `converged_period` for an
  adaptive transient that converged), terminations and step counts.

v1 archives (one orbit per point) are read as start 0.

The archive index skips `sweeps/`, so chunks do not appear as loose trajectories.

### Status file

`refreshSweepStatus` builds the status from four sources:

- the registry plan;
- the chunk file names, which give the published points;
- the heartbeat files;
- for unpublished chunks only, one short read of each job record.

It never opens a write transaction on the job store.

- **Writer lock.** One writer per sweep, through an exclusive `status.lock`. On Windows the lock is
  deleted on close, even if the process dies.
- **Throttling.** A refresh is skipped when the file is younger than the interval.
- **Atomic replace.** The document is written to `status.json.partial` and renamed over the file.
- **Update counter.** `update_counter` increases only when the state, counts, result list or worker
  progress change. A reader redraws only when the counter changes.

Fields of the status document:

| Field | Content |
| --- | --- |
| `sweep_id`, `campaign_id`, `label`, `state` | The state is `queued`, `running`, `stalled` (jobs marked running but no live worker), `completed`, `incomplete` (every submitted chunk is done but the submission was cut short; `sweep resume` submits the rest) or `failed` (nothing left that can run; see `problems`). |
| `points` | `{total, done, in_progress}` |
| `chunks` | Counts by job state; `done` means published. |
| `elapsed_seconds`, `eta_seconds` | The ETA extrapolates the mean rate since submission; null until a point is done. |
| `last_update_utc`, `update_counter`, `fingerprint` | Change detection. |
| `workers[]` | For each running chunk: job id, worker, host, process id, `alive`, points done, the current point's fraction, heartbeat age and attempts. A local worker is alive when its process is; a remote one when its heartbeat is younger than 120 s. Remote workers: [REMOTE_WORKERS.md](REMOTE_WORKERS.md). |
| `results[]` | Chunk files relative to the status file's folder, in point order. |
| `sweep` | Sampling, value component and label, wrap, continuation, cycles, axes (label, scale, points, first, last), `starts` and `settings_key`, which is enough to label a plot. |
| `orbits` | `total` planned, `known`, `reused` (computed by another sweep) and `computed` by this one. A point is done when all its orbits are known; `results` lists every chunk archive holding them, relative to the status folder (another sweep's archives as `../<id>/chunks/...`). |
| `archive_root`, `status_interval_seconds` | Settings. |

## Interfaces

| Interface | Entry |
| --- | --- |
| C++ | `dynsyslab/workflow/Sweep.hpp`: `submitSweep`, `planSweep`, `sweepPoints`, `refreshSweepStatus`, `sweepStatus`, `refreshActiveSweeps`, `sweepList`, `sweepSettled`; `dynsyslab/core/SectionSampling.hpp`; `dynsyslab/core/SweepResults.hpp`; `dynsyslab/core/SweepPointIndex.hpp` |
| CLI | `dynsyslab-cli sweep submit spec.json [--detach] [--workers N] [--max-threads N] [--max-memory-mib M]`, `sweep serve ID`, `sweep run spec.json`, `sweep status ID\|status.json`, `sweep list`, `sweep plan spec.json`, `sweep points [--system NAME] [--settings KEY [--output samples.csv]]`, `sweep index <sweep>... `, `sweep index-archives <run.npz>... --like <sweep> [--last N] [--label NAME]`. `queue submit` also accepts a sweep spec, and `campaign status/validate/repair` work on its id. |
| MCP | `submit_sweep` (detached), `sweep_status` |
| Viewer | `DynSysLabViewer --sweep ID\|status.json [--sweep-poll-seconds 5]`. Sweeps are also listed under "Sweeps". `DynSysLabViewerCli render --source <status.json> --view sweep_bifurcation --output p.png` renders without a window. |

The CLI uses a `sweep` command rather than `queue`/`campaign` flags for three reasons:

- One spec file and one id cover the whole life cycle (submit, serve, status).
- `--detach` starts the resident server itself.
- The existing commands still work on the same objects.

The detached server is `dynsyslab-cli sweep serve ID`. It is started with `DETACHED_PROCESS`, breaks
away from the terminal's job object where allowed, and logs to `serve.log`. It serves the whole
queue, not only this sweep, and exits once the sweep is completed or failed. After a reboot, run
`dynsyslab-cli sweep serve ID` (or any `queue serve`) to continue the sweep.

### Viewer

`SweepPayload.cpp` builds four views (the first is the catalog default):

- `sweep_composite`: every orbit of every settings group with the shown sweep's problem: the system
  with its swept paths removed (older descriptions kept the plan's base value there), the axes (path
  and scale) and the section without `cycles_per_block`, numbers to 12 digits. Starts, time, solver
  and block size do not separate groups, so up and down sweeps, other starts and long runs overlay.
  Orbits indexed from solution archives (`branch_key` `solution_archive`) are read as one-orbit chunks:
  the last `sample_count` states at their coordinate. A sweep's label comes from its status file, in
  this root or beside its chunks. Coloured by sweep, in order of each sweep's first
  published orbit. Named by the `label` in the sweep's status file, else its id.
- `sweep_bifurcation`: the sweep's orbits (its members in the point store, including reused ones),
  every sample's value against the first axis, coloured by start index.
- `sweep_bifurcation_mono`: the same in one colour, without a legend.
- `sweep_union`: every orbit the store holds for the sweep's settings group, from any sweep,
  coloured by the sweep that computed it (provenance).
- Series colours follow the explorer's categorical order: #257de0, #f47230, #00a888, #f2a600,
  #ee7fac, #008a17, #6a4ce2, #ec4647.
- The value is the sweep's own value component and wrap applied to the stored section state.
- A two-axis sweep gets one page per value of the second axis.
- The title ends with the state, points done/total and ETA.

Figures of kind `sweep_bifurcation` are drawn by `SweepPlot` (`SweepPlot.cpp`, `SweepPlotDraw.cpp`),
not by the generic plot path. The canvas switches to it when the page holds one such figure
(`PlotCanvasSweep.cpp`):

- The samples are copied once per payload into float32 arrays. The parameter is stored relative to
  the data's centre, so float keeps its digits.
- Each frame blends every sample in view into a DIB section, `D += (C - D) a`. Here a = 0.9 below
  20 000 samples in view and 0.55 above. The squares are 3, 2 or 1 px times 0.75 times the display
  scale, for fewer than 3 000, fewer than 20 000 and more samples.
- Ticks use nice steps of 1, 2 or 5 times a power of ten. The axis names sit inside the frame.
- Labels go through MathText. `sweepMathLabel` (`SweepLabels.hpp`) turns spelled-out Greek names
  into italic letters and keeps TeX as written. Numbers use a true minus sign.
- Every source is always drawn; there are no per-series check boxes. Radio buttons pick the colour
  mode (Sweep, Dyadic address, Band count, Slowest resonance, Attractor identity), and the Psi-clock
  stripes and the log axis about the accumulation point are toggles. The legend explains the selected
  mode only. See SWEEP_COLOURING.md.
- View, Back history (50), colour mode and toggles are kept across a reload of the same source and
  view.
- Exports (`DynSysLabViewerCli render`) go through `figureCard`, which hands the figure to
  `drawSweepFigure`: the same picture without buttons.
- Limit: every sample is visited once per frame, about 20 million stay interactive. A density
  pyramid for larger stores is planned.

Published chunks are immutable, so each is read once per process. A Workbench timer (default 5 s)
reads only the status file's `update_counter`. When the counter rises it reloads the view. The view
needs no network and no job-store access, and works the same during and after the run. In the
composite and union views the timer instead sums the counters of every status file in the root's
`sweeps/`, so any sweep's progress reloads them.

## References

- Okabe, M. & Ito, K. (2008). *Color Universal Design (CUD): how to make figures and presentations
  that are friendly to colorblind people*. J*Fly (the start palette's first entries).
- Hairer, E., Nørsett, S. P. & Wanner, G. (1993). *Solving Ordinary Differential Equations I*,
  2nd ed., sec. II.6 (dense output, Hermite interpolation). Springer.
- Parker, T. S. & Chua, L. O. (1989). *Practical Numerical Algorithms for Chaotic Systems*,
  sec. 2.5 and 6.1 (steady state of a sampled orbit). Springer.
- Shampine, L. F. & Thompson, S. (2000). Event location for ordinary differential equations.
  *Computers & Mathematics with Applications* 39, 43–54.
- Strogatz, S. H. (2015). *Nonlinear Dynamics and Chaos*, 2nd ed., sec. 10.2 (period doubling) and
  12.5 (driven pendulum and Poincaré sections). Westview.
- Taylor, J. R. (2005). *Classical Mechanics*, sec. 12.5–12.7 (the driven damped pendulum's
  period-doubling cascade). University Science Books.
- Yoo, A. B., Jette, M. A. & Grondona, M. (2003). SLURM: Simple Linux Utility for Resource
  Management. *JSSPP 2003*, LNCS 2862 (job arrays and dependency semantics of the queue).

## Log-spaced sweeps

A refinement request may name `log_center`, the accumulation point $\gamma_\infty$. Its values are then evenly spaced in $u=\operatorname{sgn}(d)\max(0,\log_{10}|d|+7)$ with $d=\gamma-\gamma_\infty$, the coordinate of the diagram's log axis, on both sides and down to $|d|=10^{-7}$. Period doublings accumulate geometrically (M. J. Feigenbaum, J. Stat. Phys. 19, 25-52, 1978), so every doubling gets about as many values as the one before. The Viewer sends it whenever a range is issued while the log axis is on; coarse-to-fine passes interleave the same values. `log_centers` names up to three points, `[{"at": 1.0828403, "decades": 7}, ...]`, as the diagram's axis has them ([DIAGRAM_COMPONENTS.md](DIAGRAM_COMPONENTS.md)).

## Attractors a refinement starts on

A sweep runs the same few starts at every value, so an attractor whose basin holds none of them is missed however fine the values are. A refinement whose values start independently therefore also starts on each attractor that the diagram already shows at five values across its range (`SweepStarts.hpp`, `sweepSeeds`): at most six, two closer than 0.3 in the state counting as one (`resources/settings/sweeps.json`). Attractors move little with the parameter, so such a start mostly stays in its basin; near a fold, or where basin boundaries are fractal (C. Grebogi, E. Ott & J. A. Yorke, *Science* 238, 632-638, 1987), it can still leave it. `"known_attractors": false` in the request turns this off. Attractors that no run has found yet need the strategy `attractors`.

## Consolidating sweeps

`sweep consolidate <sweep>`, or the button beside "Issue sweep", makes all sweeps of one diagram a single sweep to every view (`consolidateSweeps`, `SweepPointIndex::setBatch`). One diagram is one problem: the same system, parameters, swept axes and section (`SweepProblem.hpp`), so another damping stays apart. Only a table of names changes: the orbits, chunk files, plans and the scheduler keep the sweep that computed them, and `--undo` separates them again. Sweeps issued later are separate until the next consolidation.

### One file or many

Opening a file costs more than reading a small one. The same 64 MB took 1.10 s to read again as 512 files of 128 KB, 0.33 s as 128 files of 512 KB, 0.18 s at 2 MB and 0.12 s at 8 MB; one 64 MB file was no faster (0.21 s). Chunks are about 0.4 MB, because a sweep publishes often. Consolidation therefore also adds them to the system's combined store, `bifurcations/<system>.sqlite` (`appendSweepPack`), which keeps each chunk whole with its digest and its hot arrays unpacked: 300 chunks took 0.73 s on a first read from it and 1.92 s as files. Appending runs in the background, resumes where it stopped, and stops when less than 8 GB of disk would remain. The chunk files stay; `tools/pack_sweep_chunks.py` verifies a store.
