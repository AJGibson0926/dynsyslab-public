# Changelog

## 0.15.1 — 2026-12-23

0.15.0 was tagged but not released: one of its tests exceeded Windows' path limit on the release computer. This is the same
version with that test corrected.

- The archive folder's own path may be about 215 characters long, not 230; the documents now say so.
- Figures of a job may take five minutes instead of one before they count as failed (a first run on a busy computer).

## 0.15.0 — 2026-12-23

- **Starter diagram** (`sweep starter`): theory's scale, a scout for the end of chaos, then nested sweeps from coarse to fine.
- **Basins of attraction** in the Poincare section of a picked point: an option of the legend colours each state by the attractor it settles on.
- **Where the band count changes**: a sweep that puts its values around flips, band merges and window edges, from the stored labels.
- The last 457 default numbers inside the solver, analysis and controller requests moved to `resources/settings/job-defaults.json`; `tools/build/settings-check.py` keeps code and file together.
- The eigenvalue-optimization and boundary dialogs showed small tolerances such as `1e-10` as `0.000000`, and saved them as zero; every number now keeps its digits.
- `tools/build/ui-loop.sh`: build one program for fast edits, run its tests, open a copy (`DYNSYSLAB_DEV_UI`, docs/BUILD_SPEED.md).
- New job kind `reference_learning`: repeats a controlled run and corrects the reference its controller is given until the output follows the wanted waveform (docs/architecture/REFERENCE_LEARNING.md).
- The workbench opens saved jobs of every kind.
- Certified series products are 4 to 70 times faster (interval rounding without library calls, products bounded as dot products).
- New query `stable_windows`: every attracting cycle in a parameter range, with where it is born and ends, however small its basin.
- The search for coexisting attractors is 2.4 times faster, finds a few more cycles, and lists each cycle once: windows that end in a pitchfork now end exactly there.
- **Large diagrams open faster.** The band labels and ergodic averages of a sweep archive are read from one packed copy in the Viewer's cache instead of thousands of small files.
- `DynSysLabViewerCli` opens a diagram or result file without listing the whole archive first, takes the file as a plain argument (`render status.json`), and answers `--help` after any command.
- A large sweep diagram opens in 14 s instead of 23 s when its labels changed (8 s otherwise) and keeps 0.5 GB instead of 1.2 GB afterwards: mirror twins are found through an index, averages are worked out beside the labels, and what a stored colouring was made from is let go.
- Builds: `tools/build/ui-loop.sh` compiles the interface for fast edits (one file: 36 s to 12 s); all test programs link again in 84 s instead of 350 s (docs/BUILD_SPEED.md).
- Analytic query `bubble_twist`: a proof with interval arithmetic that the period of the undamped bubble grows with its energy, in seconds (docs/architecture/BUBBLE_TWIST.md).
- `dynsyslab-cli analytic list` prints every analytic operation with one line each; an unknown operation is an error that says so.
- `dynsyslab-cli COMMAND [OPERATION] --help` (or `help COMMAND`) prints that command only; an unknown command is an error that says so.
- `sweep workers ID local|all|HOST...` (and `campaign workers`) moves a waiting or stopped sweep to another computer.
- Basins are drawn in the pale colour of their attractor, over the whole section shown.
- Long labels no longer break a run: file names are shortened (with a hash of the full name) and atomic writes accept paths over 260 characters. A sweep with a long label in a deep folder computed its points and then failed, three times, to publish them.
- **Cascade constants belong to their problem.** The flips, merges, limit and log axis of `sweep clock` were drawn on every diagram of an archive, also at another damping. They are now stored for a system, its parameters and drive frequency (`sweep clock --sweep ID`) and drawn on those diagrams only.
- The theory's marks for the pendulum go on as far as the diagram does, not only to the eighth.
- **Submitting a large sweep takes seconds**: 12 s instead of 11 minutes for the 12,000 orbits of a starter diagram, in a store of 1 GB. The store reads known orbits in one transaction, in key order, with a cache that fits; it no longer blocks the coordinator meanwhile.
- Remote workers get the server's reason when it refuses a request that is too large; closing the connection used to destroy the reply in one case of three.
- Experiments, campaigns and control searches save and reuse results whose full path is longer than 260 characters; one writer
  replaces six. The archive folder itself must stay below about 215 characters, for its databases.
- `docs/INDEX.md` lists every document (`tools/maintenance/docs_index.py`, which also checks the links).
- **Ergodic colouring 40 times faster**: 2 s instead of 85 s for the 546,000 orbits of the pendulum diagram. Its principal axes come from one covariance matrix instead of hundreds of passes over all components, orbits are compared only when they can join, and a parameter column no longer grows past its tolerance by chaining.
- `tools/build/sample_stacks.py` shows where a running program spends its time.
- **Quiet while sweeps run**: a diagram that grows while it is shown is redrawn as often as a quarter of a processor core allows, at least once a minute, and not at all while the window is minimized (`live_refresh` in `views.json`). It used to rebuild after every published chunk.
- **Smooth panning of a bifurcation diagram.** The picture is drawn larger than the view and moved, not drawn again from a coarse one.
- **Theory's marks** under Constants: the pendulum's Melnikov threshold, the strong-drive bands and located values. Job labels keep clear of
  the constants, and a drive amplitude stops at zero.
- **Select parts of a bifurcation diagram.** A click takes the connected component under the pointer, Ctrl + click the branch, window or
  region that can be told apart at the present zoom; Shift adds, Alt removes. The torus and the Poincare section show the selection only
  (`docs/architecture/DIAGRAM_COMPONENTS.md`).
- **Log-distance about any cascade.** The diagram's cascades are found from its data and ordered by which lies in whose chaos; the log axis
  has up to three centres, of the selected cascades or the outermost ones in view.
- **Sweeps started in the Viewer get their labels** (period, band count, resonance) like those from the command line, every pass
  of a progressive one included. They stayed grey, "not labelled yet".
- **Search for coexisting attractors** finds attracting cycles by Newton's method and continuation, so an attractor with a tiny
  basin is found without a run that starts in it. Each new window gets a sweep of its own that starts on the cycle.
- **Band counts up to 256** (32 before) and cycles up to period 256 (64 before) in the labels of new orbits.
- **Even out the density**: a sweep whose values go where the diagram has fewest, on the axis shown. The dialog explains each target.
- **Finer sweeps follow every known attractor.** A refinement also starts on each attractor the diagram shows in its range.
- **Poincare section like the diagram**: zoom, box zoom, pan and wrap-around from -π to π. Shift + wheel zooms the parameter axis (it was
  Alt). A tray above the torus resets the views, plays, saves and sets the movie's number of frames; frames follow log-distance.
- **Repeated orbits are recognised** when a sweep is computed or consolidated, and a point's orbits are solved once each. The fixed points
  of the period map at nearby flips, folds and pitchforks can be opened from the legend.
- **Default settings are files** (`resources/settings`, `docs/architecture/SETTINGS.md`): systems and their presets, sweeps, the torus panes.
- **Select point: a simpler, faster torus pane.** The torus and the Poincare section are two plots of equal size with a legend strip
  between them (phase, orbits, options). Only the selected trajectory is drawn at first; other attractors, unstable orbits and
  eigen-directions are options. A pick solves its own attractor only, and every solved trajectory is stored in the sweep's
  `trajectories/` folder and read back. Orbits are reported at their minimal period (slowly converging period-1 orbits no longer
  appear as "P2, P3, P11" sinks). Dragging the red line moves the trajectory with it; Shift + drag computes a movie, four frames
  at a time, with a Play/Pause button. The nearest-orbit lookup of large sweeps has its own index (4.3 s before).
  `docs/architecture/TORUS_SECTIONS.md`.
- **Large sweeps in the Viewer: colours and the second row of buttons at once.** The window draws with the last computed colours and
  brings them up to date in the background; the first pass shows the quick modes before the ergodic partition. The headers of the
  chunk archives are stored per diagram, so a reload of 7,136 files takes seconds instead of a minute and a half
  (`docs/architecture/SWEEP_COLOURING.md`, "In a window").
- **Preview and Bifurcations tabs keep their own plots** and load independently; switching no longer empties either.
- **Structures on the initial-condition board** are red and on by default and follow the system's parameters: the separatrix is a closed curve
  only when the system has no damping; with damping the saddle's manifolds spiral into the wells.
- **The Bifurcations tab shows the sweep made at the system's parameters** (`bifurcationDiagrams` with a system and its parameters):
  an undamped system gets the undamped sweep and a damped one a damped sweep; without an exact match, the parameters with the most
  points. The Viewer's P and Q buttons keep their places, greyed, on a page whose curves have not been searched for.
- **System tabs** have a cross that takes the system out of the data tree, and each remembers whether it shows Preview or
  Bifurcations. The library's description has a cross too, and a selected card is highlighted in one piece.
- **Torus pane: the diagram's colours, an even movie, a hand on the red line.** The torus, the Poincare section and the legend have the
  colours of the diagram's colour mode and follow it (`SweepPlot::pointColours`). A drag turns the torus and Shift + drag moves it; it opens
  at 40/25 degrees with the phase at its top left. A movie plays once all frames are solved and repeats, with pause/play and save icons.
  The legend takes room only for what it shows. The red line has a hand pointer, and Ctrl snaps it before or during a drag.
- **Every attractor of the diagram is in the torus and the section.** The solver starts from the nearest archived orbit of every line of
  the diagram on both sides of the parameter (it took the 12 nearest orbits, which often lay on one attractor), and groups them by
  attractor from their archived samples, so that each is solved once (`SweepSeeds.hpp`, `SweepPointIndex::nearLines`). "All attractors"
  is on by default, and all points picked at one parameter share one stored result.
- **The pendulum's default is the sweeps' pendulum**: damping 0.75 N m s and gravity 2.25 m/s^2 with unit mass and length, in the
  solver, the command line and the application. It was 0.02 and 9.80665, which the preset `earth_small_angle` keeps; the other
  presets are unchanged. A job without a preset that leaves these values out now runs with the new ones.
- **Log-spaced sweeps.** A sweep issued while the diagram shows log-distance has its values evenly spaced in it (`log_center`).
- **Consolidate sweeps** makes every sweep of a diagram one, and puts their files into the combined store that loads fastest
  (`sweep consolidate`, `SweepPackWriter.cpp`). Issue sweep, Select point, Find curves and Consolidate are icons with tooltips.
- **Angles end at -π and π**, with ticks there, on the diagram's axis. The section plot starts its range where no curve crosses it, so
  neighbours on the torus are neighbours in the plot, and "All phases" draws the curves its points follow as the plane turns.
- **Mouse wheel: Ctrl zooms the vertical axis and Alt the horizontal one** in every plot (they were the other way round), and with
  Shift the same for a target or a group of initial conditions.
- **Torus pane: Poincare section, turnable plane, periodic orbits (stream torus-poincare).** The selected-point pane of the bifurcation diagram now shows, under the torus, the Poincare section at the plane's angle; dragging the plane turns it about the vertical drive axis (labelled with $\omega$ and a winding arrow) and the section follows live, the movie waiting while it is held. Every coexisting attractor of the point is shown (both mirror branches of the pendulum, e.g. the top branch of a flip), with the periodic orbits found by Newton on the period map: sinks (filled), saddles (open diamonds), sources (open circles), their Floquet multipliers, eigen-direction arrows and the bifurcation they indicate (flip, fold, Neimark-Sacker). New core API `core/TorusSections.hpp`, `core/SectionGrid.hpp` and contract `dynsyslab.torus-sections/1`; trajectories are sampled 256 steps per period with a cubic between grid samples (the polygonal kinks of the old 64-per-period archive are gone). `docs/architecture/TORUS_SECTIONS.md`.
- **Workbench: structures on the initial-condition board, one time-series plot, direct "Open in Viewer" (stream ic-board).** Three toggles
  after "Points" draw equilibria (filled stable, open unstable, cross saddle), saddle separatrices and a sparse arrow field, computed by
  the new core call `planeStructures` (`docs/architecture/PLANE_STRUCTURES.md`, test `dynsyslab_plane_structures_tests`). The preview and
  live-solve time series are one plot with two ordinates (state 1 solid on the left, state 2 dashed on the right) for any number of
  initial conditions. "Open in Viewer" on the Bifurcations tab starts the Viewer on the diagram itself instead of building the default figure first.
- **Lyapunov strip fixes.** The missing-exponent note sits above the strip and now works on finished sweeps (the sweep is named by its status file); the strip has y ticks; the Select point line and range also show on it and a click there selects; a tooltip "γ = value · event" follows the pointer while Select point is on or Ctrl is held (event name when snapped).
- **Sweeps label themselves.** `sweep submit`, `run` and `refine` queue the `sweep_labels` jobs (Lyapunov exponent, Floquet multiplier, period, bands) behind the new sweep at priority -10 and report them under `labels`; `--no-labels`, `--label-every`, `--label-priority` adjust it. Thin client over `submitSweepLabels`; test `dynsyslab_cli_sweep_labels_chain`. Specs for the two massive pendulum sweeps (beta 0.75 and 0): `examples/native/pendulum-massive-beta*-sweep.json`.
- **Job board groups the passes of a refinement.** Sweeps named "<name> · Pass N" show as one card with "<" and ">" marks (and "n/N") that page through the passes; display only, the jobs stay independent. The Λ button moved to the end of the second toolbar row and the toolbar reserves height for a fourth row.
- **Bifurcation diagram viewer fixes (stream bifviewer).** Colour-mode switches never blank the diagram and the Q/P/K buttons exist from the startup frame; the colour pass is cached on disk (197 s to seconds); the Bifurcations tab loads in two stages. The Constants legend moved out of the plot above the axis title. Shift zooms to a box, Ctrl auto-adheres to the flip/merge markers and switches Select point on while held. Select point and range submission use the sweep's own archive root (no more "Trajectory unavailable" or "no scheduler campaign registry"); switching it off clears the line and closes the pane. New Λ button: Lyapunov strip with a locked parameter axis and a back-fill of missing exponents.
- **Remote tool checkout travels in the bundle.** `queue bundle stage-tools` copies the `remote_ok` tools into `BIN/tool-repo`; a worker
  uses `--repo`, `DYNSYSLAB_TOOL_REPO`, then that folder; it is part of the build digest. New `tool:remote_probe` readiness check.
  New `tool:remote_pip_install`: installs exactly numpy 2.1.3 and scipy 1.14.1 (binary wheels, PyPI, `--user`) on a worker; no arguments,
  not a general pip tool.
- **New certificate tools**: analytic operations `spectral_entry`, `class_m_landing`, `criticality_ladder`, `certificate_cover`,
  `family_certificate`, `hr_constants` and `planar_box`, and crossed-form constants in the `horseshoe` query. `flip_cascade` takes
  `"multiplier_slope":true`.
- **Remote jobs of any kind (REMOTE_JOBS).** The coordinator and worker now also run generic jobs: any allowlisted `dynsyslab-cli`
  operation (`analytic`, `mathematics`, ...) or a `tools/jobs` spec marked `remote_ok` that the worker approves, with inputs by content
  hash, outputs hash-verified, idempotent by a hash of the work, resumable by lease, BelowNormal on the worker with the tree killed on
  timeout. `dynsyslab-cli queue rjob submit|status|fetch|cancel|capacity|ops`; `jobs.sh submit --remote | --remote-ok [--host H]`.
  Sweep chunks are unchanged. `docs/architecture/REMOTE_JOBS.md`.
- **Bifurcation curves, parameter atlas (ATLAS).** `bifurcation_curve` continues fold, flip and pitchfork
  curves in two parameters on the Taylor period map, with tips, and can emit or run `certify_flip_curves` sections.
  `parameter_atlas` is an adaptive quadtree attractor atlas with adaptive transients and Newton on close returns, extra starts
  only where attractors coexist, and mirror twins from the half-period map. The Viewer opens its result
  (`PARAMETER_ATLAS.md`). Job specs in `examples/native/experiments/pendulum-atlas/`.
  The Viewer draws categorical heat maps: nearest-cell classes, named and coloured per class on the colour bar.
- **Heteroclinic merges (MERGEFIX).** `heteroclinicTangency` (`core/HomoclinicTangency.hpp`) and `band_merges` with a merge
  `"source"` or `"tangency":"heteroclinic"|"both"` locate merge k exactly, as the first contact of W^u(P_k) with W^s(Q_(k−1)) on
  the level map; the homoclinic search finds it to O(b_k). `"contacts"` follows several folds and keeps the first contact.
  Docs no longer call planar merges homoclinic tangencies outright (`MAP_RENORMALIZATION.md`).
- **Taylor period map, orbit census and band merges (S1).** `TaylorPeriodMap` (order 16, about 40 steps per period, close to
  1e-14 against DOP853) is an `"integrator":"taylor"` option of `stroboscopic_map`. New queries `period_map_lyapunov`,
  `attractor_census`, `basin_uncertainty`, `periodic_orbit_census` and `window_order` (`ORBIT_CENSUS.md`). Band merges are
  found as homoclinic tangencies of the period-2^(k−1) saddle (merges k = 1..7), not by a statistical gap scan.
- **Cascade finder and crossover analysis (S2).** `flip_cascade` brackets flips on det(DP^p + I) and caps Newton steps;
  `map_cascade` takes Hénon with b < 0 and two new families; new queries `crossover_curve` and `cascade_corrections`
  (`CASCADE_ANALYSIS.md`). Duffing takes an optional cubic damping `damping_cubic`.
- **Cascades of autonomous flows (S3).** `poincare_cascade` finds flips, merges and the return-time drift of Rössler, Lorenz and
  Chua on a hyperplane section, with switching planes for piecewise-linear fields (`POINCARE_CASCADES.md`, library
  `dynsyslab_poincare`).
- **Analytic stages and small ports (S6).** Experiment stages of kind `analytic`, result `table` stages and
  `${id.result.PATH}` splicing; `koopman_spectral` band counts, loop `minimum_phase` and `plant_fit`, `domain_field`
  `conformal_distortion` and the `history_linearity` post-processing method.
- **Transfer operators (S7).** `transfer_operator` computes spectra, essential radii and Ruelle–Pollicott resonances on a chosen
  function space (BV, analytic, C^k, L2, Sobolev, anisotropic), with cycle expansions and a Viewer page
  (`TRANSFER_OPERATORS.md`, library `dynsyslab_transfer`).
- **Consolidation (S8).** The numerics DLL, at 65528 of 65535 exports, is split into `dynsyslab_numerics_core`,
  `dynsyslab_linear_systems`, `dynsyslab_cascade` and `dynsyslab_gallery` (`dynsyslab_numerics` names the first two).
  A system's built-in knowledge is built on first use, once and thread-safely. `flip_cascade` takes `"integrator":"taylor"`, and the Taylor map is
  checked against DOP853 on Duffing with cubic damping. A sweep option gives chaotic orbits the long-time exponent.

## 0.14.0 — 2026-12-16

- **Teaching gallery.** Teaching figures are made in the core (`core/TeachingGallery.hpp`, query `teaching_entry`) as ordinary
  Viewer documents with text panels, and are listed in the Viewer's tree under **Teaching gallery**. The text panel is part of
  the shared UI library.
- **A bifurcation diagram predicted from its first flips.** `predict_bifurcation` (`core/BifurcationPrediction.hpp`) predicts the
  diagram from two to six computed flips, with the logistic map as template; sweep bifurcation plots read `sweep-prediction.json`.
  `flip_cascade` now returns each flip's cycle.
- **The Josephson junction.** The catalogue pendulum takes an optional constant torque `bias_torque_n_m` (the RCSJ model). It is
  recorded only when set, so existing parameter sets and fingerprints are unchanged; known spectra require zero bias.
  `flip_cascade` follows any system parameter (`parameter`, `parameter_range`) instead of the drive amplitude, and
  `certify_flips` and the `forced_orbit` certificate carry the bias.
- **Planar renormalization with explicit constants (Chapter Q).** Jacobian squaring and coupling bounds for Hénon-like
  renormalization on an explicit ball, and hypothesis H1 certified by a cone certificate for maps that need not be even
  (`CertifiedCone.cpp`, double-double ball arithmetic). The universality report adds the planar theorems, the CLPY route and
  homoclinic cascades; Taylor's parameters (β = 0.75) are certified.
- **`stroboscopic_map`** returns the N-th power of the period map, and its derivative when asked, at a batch of points in one
  call, on several threads (`dynsyslab.stroboscopic-map/v1`, also `dynsyslab_client.bifurcations.stroboscopic_map`).
- **One-dimensional maps and their ergodic theory.** Twelve map families with exact densities, Lyapunov exponents and entropies,
  in the core, as analytic queries (`interval_map_orbit`, `interval_map_diagram`, `invariant_density`), in the Viewer and in the
  Solver's system library under Discrete-time maps.
- **Ergodic partitions.** `ergodic_partition` and the sweep_labels step compute time averages of a Fourier dictionary and group
  orbits into ergodic components; the sweep composite has a sixth colour mode, **ergodic**. `sweep labels --threads N` labels
  chunks in parallel.
- **Solver: Estimator tab.** KLQE on the echo from the Solver, with the K-ROM's eigenvalues, the observer poles and an Estimate tab
  that draws the estimate over the truth. **Use in estimation** on the Koopman spectrum tab fits the readouts and hands the K-ROM
  to the estimator. CLI: `estimator-defaults`.
- **Solver: the system library is read from disk.** Articles, references and sections are data under `resources/system-library`,
  re-read when a file changes, so editing an article needs no rebuild.
- **Viewer fixes.** Labels draw square roots, bars, sized delimiters, the Weierstrass ℘, double dots and lim. The spectrum plot
  fills its card with the legend below, and a system's `eigenfunction_domain` sets the default eigenfunction plane. Coloured
  point clouds are no longer joined by lines, and a small dot marker draws dense diagrams.
- **Fixed: unary minus.** The expression parser read `-x^2` as `(-x)^2` and `exp(-x^2)` as `exp(x^2)`; unary minus now binds
  looser than `^`. Catalogue systems were unaffected.
- **Fixed: certificate audit.** The angular mode of `cascade_certificate` refuses forces that are not 2π-periodic, a sink is
  accepted only when no rotating orbit can share its box, and the binomial supremum and column ratios are rounded the safe way.
  The certified eigenpair bounds the high-mode shift in Z1.
- **Other universality classes and the Lyapunov constant.** The analytic query `class_manifold` (`core/RenormalizationClasses.hpp`)
  computes the unstable manifold of the period n-tupling operator at a critical point of degree z (quartic doubling, quadratic
  tripling). It lists the universal event positions on it and returns the map at any point (`at`). From the full-chaos map on
  it, the Lyapunov constant is Λ* = 0.68666551776. Critical degree 6 to 16 (doubling) and quartic tripling use a Chebyshev
  collocation in |x|^z (`classManifoldCollocation`). Higher criticality, wild attractors, and what can and cannot be predicted:
  `KOOPMAN_UNIVERSALITY.md` section 2f and `GRAND_CHALLENGE.md`. `mathlint.py` now flags control characters left by non-raw strings.
- **Certified universal constants of the cascade.** The analytic query `certified_jets` (`core/CertifiedJets.hpp`) is a
  computer-assisted proof in double-double interval arithmetic. It proves the Feigenbaum fixed point, encloses δ, α and the leading
  scaling field to 21–26 digits, proves nonresonance and the unstable manifold, proves each event surface transversal to it, and
  encloses the event positions (to 1e-10) and the first-order amplitude ratios, among them 2.951 ± 0.004. Section 2e of
  `KOOPMAN_UNIVERSALITY.md`. Proofs of the remaining [K] conjectures, some corrected, with Lean checks: `CONJECTURES_PROVED.md`.
- **Math that renders.** `tools/maintenance/mathlint.py` checks LaTeX in Markdown against the rules of the Claude app's
  renderer and fixes the mechanical cases; `docs/WRITING_MATH.md` states the rules and keeps a log of failures. The
  reports and architecture notes were fixed with it.
- **Every universal constant of the period-doubling cascade from one computation.** The analytic query `universal_jets` computes
  the slow–unstable manifold of renormalization by the parametrization method and the jets of each event surface on it. From them come
  the positions, the amplitude ratios (2.951…), the second-order constants, and the new cross and third-order constants, gauge fixed on
  the flips. Theory, classification theorem and a prediction test: `docs/reports/koopman-renormalization-2026-12/KOOPMAN_UNIVERSALITY.md`,
  review: `KOOPMAN_THEORY_REVIEW.md`.
- **Viewer: a solve has the Solver's tree.** Under **Live Solves** a job shows its systems, clusters and trajectories, and the plots
  overlay every trajectory of the one selected. The plots are at the top of the page and what sets them below; the Viewer's buttons
  share the row of the tabs; **Observables** is there for solves too.
- **Solver: batches are tabs** above the data tree, with **Batch+**; the level is gone from the tree. Plan, Run and Cancel are at the left.
- **Solver: a tray beside the initial conditions** previews them as they are drawn, and shows the system's bifurcation diagram, which opens
  in the Viewer. Sweeps of other archives can be listed (`docs/PARAMETER_SWEEPS.md`).
- **One set of mouse rules for all plots**: Ctrl, Alt or both with the wheel scale one axis; Shift with the wheel, or a drag with a
  key held, sizes, stretches and turns a target. Shift + wheel (it was Ctrl + wheel) now spreads selected initial conditions. The buttons
  on three-dimensional plots are gone. See `docs/architecture/PLOT_GESTURES.md`.
- **Plots for curves that share no range**: an ordinate on each side (`y_axes`), or a plot for each region under one legend (`regions`),
  used for targets in time and for poles along a target.
- **Bifurcation diagram: the cascade's constants.** A button marks flips and band merges and writes δ, α and the merge ratio where they occur, with
  deeper levels appearing on zooming in (`docs/architecture/SWEEP_COLOURING.md`).
- **`cascade_certificate`** proves flips of every period 2^m between two drive amplitudes of the driven pendulum, with interval
  arithmetic (`docs/architecture/CASCADE_CERTIFICATE.md`).
- **`cascade_certificate` has a horseshoe route** (flips of least period q·2^m from the creation of a horseshoe in a few small patches),
  Duffing and Josephson forces, angles taken modulo 2π, and sharper cones and derivatives. Proved with it: infinite cascades of the
  pendulum at damping 1.5, and further results listed in `docs/reports/koopman-renormalization-2026-12/THEORY.md`.
- **`renormalization_spectrum`** gives the eigenvalues of period-doubling and period-tripling renormalization for quadratic and quartic
  turning points, sorted into the parameter rate, corrections to scaling and changes of coordinates (`docs/architecture/MAP_RENORMALIZATION.md`).
- **Fixed:** the validated integrator could fail to enclose a step of a polynomial force: one component kept growing while the other was
  still being widened.
- **`universal_amplitudes`** computes the universal amplitude ratios of the cascade from the renormalization operator alone
  (`docs/architecture/MAP_RENORMALIZATION.md`).
- **Fixed:** `DynSysLabViewerCli render` drew its picture and then crashed while closing.
- **Koopman, Controller and Stability tabs**: the plots are above what sets them.
- **Fixed:** a plot zoomed to part of a logarithmic axis could lose its vertical range.

- **A KLQR gain for moving targets.** `moving_target` (Control page: **Gain for the moving target**) solves the Riccati equation along the
  target with its time derivative. It helps with targets that move about as fast as the mode, above all where the twist is not
  removed. See `docs/architecture/MOVING_TARGET_GAIN.md`.
- **Stability tab: the rate along the moving target.** For every law the tab says whether small errors decay along the target, and how fast,
  before the margins of the loops frozen in time. `controller_loops` reports it as `moving_loop`.
- **`controller_floquet` with a continuous law** integrates the loop with steps as short as it needs, instead of a fixed 0.001 clock.
- **Solver: B_psi from controlled runs.** A Koopman law's Control page has the tab **Input map**: it lists the controlled runs whose
  parameters are the K-ROM's, says why each other run is left out, fits a constant or bilinear map to the ticked ones and gives
  it to the controller. CLI: `input-map-datasets`. `input_map` now also refuses runs of another plant for causal-history K-ROMs.
- **Fixed: `certificate_period`** of `tracking_prediction` was documented and refused. A target on which the coordinate folds
  between two sampled times is now refused instead of getting wrong multipliers.
- **Solver: clusters drawn with the mouse.** **+ Cluster** now draws one: choose a line, circle, ellipse or star and a uniform,
  Gaussian, exponential or triangular law, click the centre, size the shape, then set the law while the plot stands up to show its
  density. Jobs have the initial-condition mode `curve` and clusters of different sizes (`cluster_sizes`). See
  `docs/architecture/CLUSTER_DRAWING.md`.
- **A certificate for the twist-removed law.** `tracking_prediction` now checks KLQR with `twist`, or without a fixed loop rate, by
  linearising the loop along the target, and gives its Floquet multipliers when the target is periodic.
- **Fixed: dragging the whole target with the mouse** in the Target tab drew the move and then dropped it.
- **Solver: target workspace.** The target, the points the runs start from, its course in time and its spectrum are shown together.
  Drag the target to move it, Ctrl-wheel to size it, Ctrl+Alt-drag to turn it. A target can start gently in more ways (from
  its own centre, later, with a cosine or linear shape), and the limit of the input can open gradually (`control_limit_ramp`).
- **Solver: the K-ROM stands in the Controller tab**, with its eigenvalues as a plot that does not respond to the mouse (plot
  setting `interaction`: `none` or `view`).
- **Solver: a numerical method per system.** It moved into the System page, and the initial-condition plots show the target.
- **Control of several trajectories runs in parallel.** LQR, SDRE, MPC, PID and the Koopman laws solve the trajectories of a
  system on several threads, with the results of the one-by-one solve. An open-loop input is archived and drawn as one signal.
- **Stability plots along a moving target open as surfaces**, without the jumps of 360° between curves.
- **Viewer: everything opens on Data overview**, which shows the states. An archived observable, such as an echo, shows the run
  it came from, and its Observables tab works.
- **Solver: Stability tab.** The Control page shows the gain, phase and delay margins of the loop being set up, with its Bode,
  Nyquist, pole and sensitivity plots, at a fixed point or along a moving target. No run is needed, and every feedback law has
  it: `controller_loops` now takes PID, LQR, SDRE and MPC, and a system without a source archive.
- **Solver: target editor.** The target is drawn in phase space while it is set up as a fixed point, any number of sine waves, a
  formula in t, an archived trajectory or a named target, each with an optional smooth start. The tab says how large an input the
  target takes and whether the system can follow it.
- **Eigenvalues in conjugate pairs.** Selecting a complex eigenvalue selects its conjugate, in spectrum plots, in the extraction
  form and in every rule of `krom_extract`. One eigenfunction plot stands for the pair. A K-ROM of several pairs no longer starts
  its controller with twist removal, which is a law for one pair.
- **Q after this change.** A K-ROM extracted from one complex eigenvalue used to hold it alone and now holds the pair. A single
  number `Q` counts once per stored eigenfunction, so it weighs such a K-ROM twice as much as before. To reproduce an old
  design use `Q/2`, or `[q, q]`, which is the same for both. Designs on whole pairs are unchanged. The case-study jobs that
  selected one eigenvalue now say `[5000, 5000]`.
- **Whole pairs everywhere.** `selected_modes` of a controller, an estimator, `control_regression` or a linear analysis adds the
  conjugate, as do SINDy's `modes` and `eigenvalues`. `history_koopman` and `echo_history_koopman` publish the pair they find.
  `krom_control_search` ranks pairs, so its `maximum_mode_count` counts a pair once.
- **Readouts of a lone complex eigenfunction.** A K-ROM from an older archive that holds one of a pair was fitted with half of
  each reconstruction. The fit now takes both parts. Refit such reconstructions with `observable_reconstruction`.
- **Feedforward from data alone.** `feedforward` of `klqr` and `kpid` also takes a target in the K-ROM's measured or history
  coordinates, with a fitted input map. It needs no equations of motion.
- **Solver: LQR** linearises at the fixed point it should hold, which can be set, instead of the origin.
- **Local data only.** The archive trees leave out data kept on other computers unless **Local data only** is cleared, so the
  Post-processor and the Viewer open quickly with a large remote archive. Remote places are listed below the tree, where
  **Add remote storage…** registers another; `dynsyslab-cli storage remote` lists them too.
- **A squarer workspace.** Tabs alternate between along the top and down the side from one level to the next; the side panes
  run the full height, the review pane starts folded away, parameters sit below the initial conditions, and progress is
  part of the bottom panel. Plan, Run and Cancel are icons with tooltips, and dropdowns are plain text with a small arrow.
- **No more flicker** when changing tabs or opening the system library.
- **System library.** It opens straight on the categories. The description of a chosen system opens below the browser, with
  its equations and text in one scrolling panel; drag the divider to resize it, click it or press Esc to fold the panel.
  Double-click a system, or press Enter, to take it.
- **System descriptions for scientists.** Each of the 38 systems now has its state-space equations, derivation and
  assumptions, dimensionless groups with their meaning, dynamics and known spectrum, and a list of references with links.
- **One application.** Solver, Post-processor, Viewer and Assistant are tabs of `DynSysLab.exe`; nothing opens in a second
  program or window.
- **Solver: system tabs and adding nodes.** Each open system has a tab with its name, and **System+** opens the library. The
  library groups systems by type, with sub-categories for the large groups. **+ Batch**, **+ Cluster** and **+ Trajectory**
  build the job; Delete and the tree's right-click menu remove nodes. The data tree folds away as it does in the Viewer.
- **A menu and settings on every plot.** Right-click a plot to copy or save it, switch its grid, legend, scale or colours, or
  open **Plot settings**, which holds everything about its look, down to each curve's colour and width. Settings can be kept
  for every plot of the same kind. `DynSysLabViewerCli plot-settings` lists them and `render --set` takes them.
- **Solver: compact settings.** Solver and controller settings read as "name = value" and turn into a text box or a list when
  clicked. Plan and Run stand above each other at the right. The library shows sub-categories as groups inside one
  category, the data tree stays empty until a system is chosen, and the review pane folds away like the data tree.
- **Solver: Controller, Target and K-ROM tabs.** The Control page shows the target over the run, and the chosen K-ROM's
  spectrum and properties. Controllers and targets start from the values of earlier runs, the same in the Solver, the Viewer
  and `dynsyslab_cli control-defaults`. A controller that follows a target may have a control limit under every law but LQR.
- **Spectrum and eigenfunction plots.** Spectra are always square, with exact eigenvalues as stars and fitted ones as
  crosses. A pseudospectrum can be switched on where one is known, including the exact one of a system's known spectrum.
  Eigenfunctions show their angle in a cyclic colour map with contours of their size; the earlier displays remain.
- **Large archives no longer freeze the window.** The archive tree of the Post-processor and the Viewer fills a group when
  it is opened and shows a group of more than 500 rows in pages. With 58,000 archived objects each tab took about a minute
  to open, and the program minutes to close.
- **Solver: move groups of initial conditions.** On the square board, Ctrl-drag moves every point of the selected system,
  cluster or trajectory, Ctrl-wheel spreads or gathers them about their centre, Ctrl+Alt-drag rotates them, and
  Ctrl+Alt+Shift-drag (or a middle-button drag) rotates and scales. Ctrl-double-click selects the whole cluster.
- **Solver: Koopman spectrum tab.** A system whose eigenfunctions are in the catalogue has a tab with the Viewer's
  eigenvalue workspace: the known eigenpairs at the current parameters, their lattice to an editable order (4 at first)
  and the eigenfunctions of the selected eigenvalues. **Extract K-ROM** saves the chosen eigenvalues as a K-ROM;
  **Use in control** also loads it into a Koopman controller and opens the Control page, adding a controller if needed.
- **Solver: Koopman controller settings.** The Control page shows every setting of the Koopman law, including integral
  action, the PID correction and the K-ROM's coordinates. The last tab reads **Control+** until a controller is added.
- **Faster Koopman control.** Eigenfunctions and their gradients are evaluated in one vectorized pass, formulas are
  compiled, and each gain starts from the last one. Results agree with earlier ones to rounding; a T=25 RPE tracking run takes under 1 s instead of 40-55 s.
- **Faster solves.** The trajectories of an ensemble run on several threads, with the results of the serial solve.
- **Automatic integrator.** `solver.method` `automatic`, now the default in the Solver and in jobs, takes BDF for a
  Koopman controller evaluated in the right-hand side and RK45 otherwise.
- **Viewer: simpler plots.** Plots fill their panel: the text beneath them is gone, and so are **Move plots** and **Pan
  curves** (drag a plot to pan it, its title or border to move it). Eigenvalue controls sit over the eigenvalue plot and
  eigenfunction controls over theirs. An eigenvalue fills red under the pointer and stays red when selected. Spectra open in
  discrete time, with a step of 0.01 when the source has none. **Magnitude/phase** now shows magnitude and phase, and
  eigenfunction fields are computed once and kept.
- **Fixed: edited parameters and the spectrum tab.** The Koopman spectrum tab could ignore edited system parameters.
- **Solver: plots are the Viewer's.** The initial-condition board and the planned input are drawn by Viewer components. The
  board shows a hand over a point, and cancelling a dialog no longer flashes the window.
- **Mathematics is typeset.** The system library's equations, parameter symbols, units, powers of ten and axis labels are
  set as TeX, with fractions, accents and proper sub- and superscripts.
- **Sweep priorities take effect.** Prioritizing a job card changes the sweep's place in the queue and on the board, and
  chunks left waiting by a stopped coordinator can be resumed.

- **Band merges and crises.** The analytic query `band_merges` locates band merges of driven oscillators, half-period maps
  and the Hénon map as homoclinic tangencies, and predicts merges from the period-doubling parameters alone.
  It reads a `flip_cascade` report directly, and `sweep clock` reads its report, so flips, merges and the accumulation
  point reach the Viewer's stripes without hand-copied numbers. `dynsyslab_client.bifurcations` calls the bifurcation
  queries from Python. See `docs/architecture/MAP_RENORMALIZATION.md`.
- **Viewer: bifurcation diagrams refine many times a second.** A new view of a diagram with 400 million points appears
  at full resolution within tens of milliseconds and is usually complete in under a second, where dense regions used to
  stay blocky for up to a minute. Frames estimate each pixel column from a growing sample of its orbits; samples are
  kept in compact memory-mapped columns instead of spatial index files; Reset and Back are immediate; painting is
  several times faster. Design, audit and measurements: `docs/architecture/SWEEP_DISPLAY.md`.

## 0.13.0 — 2026-12-11

- **Bifurcation sheets.** Browse fixed damping and frequency sheets in the
  2D Viewer. The job board follows the selected sheet and clears stale
  attempts once the archive contains every point.
- **Shadow curves.** Compute Myrberg and negative-sine periodic points and
  critical-image curves. The reproduction of Ross, Odell, and Cremer
  includes numerical landmarks and a refined driven-pendulum overlay.
- **Resolvent plots.** Inspect exact normal lattice restrictions in Viewer
  with selectable eigenvalues, color scales, detail ranges, and cameras.
- **Logistic-map tutorial.** Compute a bifurcation diagram, identify the
  first period doublings, and export the result from Viewer.

- **Central bifurcation archive.** Each dynamical system can hold indexed diagrams and verified
  original chunk bytes in its own SQLite file, with a small catalog for lookup. Different fixed
  parameter values identify separate diagrams. Native readers can open packed chunks by their
  original path, and the archive can append published chunks while workers run.

- **Viewer: bounded, asynchronous bifurcation rendering.** Large sweep plots use a disk-backed
  spatial hierarchy and bounded data/raster caches. Zoom and pan immediately transform the last
  image while one cancellable worker refines the newest viewport. Heartbeats reuse existing
  geometry; new chunks preserve the user's view and colour mode. Deep zoom queries original
  double-precision samples. SVG/HTML exports select samples at the output resolution.
  Reopening a composite paints its saved overview while updating detail. New wrapped sweeps
  can render the fit before indexing every sample. Colour modes share one projection and switch
  layers on the next paint. Reset restores the overview, and the job board opens during
  indexing with content-sized cards that can be dragged horizontally.
  See `docs/architecture/SWEEP_COLOURING.md` ("Large live diagrams").
- **Remote sweeps: keep lease recovery independent of summary generation.** A heartbeat no
  longer waits for input preparation or the full sweep summary, and recovery checks that the
  attempt and heartbeat timestamp are still current before requeueing a lease.
- **Machine safeguards for compute**: every `dynsyslab-cli` process runs at BelowNormal priority with a watchdog that
  lowers any raise above Normal; `--compute-priority idle|below_normal|normal` (higher is refused). `queue serve`,
  `sweep serve` and `queue worker` default to half the logical cores and are capped at cores minus two
  (`workflow/ComputeGuard.hpp`; SCHEDULER.md "Machine safeguards"). Follows a High-priority sweep that froze a laptop.
- **Remote workers: another computer computes sweep chunks for this one.**
  - `queue coordinator --listen ADDRESS:PORT --token-file FILE` serves the archive root's sweep chunks over HTTP/1.1 (also `--coordinator-listen` on `queue serve` and `sweep serve`); `queue worker --coordinator HOST:PORT --token-file FILE --workers N --scratch DIR` leases, computes, heartbeats and uploads, reconnecting with backoff.
  - Results publish through the local publication path, so status files, the point store, `campaign validate` and the Viewer see ordinary chunks; `workers[].host` names the remote computer, and each archive records the computing host and CPU in its run provenance.
  - Leases use the job store's own claim rules; silent remote leases are requeued after 120 s, and a stopped worker gives its leases back unspent.
  - A shared token file (`queue token new`), a build check that refuses any other build, a bootstrap bundle of the coordinator's bin folder (`queue bundle create|verify|script`), status and stop commands for both ends, and `queue hosts` / `queue host drain|revoke|allow`.
  - C++ API `dynsyslab/workflow/Remote.hpp`, library `dynsyslab_remote`. Runbook: `docs/architecture/REMOTE_WORKERS.md`.
- **Queue workers compute without waiting on the store**: a monitor thread per running job polls the
  store, the clock and cancellation and writes progress, so the check at every right-hand-side evaluation
  is one atomic load. On a driven-pendulum sweep this cut CPU per orbit by 10-20% (1 and 4 workers). Sweep
  status refreshes read no manifests. One 4-worker server matched four separate single-worker servers:
  no in-process contention at 4 workers. See `docs/architecture/SCHEDULER.md` ("Workers").
- **Viewer: sweep job board, two-level strips, failure states, remote hosts.**
  - The job board moved out of the plot into the toolbar band beside the plot controls: folded, a summary and a hosts line; open, a grid with one cell per running sweep (overall %, ETA, chunks, workers; the current chunk's range, %, ETA and remote host). A click folds or opens it.
  - Each running sweep's planned range is a faint grey strip until it finishes; the chunk running now is green with its live % at the top of the plot, and moves on as chunks publish.
  - A stalled (stale heartbeat), crashed (process gone, requeued) or retried chunk turns red with its status (`stalled 6 min`, `crashed – requeued`, `retry 2/3`, `remote stalled 3 min`), on the strip and the board. Remote workers carry a host tag; status files now also give each worker's `retry_limit`.
  - `DynSysLabViewerCli sweep-board status.json [--all]` prints the board as JSON (`dynsyslab.viewer.sweep-board/v1`).
  - The selection label above a sweep plot is gone; it no longer leaves overlapping names or a black bar.
  - Launch flags, the `--sweep-mode` grammar, renders per mode and the status fields read are in `docs/architecture/SWEEP_COLOURING.md`.

- **Viewer: mixed-radix address, compact keys, running-job strips, smoother tree splitter.**
  - The address colour mode uses each orbit's odometer radices (2·2·2, 3·2·2, 5, ...). The radices are derived along continuation in the core and stored in the label sidecars as an additive field, with `sweep labels` adding them to older sidecars once. The first digit picks the hue and later digits the lightness.
  - Single-piece orbits are drawn pale; unlabelled orbits use a distinct slate. Band count 1 is a mid-tone.
  - Every mode has a one- or two-line key in the bar instead of a long legend.
  - Translucent strips mark the parameter ranges running chunk jobs compute, read from status files, with a run indicator (%, ETA, chunks, workers; expandable per job).
  - Ctrl+wheel zooms the parameter only.
  - The file-tree splitter no longer redraws the plot on every mouse move: it stretches the last frame while dragging and draws once on release. It no longer jumps by the inspector's width, goes down to 48 px, has a pull-tab that shelves the tree, and remembers width and state.
  - See `docs/architecture/SWEEP_COLOURING.md`.

- **One deterministic scheduler for sweeps and campaigns**: a campaign's id is the content hash of its
  normalized spec, so submitting the same sweep again returns it (resumed if stopped or failed) instead of
  a duplicate, and registration is one transaction. Chunk jobs reference their stored plan instead of
  embedding it. One `queue serve` per archive root (lock with liveness; `--detach` starts one only if none
  is alive); claims read an index only, with priorities, fair share across campaigns and retry backoff.
  New commands, each with JSON output and `--help`: `queue top|scheduler|migrate|expand|benchmark`,
  `campaign|sweep cancel|pause|resume|priority`, `campaign dedupe|identity|jobs`. `queue migrate` upgrades
  an existing store in place. See `docs/architecture/SCHEDULER.md` (runbook).
- **Flip curves proved over damping intervals**: `core/CertifiedFlipCurves.hpp` proves γ_k(β) of the driven pendulum one damping box at a time. Each box proves the orbit's existence, a transversal crossing of −1 with its direction, and minimal period. The normal-form coefficient is proved at each box's centre. The method is multiple shooting with order-3 interval jets (`core/OscillatorJets.hpp`) and a Krawczyk test in affine form in the damping. `core/HillFlip.hpp` proves the first flip by harmonic balance and Hill's method with a radii-polynomial bound. Query operations `certify_flip_curves` and `certify_hill_flip`. See `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
- **Sweep colour modes from stored orbit labels**: the Viewer's sweep plot draws every source at once.
  - Radio buttons choose the colouring: sweep (provenance), dyadic address (n mod 2^k aligned along continuation), band count, slowest resonance (leading Floquet multiplier, or Lyapunov exponent for chaotic orbits) or attractor identity (rotation family, mirror twins).
  - Independent toggles add Psi-clock stripes between flips and merges and a log axis about the accumulation point. The legend explains only the selected mode.
  - The labels are computed in the core (`core/OrbitLabels.hpp`, `core/SweepOrbitLabels.hpp`) and stored in write-once sidecars beside the point store. Nothing is re-swept.
  - New commands: `sweep labels` labels published chunks now, and with `--submit` as low-priority queue jobs that follow running sweeps; `sweep clock` stores the flip and merge parameters; `--sweep-mode bands` opens the Viewer in a mode.
  - `sweep index-archives` now replaces its label's members, so check and test runs can be dropped.
  - See `docs/architecture/SWEEP_COLOURING.md`.

- **Topological horseshoes proved by covering relations**: `core/CoveringRelations.hpp` checks covering relations of
  planar h-sets (Zgliczyński–Gidea 2004) on interval enclosures of a map, by enclosing only the edges, and turns a graph of
  them into an entropy lower bound (Collatz–Wielandt bounds on the transition matrix). Validated maps: Hénon, and the
  driven pendulum's period map, whose damping β is now an interval like the amplitude, so one proof covers a (γ, β) box.
  `core/HorseshoeSearch.hpp` finds candidate h-sets from the unstable manifold of a saddle and a one-dimensional model.
  Query operation `horseshoe` (search, given h-sets, or tiling of parameter boxes). See
  `docs/architecture/COVERING_RELATIONS.md`.
- **Renormalization profiles of a period map**: `core/FeigenbaumFixedPoint.hpp` computes the Feigenbaum fixed point, delta
  and the renormalization spectrum (with and without symmetry); `core/ForcedRenormalization.hpp` builds the 1D profile of
  the m-th renormalization along the unstable manifold of a period-2^m saddle and its distance from the fixed point.
  Compiled gates: analytic query operations `feigenbaum_fixed_point` and `renormalization_profile`. See
  `docs/architecture/RENORMALIZATION_PROFILES.md`.
- **Ensemble transport by the period map, with optional noise**: `core/StroboscopicEnsemble.hpp` pushes a weighted
  ensemble (a quadrature of a density) through the stroboscopic map of a driven system, optionally with additive white
  noise, and records means of monomials and side-of-manifold signs per period: transfer-operator correlations whose decay
  rates are Ruelle-Pollicott resonances. Compiled gate: analytic query operation `ensemble_relaxation`. See
  `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
- **Periodic orbits of any stability and window cascades**: `core/ForcedOrbitShooting.hpp` finds sinks, saddles and sources
  of a driven system by multiple shooting, with accurate multipliers, stability type, the GORY crisis exponent of a planar
  saddle, seed search and amplitude continuation; `core/CertifiedSaddle.hpp` proves a pendulum saddle and encloses its
  multipliers and exponent over an amplitude interval. Compiled gate: analytic query operation `forced_orbit`; `cycle_fields`
  now returns non-attracting cycles without fields. `flip_cascade` takes `start_period` (window cascades), searches
  downward when the range is reversed, can use multiple shooting, and keeps the levels found with a `stop` reason when a
  deeper level fails. See `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
- **Every sweep of a problem in one diagram, live**: `sweep index` records sweeps published before the
  point store or in another archive root, and `sweep index-archives` records single long runs. Both
  are referenced, never copied. The composite view matches groups by problem (system without its
  swept values, axes, section), reloads when any sweep of the root reports progress, and keeps zoom,
  Back and hidden series. A sweep given at startup opens before the archive catalogue loads.
- **Concurrent sweeps no longer fail with "database is locked"**: the job store, campaign registry and
  sweep point index wait up to 10 minutes for SQLite's write lock instead of 5 s, and the point index
  prepares its insert statements once per batch. Several sweep servers and submissions can share one
  archive root. See `docs/architecture/JOB_QUEUE.md`.
- **Viewer sweep plot like the HTML explorer**: sweep bifurcation figures are drawn by a dedicated
  pixel renderer (`SweepPlot`) with explorer colours, blending and nice ticks. Gestures: wheel zoom at
  the cursor, Shift/Alt+wheel on one axis, drag pan, Ctrl+drag or Box zoom, Zoom γ only, Back
  (Backspace), Reset or double-click. Series check boxes, a cursor readout with the number of points
  in view, MathText labels (`SweepLabels.hpp`). A live refresh keeps view, history and hidden series. New default view
  `sweep_composite` overlays every sweep of the same problem, coloured and named by sweep. See
  `docs/PARAMETER_SWEEPS.md`.
- **Computer-assisted proofs of period doublings**: `numerics/Interval.hpp` (outward-rounded intervals),
  `core/ValidatedOscillator.hpp` (validated Taylor-Lohner enclosure of the driven pendulum's period map and its
  derivative) and `core/CertifiedFlips.hpp` (Krawczyk proofs of periodic orbits and flips). Compiled gate: analytic
  query operation `certify_flips`. See `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
  Seeds refined on the validated map, the Liouville determinant, amplitude-sensitivity enclosures and boxes that move
  along the branch (`certifyOrbitOverRange`), and proved continuation of a branch across a window (`certifyBranch`,
  `certify_windows`).
- **Basin fields of a forced cycle**: `forcedCycleField` (`core/ForcedPeriodicOrbits.hpp`) gives the cyclic index and
  the slow principal eigenfunction of an attracting period-p cycle on a grid of starts. Compiled gate: analytic query
  operation `cycle_fields`. See `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
- **Periodic orbits and flip cascades of driven systems**: `core/ForcedPeriodicOrbits.hpp` gives the stroboscopic map with
  its monodromy, Newton for period-p orbits with Floquet multipliers, and `flipCascade`, which locates successive
  period-doubling amplitudes. Compiled gate: analytic query operation `flip_cascade`. See
  `docs/architecture/FORCED_PERIODIC_ORBITS.md`.
- **Completeness of catalogue spectra**: regions and lattices carry `completeness` (proved or open, with the theorem and its
  domain); regions with `orders` give the C^k eigenvalue half-planes Re μ < k λ_slow (pendulum, Duffing, RPE, double and
  spring-coupled pendulums); Morse, Pöschl–Teller and Kepler gain their escaping-orbit regions. See
  `docs/architecture/EIGENFUNCTION_OBJECTS.md`.
- **`sensor_feedthrough` for KLQR without an estimator**: state-coordinate and causal-history laws can read a raw sensor
  y = h(x) + d u_prev s(x) (for example a measured echo that contains the drive). See
  `docs/architecture/KOOPMAN_OUTPUT_FEEDBACK.md`.
- **`domain_field` `continued` without a catalogue entry**: `{"continued": {"equilibrium": [...], "mode": 0}}` computes the
  Poincaré series of a linear mode from the system's equations at the equilibrium and continues it along the flow, so any
  system whose equations are expressions (Lorenz, Rössler) gets its exact principal eigenfunction on a grid. Also for
  `complexified`. See `docs/architecture/DOMAIN_FIELDS.md`.
- **`controller_floquet`**: the monodromy matrix of a Koopman controller's linearization along a periodic target (multipliers,
  exponents, spectral radius, peak growth over the period), for state laws and causal-history laws; `historyStepMatrix` and
  `zeroOrderHoldStep` shared with `tracking_prediction`. See `docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md`.
- **Classical loop analysis of a given controller** (`core/LoopAnalysis.hpp`, method `loop_analysis`): static,
  state-space, transfer-function and delay-line controllers with input delay; margins including delay margin,
  the gang of four, open and closed-loop poles and zeros, Nyquist counts and root locus; Viewer views
  `gang_of_four`, `root_locus` and `step_response`. Controllers include PID (with Ziegler-Nichols tuning),
  zero-pole (lead, lag), pole placement, LQR and LQG, with step responses. Walkthrough jobs:
  `examples/native/case-studies/classical-servo`. Margins now also count a negative-real-axis crossing at zero frequency.
  See `docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md`.
- **`controller_loops`**: freezes a Koopman control run's law and plant at chosen times along the target and hands the loop to
  `loop_analysis` (state laws as a gain row, history laws as a delay line, zero-order hold as half a sample of delay). See
  `docs/architecture/LINEAR_SYSTEMS_TOOLKIT.md`.
- **Lifting over folded coordinates** (`domain_field` operation `lift`): draws a function on the surface a coordinate map
  makes of the state plane, with a fold map and mesh tests of overlap and self-crossing. History maps take any scalar
  observable and chosen H-SVD latent coordinates; `resources/latent-lift/latent-lift.job.json` runs the chain. See
  `docs/architecture/DOMAIN_FIELDS.md`.
- **Riemann surfaces** (`core/RiemannSurface.hpp`, job kind `riemann_surface`): surfaces of inverse maps with pulled-back
  functions, path lifting, monodromy and dessins; Viewer draws them. See `docs/architecture/RIEMANN_SURFACES.md`.
- **Unattended parameter sweeps (bifurcation diagrams):**
  - a solve job with `campaign.sweep` samples each grid point stroboscopically or on a Poincaré section
    after a transient, optionally continued from the previous point;
  - `dynsyslab-cli sweep submit spec.json --detach` queues the chunks and starts a detached server;
    `sweep status`, `sweep serve`, `sweep run` and `sweep list` complete the set, and the MCP server adds
    `submit_sweep` and `sweep_status`;
  - each chunk publishes one immutable archive under `sweeps/<id>/chunks/`, and `status.json`
    (`dynsyslab.sweep-status/v1`) is rewritten atomically with progress, ETA, worker liveness and the
    result files;
  - `queue serve` requeues jobs whose worker process died, and `campaign repair` keeps continuation order;
  - the Viewer opens a sweep with `--sweep ID|status.json` and redraws the diagram as chunks arrive
    (`--sweep-poll-seconds`, default 5);
  - campaign axes accept `system.driver.*` paths and an optional `scale` and `label`;
  - example: `examples/native/pendulum-cascade-sweep.json`; guide: `docs/PARAMETER_SWEEPS.md`;
  - several starts per point (`initial_conditions.count` > 1, or `mode: "grid"` over a box), each
    tagged with its start index in the chunk archives (`dynsyslab.sweep-chunk/v2`) and continued on
    its own; the Viewer colours samples by start (or one colour), example
    `examples/native/pendulum-multistart-sweep.json`;
  - decreasing axes run continuation downward, so up and down sweeps show hysteresis;
  - additive results: a point store in the job-store database keys every computed orbit by its
    content, and a new sweep reuses known orbits and queues only chunks with new ones (`sweep plan`
    and `sweep submit` report reused and to-compute counts); denser grids compute only new values;
    `sweep points` lists or exports what is known; the Viewer's "All known orbits" view shows every
    sweep with the same settings, by provenance;
  - `sweep submit --detach` returns at once even when its output is a pipe (the server no longer
    inherits the caller's standard handles).
- **Assistant window:**
  - model and effort menus, an adjustable session cap, Auto-approve, New chat, and a working Stop;
  - an activity line instead of a line per tool step, and the chat follows the newest message;
  - transcripts of every session in the workspace;
  - pasted images, a context ring, an all-sessions usage ring, voice typing and read-aloud;
  - an Update pipeline button, which stops the agent so the installer can replace the files.
- **Assistant, second round:**
  - usage details on hover, a monthly limit and an estimate of credits left;
  - History resumes earlier conversations; messages typed while it works are queued; right-click copies a message;
  - long answers are no longer clipped (text is measured as it is drawn);
  - figure guidance for the agent;
  - admin mode and access to the maintainer's folders, only where `admin.json` exists in the agent's state folder.
- **Assistant, third round:**
  - the chat is a WebView2 page that renders Markdown and LaTeX (bundled KaTeX and marked, no network);
  - the message box grows with its text; model, effort, permissions and the usage ring sit beneath it, with tooltips and
    a usage panel.
- Fix: the high-gain slow rate in `TRACKING_PREDICTION.md` statement 4 is Re χ + ((|λ| + σ)/ω) Im χ.
- **Assistant, fourth round:**
  - fix: answers that arrived after the end of a turn (a background command finishing) now appear at once;
  - smoother scrolling in long conversations;
  - **Read a transcript** opens a saved conversation as it appeared, with math and figures.
- **Assistant, fifth round:**
  - requests sent while the agent works reach it at once;
  - no flicker while typing or working; a clear stop button; buttons shade on hover; Ctrl+Shift+M opens the mode menu;
  - admin mode is remembered, may write the checkout and the installed pipeline, and runs jobs on what it built.
- **DynSysLab Agent:**
  - any release installed by its installer may run jobs (changes to the files of one version are still refused);
  - the workspace keeps its own git history;
  - messages up to 64 MiB;
  - `--install-latest`.
- **Koopman analysis plot set** (`resources/koopman-analysis/koopman-analysis.job.json`): spectrum with pseudospectrum,
  ψ on its domain, |∇ψ|, β, control histories and their amplitude spectra, from one job group.
  - `domain_field`: a K-ROM of a measurement drawn on the state space (`coordinates`, `coordinate_range`),
    `gradient_norm` and `divide_by`;
  - Viewer spectrum: the K-ROM's kept eigenvalues (`kept_spectrum`) and a note describing them; the `spectrum` view
    now opens in the window;
  - domain colouring draws |g| contours; `viewer_figure` forwards the spectrum and time-window options.

## 0.12.2 — 2026-12-03

0.12.1 was tagged but never released: its package smoke test passed basis settings (`delays`, `hankel_rank`,
`coordinate_rank`) to `history_projection`, which takes them from its `transform` and now refuses settings it does not
read. The smoke test now gives the projection only its own settings. 0.12.2 contains everything under 0.12.1 and 0.12.0.

## 0.12.1 — 2026-12-03

0.12.0 was tagged but never released: its release build stopped at the native UI parity check. 0.12.1 contains
everything listed under 0.12.0, plus three fixes:
- `dynsyslab-cli capabilities`:
  - `postprocessing` again lists the methods that have their own desktop surface, as the parity contract requires;
  - the new `postprocess_methods` lists every post-processing method a job accepts.
- The parity contract finds the Viewer's automatic detail inset where it now lives (`PlotPresentation.cpp`).
- `TrackingPrediction.cpp` uses the narrow least-squares header instead of the aggregate linear-algebra one, as the
  architecture policy requires.

## 0.12.0 — 2026-12-03

- **A tracking theorem for KLQR on one exact eigenpair** (statement 13 of `TRACKING_PREDICTION.md`,
  `core/OnePairCertificate.hpp`):
  - The error is measured in the target's input direction, ν = (ψ − ψ_d)/b_d. It obeys an exact equation: the LQR design
    loop, perturbed by the input direction's turning along the target and its spread across the error tube.
  - Small-gain, time-varying small-gain and Lyapunov bounds then certify an error bound.
  - `tracking_prediction` reports it as `certificate` (`certificate_domain`, `certificate_step`), and a certified bound
    within tolerance gives the verdict `certified`.
  - On the RPE it is sound in all 160 cases. Coverage is limited by the eigenfunction's twist.
- `tracking_prediction`: "predicted to first order" now requires a positive slow rate after `settle`
  (`slow_rate_positive`). This is the first-order condition's own hypothesis; 6 of the 8 runs it wrongly passed before
  violated it.
- Fix: `history_exact` ignored a scalar `loop_rate`; it now accepts a number or `[low, high]`.
- **Assistant in the workbench** (the Assistant button): a chat window over the DynSysLab Agent.
  - It runs pipeline jobs, shows the figures it writes inline, and opens archives in the Viewer.
  - It asks before shell commands.
  - Its header shows the session's API cost, the last request's cost and live token counts.
  - It sets up the API key in the window.
- DynSysLab Agent 0.2.0:
  - `--serve`, a JSON-lines protocol for front ends such as the Assistant;
  - an `open_viewer` tool;
  - support for organization-level API keys through a workspace ID (`ANTHROPIC_WORKSPACE_ID`);
  - a free key check before starting;
  - the session cost is reported as a running total, no longer summed twice;
  - faster installation verification, by reusing hashes of unchanged files.

- **Input memory for echo-history KLQR** (`input_map` `"input_memory": true`, causal-history K-ROMs, `constant`):
  - The fit estimates `B` together with the memory the history window keeps of past inputs, F (`InputMapMemory.cpp`).
  - KLQR subtracts that memory before feeding back (`historyMemoryControlLaw`).
  - Its diagnostics screen the window from the data alone: the memory's lag, the phase error of a memoryless `B`, and
    the loop-rate ceiling with and without the memory.
  - Derivation and checks: research/rpe-echo-xi-koopman-2026-12-03; docs/architecture/INPUT_MAP_B_PSI.md.
- `tools/claude_api/`: run DynSysLab studies through the Claude API on prepaid Console credits. An agent over
  `dynsyslab-cli mcp` with a per-run cost cap; setup and billing safety in its README.
- **`tracking_prediction` for echo-history KLQR** (statements 11–12 of `TRACKING_PREDICTION.md`):
  - the first order of the equivalent memoryless law (the window as the unforced past of the state);
  - the frozen sampled loop along the target, with the window's delay (`history_loop_radius`, `history_loop_verdict`), which
    the verdict now requires to be stable;
  - the input-map fidelity β = (∇ψ·g)/b (`input_map_fidelity_*`);
  - the deployed law's own run.
  Previously such controllers stopped with "History measurement clock changed". Statement 11: with a fitted b the one-pair PD
  law holds with β (the damping is Re[(p − im)β]).
- **Viewer spectrum style** (`spectrum` view):
  - The pseudospectrum is drawn in banded, reversed viridis with contour lines. A grid computed in the other plane
    (μ or λ) is resampled onto the plane shown, so a rates grid now draws in discrete time.
  - Beside a reference spectrum, exact pairs are black stars and fitted eigenvalues bold blue crosses; many fitted
    eigenvalues become dots, with the leading pair as crosses. The leading fitted eigenvalue and its residual go in a
    note box.
  - Regions are coloured by function space, with the outermost point region as a pale area.
  - The legend sits below the plot.
  - New plotting primitives: `Trace::colorMap`, `colorBands`, `fillArea`, star and large-cross markers, and
    `Figure::notes`.
  - `DynSysLabViewerCli render` drops the interactive toolbar from images, and with both axis ranges a spectrum fills
    the plot.
- **DynSysLab Agent** (`tools/dynsyslab_agent/`): a standalone, bring-your-own-key chat agent on the Claude Agent SDK,
  packaged with PyInstaller (`build_exe.ps1`).
  - It runs studies through the installed pipeline, which it never writes.
  - It builds new tools as extension DLLs in its own workspace, which jobs load through `"extensions"`.
  - It proposes tools for the main pipeline as pull requests under `contrib/`, only after showing the files and
    asking first.
  - It installs pipeline releases through the release's own `install.ps1`, and refuses jobs when the installed files
    differ from their recorded SHA-256 manifest.
  - Review process: `contrib/README.md`.

- **Known Koopman spectra for 21 more systems** (`native/catalog/systems/*.json`): Lorenz, Rössler, Chua, Hindmarsh-Rose,
  Hodgkin-Huxley (passive membrane), the saddle-node and cubic unfoldings, the radial limit cycle, the dimensional
  Rayleigh-Plesset baseline, the 1-D heat equation's stencil, the double and spring-coupled pendulums, Hénon-Heiles, the
  Toda lattice (momentum, energy, Lax invariants), FPUT, Kuramoto, Marmottant and Reddy-Szeri: conserved quantities, exact
  eigenfunctions, principal eigenfunctions' linear parts at the equilibria, regions and lattices, each with its conditions
  and references; tests `catalog_spectra_*` and `catalog_heat`. Derivations: research/koopman-catalog-2026-12-03.
- State names for `double_pendulum`, `spring_coupled_pendulums` (angle_1, velocity_1, angle_2, velocity_2), `henon_heiles`
  (q_1, q_2, p_1, p_2), `fput` (q_1..q_N, p_1..p_N) and `kuramoto` (theta_1..theta_N); `state_i` aliases still resolve. The Toda
  lattice reports a `periodic` group (1 periodic, 0 open).
- Fix: the dimensional Rayleigh-Plesset baseline loaded the dimensionless RPE catalogue and evaluated it on SI states; it now
  loads its own.
- **Liu model** (`liu`): a stationary coated bubble with viscous shape modes 2-4 (Liu et al. 2012; Liu & Wang 2016), with the
  equations re-derived (two prestress terms added) and a boundary-layer closure matched to the exact at-rest vorticity
  solution. Its catalogue entry gives the equilibrium's spectrum: radial, shape and tangential pairs and the exact
  at-rest shape eigenvalues of the full model.

- **Principal eigenfunctions continued from the equations.** `principalContinuation` gives exp(h(E)) times a polynomial in
  energy coordinates, without data; the library's `rpe`, `duffing` and `nonlinear_pendulum` principal entries load in this form.
- **Isochrons, isostables and B_psi fields.** `domain_field` gains `phase_amplitude`, `input_action` and the function
  `laplace_average` (`core/LaplaceAverage.hpp`): eigenfunctions by Laplace and Fourier averages of any measurement.
- **Geometry of K-ROM coordinates.** `control_map_audit` reports, along a path or a target, the distortion, folds, sliding rate
  and growth exponent, path residual, feedforward error and (given the weights) loop rate of a K-ROM, also on a tube around the path
  (`core/ControlGeometry.hpp`), to screen K-ROMs for control.
- Post-processing `tracking_prediction` (`core/TrackingPrediction.hpp`): what a controller will do along a target before it is run, to
  first order, with the loop's rates, with a bound on its error, and with a certified tube around the run (`docs/architecture/TRACKING_PREDICTION.md`).
- KLQR option `loop_rate`: R is scaled at each state so that the loop rate is constant, or stays in a range.
- Spectra hold regions and lattices (`core/SpectralRegions.hpp`): sets of eigenvalues or continuous spectrum in a stated function
  space, and the sums of generator pairs. The catalogue gives them for the RPE (viscous: L2 eigenvalues Re lambda < viscosity/2, the
  continuous line there, continuous-function eigenvalues, the smooth lattice; inviscid: 0 and the imaginary axis), the Duffing wells
  and the damped pendulum. Catalogue series entries store no order; a load sums to the order the source's states need.
- A post-processing job may name a `system` instead of sources to load its library spectrum alone (`eigenfunction_expansion`, `library`).
- Viewer plots: margins from the text actually drawn, centred titles, round tick values that fit, no caption line on complex
  fields; legends `top`, `bottom`, `right`, `left`, in a named corner or `none` (`--legend`, `--legend-columns`), several at once
  (`--legends`), entries wrapped after their colon, and an automatic arrangement that leaves the largest plot; figures per page
  and their grid (`--per-page`, `--grid RxC`).
- Viewer view `spectrum`: any archive's spectrum (pairs, lattices, regions, bands, pseudospectrum) in continuous or discrete time, and a K-ROM's pair and lattice eigenfunctions (products of generators) as fields.
- Spectrum view `--reference-spectrum`: a fit's pseudospectrum and eigenvalues over a system's known spectrum, in either time domain; `residual_grid` takes a lattice in rates (`"rates": true`).
- Van der Pol in the catalogue (`native/catalog/systems/van_der_pol.json`): the linear oscillator at μ = 0, the repelling focus's principal pair as power series (0 < μ < 2), and the limit cycle's lattice i nω + mκ with C⁰ and L² regions. The cycle's period, frequency and Floquet exponent are computed (`core/VanDerPolCycle.hpp`) and named in expressions as `vdp_cycle_period`, `vdp_cycle_frequency`, `vdp_cycle_floquet`. The system now gives its equations as expressions. Special functions may take parameters only. In discrete time, a set given by its values is labelled as λ with μ = e^{λΔt}.
- Catalogue entry kind `approximate` (loaded only when named), and Van der Pol's first-order averaged isostable, isochron and
  focus pair, its second-order isostable and isochron (multiple scales; O(μ²), checked by ω₂ = −1/16), and the repelling node's slow
  and fast modes for μ > 2 (the fast one resonant at μ = (n + 1)/√n) with their lattice; the interior's regions now hold for the node. `continueComplexified` continues a repelling equilibrium's eigenfunctions along the backward flow, and
  `domain_field` function `continued` evaluates a principal series entry on the real state grid over its whole (backward) basin.
  Field views draw real functions as real heat maps, unit-modulus ones by phase, with percentile colour ranges.
- Principal eigenfunctions at complex states: `continueComplexified` (`core/ComplexContinuation.hpp`) continues a principal series along the complexified flow; `AnalyticExpression::complexified` compiles expressions to a complex tape; `domain_field` function `complexified`, and the Viewer draws such a field as an analytic landscape (|ψ| height, arg ψ hue).
- Fix: `principalSeries` solves in balanced coordinates. In raw coordinates its degree-wise solves were ill-conditioned (~(ω²)^d) and dropped terms: the RPE series lost its pure (r − 1)^d terms from degree 20 and was wrong at r = 0.6. Library series, and results computed from them, change.
- **KLQR feedforward and twist.** `klqr` state feedback takes `feedforward` (the input that keeps the K-ROM on a moving
  target) and `twist` (feedback on psi without the winding of its phase and size with amplitude, gains from the exact
  state-dependent rate); see `docs/architecture/INTEGRAL_AND_PID_CONTROL.md`.
- **Principal eigenfunctions of any attracting equilibrium.** `core/EquilibriumSeries.hpp` gives the power series of the
  principal eigenfunctions of any system with its equations as expressions, and the system catalogue carries them: `rpe`
  (viscous), `duffing` (damped wells) and `nonlinear_pendulum` (damped; its principal entries were the linearization). The new
  stage `principal_eigenfunctions` extends them along free trajectories to the basin and fits one expansion with exact
  gradients, factoring out the twist of a planar oscillation. Product dictionary terms (Chebyshev, Laguerre, Hermite) have
  exact gradients, and expression terms are differentiated once instead of at every evaluation. `equilibriumNear` moved to
  `core/EquilibriumSeries.hpp`.
- **Windowed Fourier transform and spectrograms.** The Fourier side-car of a time series (`core/Fourier.hpp`,
  `series.fourier()`) now transforms the whole series or windows moving along it, with one options type and one
  result: spectrograms, power spectral density, an exact inverse, and `SlidingWindow` (forward, backward, moveTo, resize). New
  Gaussian window. `TimeSeries::spectrum`, `fromSpectrum` and `timeSeriesFromSpectrum` are gone: use `fourier().transform` and
  `FourierTransform::inverse`. The Viewer gains `spectrogram` and `control_spectrogram`, and `time_frequency` pans one window (it
  was the time series beside the spectra); window length, overlap, shape and state are set on the toolbar, in the Viewer CLI
  and in `viewer_figure` jobs. `dynsyslab-cli fourier` takes `--window-length`, `--overlap` and `--at`.
- **Post-processing fixes from the 2026-11-29 post-processing audit.** Published numbers change where they were
  wrong:
  - *SINDy* minimizes ||(Γ − λΘ)ξ|| / ||Θξ|| instead of scaling Γ − λΘ by its own columns, which could drop the
    term that satisfies the equation; `krom_refit` uses the same criterion. Pair residuals are relative
    (`generator-relative`). `center` names the point the library is written about. A child krom drops input
    maps and refits readouts where its polynomial is another function; pooled coordinate records are all read.
    Where the library holds the constant and lambda is not 0, the size of psi is its variation, so noisy rates of
    a slow eigenfunction do not give the constant; `krom_refit` likewise. `sindy` (state fits) and `krom_refit`
    refuse records that hold no states, and pools of different systems.
  - *Real eigenvalues* have real eigenfunctions (the complex solver's arbitrary phase made ResDMD's constant
    mode nearly imaginary, and control and estimation kept only its real part). A conjugate pair is one 2 × 2
    real block in control, estimation and observability, not two.
  - *Input maps*: the multistep fit no longer doubles C for complex modes and reads the readout's offset;
    the controlled residual is exact for inputs that change every sample; pulses use the held kernel.
  - *DMD* eigenfunctions are the left eigenvectors W⁻¹Uᵀ. *Spectral fits* with `channel_scales` carry the scale
    in their dictionary. H-DMD's one-step residual compares the fit's own pairs. `edmd` refuses a dictionary object.
  - *Krom contents*: DMD, EDMD and spectral kroms hold their system, training references, rank, interval, channel
    readouts and one-step residual; DMDc/EDMDc exports hold their input map.
  - *Records*: delay pairs, receiver signals and other derived series are no longer read as states; chained
    coordinate changes find the true states; forcing and inputs are carried; records solved in physical units
    are converted with the system's own time scale (their clock stayed in seconds) and their inputs are read.
  - *Driven systems*: a solve with `system.driver` is forced data (it was called free, also in older archives), and
    post-processing and the Viewer read its driver with its phase; they had dropped it.
  - *Chosen columns*: a Hankel or spectral fit of stored columns such as `["velocity"]` keeps which columns they
    are in its readouts, errors, window map and domain; they were taken for the first columns.
  - A missing krom path is an error; it read standard input.
  - *Order*: stages run in the listed order (pooled stages ran first), any krom or spectrum a fit or edit publishes
    reaches the next SINDy (a report that quotes eigenvalues does not), and `use_previous_output` works for every stage.
  - Also `klqe` (uses the recorded input; needs `measurement`), `eigenfunction_errors` (leave-one-out),
    `pod_galerkin` (constant term), `eigenvalue_optimization` (the seed's interval), `krom_recenter` (equilibrium
    check), `mode_selection`, `koopman_validation`, `history_koopman` (no default search box), `run_invariant`
    (z-scored) and many settings that were silently ignored and are now read or refused.
- **Fixes from the 2026-11-29 architecture audit.** Results are safer: job-group folders are named by job
  and identity, so editing a group never clears another job's results; reuse (groups, queue, experiments) also
  checks the program and the files a job names (`"runtime": {"reuse_across_builds": true}` leaves the program
  out); kroms and reports never replace an archive; damaged archives and full disks are errors; text is stored
  as Unicode (older archives still read, and data-pack digests are unchanged); metadata with NaN or infinity is
  valid JSON; array names never collide. Content is corrected: the eigenvalue-lattice diagnostic, pseudospectrum
  axes, spectral atoms only where a fit gave a measure, absent eigenvalues are NaN instead of 0, input maps say
  when another representation is evaluated, fixed-eigenvalue fits mark their operator, pooled records pass the
  training-role check, H-DMD records the interval it read (`time_read`), K-ROM tools read records in
  integration coordinates, and ridge least squares uses the requested factorization. A post-processing setting
  the method does not read, or of the wrong type, is an error. `produced_by.inputs` lists every source and every
  archive the settings name.
- **Viewer fixes.** Kinds come from the archive's declaration, not its file name; arrays, reports and JSON
  documents without a view open in `archive_arrays`; heat maps are drawn at their own coordinates with a
  colour bar; `--x-range`, `--y-range`, `--figure` and `--font-scale` apply to SVG and HTML.
- **Comparison grids.** A `figure_dataset` with a `"grid"` lays its signals out as panels, rows of
  signals against columns of time windows or runs, with shaded spans, optional shared ordinates and
  spectrum columns. The Viewer shows the archive as the `comparison_grid` view.
- **`--inset auto|off` for Viewer CLI figures** (`"inset"` in a `viewer_figure` job): `off` draws no
  detail inset and the plot keeps its full range.
- **`time_window` for spectral fits.** ResDMD-family fits accept `time_window: [start, stop]` like
  H-DMD, so a fit can leave out an initial transient.
- **Fixed eigenvalues for spectral fits.** `fixed_eigenvalues` (a list of continuous rates, or
  `{"krom": PATH, "modes": [...]}`) makes a ResDMD-family fit publish, at each given eigenvalue,
  the dictionary function minimizing its one-step residual (the pseudospectrum minimizer; Colbrook
  & Townsend 2024), with conjugates completed. For example: H-DMD's eigenvalue with a ResDMD
  polynomial eigenfunction in the echo or in history coordinates.
- **Spectral fits on coordinate changes evaluate their own polynomial.** A ResDMD (or other
  `koopman_spectral`) fit with one delay over a coordinate change read its domain from its own
  output's metadata, so it never saw the change. A fit on the echo was demoted to an interpolation
  over (r, r'); a fit on (ξ₁, ξ₂) was labelled a function of the physical state, so KLQR and
  `input_map` evaluated its ξ coefficients on (r, r'). The fit now reads its source: an analytic
  change keeps y = h(x) as its state map, and history coordinates keep their frozen transform as the
  measurement map, the same domains SINDy gives them (`FunctionDomain::ofObservable`,
  `coordinateRecordDomain`). The setting `eigenfunction_representation` (`auto` by default,
  `expansion` or `interpolation`) chooses which representation the krom evaluates. Kroms made
  before this change keep their old domain; refit them.

## 0.11.1 — 2026-11-28

Fixes from the 0.11.0 architecture audit (research/architecture-audits).

- **Public quality gate passes again.** The public tree's Python docstring coverage had fallen to
  0.699 after the Python layer was retired; every public definition is now documented, and the agent
  harness test checks `native/` and `workflow/` instead of the retired `solver/`.
- **One method catalogue** (`workflow/native/src/MethodCatalog.hpp`): planning, dispatch and pooling
  read one list of supported, pooled, spectral-fit and Hankel methods. Planned stage counts are right
  for every pooled method; an unknown pooled method is an error instead of a silent run of the
  history Koopman fit; `"pool": true` also works for `specrkhs`, `control_regression` and
  `boundary_eigenfunctions`.
- **No case-study defaults in the pipeline.** `history_koopman` (the general name of
  `echo_history_koopman`, which is still accepted), `io_delay_model`, `empirical_observability`,
  `mode_selection` and online-measurement control name their observable explicitly; none defaults to
  the RPE far-field echo any more. Archives stored in physical units are converted through each
  system's declared `CoordinateScaling` rather than a bubble-only rule. The trajectory audit decodes
  every readout a krom has.
- **`edmd` and `havok` fit the stage's own source**, with its coordinates and `use_previous_output`,
  like every other fit, and share the post-processor's helpers.
- **Viewer.** A krom's spectrum is the same view however it is opened; the modal-weight stems titled
  "spectral measure" leave the spectrum view (they are the Mode weights view; spectral measures are
  the Spectral measures view); spectral views are no longer captured by decomposition arrays; dead
  route aliases removed; five views gained names. Mode weights and the krom workspace use the core's
  eigenfunction RMS and eigenvalue conversions. The Compute Workbench previews a waveform with the
  solver's own law (`workflow::sampleWaveform`).
- **Core.** `ReconstructionResult` is named `KoopmanModes` (an observable's Koopman modes; archive keys
  unchanged). One complete elliptic integral of the first kind (Carlson), now valid for m < 0 in the
  special-function API too. Citations added to 26 math, numerics and core headers.

## 0.11.0 — 2026-11-28

- **A system's known spectrum against mpEDMD and Rigged DMD, as standard jobs.** `band_projection`
  projects orbit records onto a catalogue band's exact phase (weighted Birkhoff averages; Das & Yorke
  2018) and gives the family's reference spectral measure and wave packets; with a krom it adds the
  reference as a band beside the fit's own and reports each fitted density's relative L2 error.
  `packet_validation` evaluates a fit's Rigged DMD wave packets on held-out orbits against the
  reference. Spectral fits pool records (`"pool": true`, or `additional_sources`) with
  canonical-area orbit weights (`source_weights`). Data pack `known-spectrum-comparisons-2026-11-28`
  runs the comparison on the pendulum, Duffing, Morse, Pöschl–Teller, cosh, radial-twist, Kepler and
  RPE families.
- **Viewer: spectral measures.** The `spectral_measures` view of a krom draws each observable's atoms
  |c_j|² as 3-D stems on the unit circle with every band's density around it, and the densities against
  angle with the atoms as stems. `viewer_figure` jobs render any archive route (`spectral_measures`,
  `koopman_spectrum` with the pseudospectrum, ...), not only time series. Indexed child kroms are now
  recognised as kroms.
- **Distributions in the expression language.** `heaviside`, `sign`, `dirac` and `diracderiv(n, x)` with
  distributional derivatives; each shell band carries its generalized eigenfunctions written out as one
  expression in (state, p), `dirac(level - p)*profile` (`band/<name>/family`).
- **Pipeline.** `${id.archives}` names every archive a job published (spliced into `sources`); a
  pseudospectrum lattice `residual_grid: {"real": [a, b, n], "imag": [a, b, n]}`; an observable's
  Koopman modes are solved through the whitened trial basis, so ill-conditioned dictionaries no longer
  reject observables in their span.

- **Special functions and series in the expression language.** Bessel (cylindrical, modified,
  spherical) and Airy functions, the gamma family, beta, incomplete gamma, error functions,
  exponential integrals, Lambert W, zeta, hypergeometric 0F1/1F1/2F1, the Jacobi amplitude with sn,
  cn, dn and the Jacobi zeta function, Weierstrass p and p', the Jacobi theta functions, orthogonal
  polynomials, inverse trigonometric and hyperbolic functions, and powers with any exponent; every
  derivative is exact. Series `sum(k, from, to, term)` (to an integer or `inf`) check their own
  convergence and differentiate term by term; parameters may run over the summation variable, so
  Kapteyn and Fourier-Bessel series are expressible.

- **The expression language expresses elliptic phases exactly.** New functions `ellippi(phi, n, m)`,
  the elliptic integral of the third kind (Carlson's R_C and R_J by duplication; DLMF 19.25.14), and
  `polyroot(k, c_0, ..., c_d)`, a real root of a polynomial with state-dependent coefficients, both
  with exact derivatives; named intermediates (`a = ...; b = ...; result`) shared as one node, so
  evaluation, differentiation and serialization no longer repeat them (JSON `v2` node tables).
- **Known spectra are system data.** Each system's known Koopman eigenfunctions live in its catalogue
  file, `native/catalog/systems/<id>.json`, compiled into the library and read by one loader for
  every system; the C++ entry builders are gone. Expressions name the system's state, parameters,
  dimensionless groups and driver; applicability is a list of data checks. Every former entry is
  reproduced exactly. `eigenfunction_expansion` with `"library": true` loads a system's known
  spectrum as a krom (eigenpairs and bands).
- **The inviscid RPE has its known spectrum in its catalogue.** The energy E (eigenvalue 0, kappa != 1)
  and the shell entry `phase`, e^{i theta(r, v)} with frequency Omega(E), written exactly in elliptic
  integrals (Byrd & Friedman 259.00); it loads as a spectral band whose generalized eigenfunctions
  are delta(Omega(E(x)) - p) e^{i theta(x)}. Checked against the equations, the analytic orbit's period
  and an integrated orbit.

- **One model type for spectral fits.** `SpectralKROM` is gone. A spectral fit (EDMD, ResDMD,
  mpEDMD and the rest of the `koopman_spectral` family) is a krom like any other: its eigenvalues on
  the Spectrum, its eigenfunctions as an expansion on the frozen dictionary, residuals on the pairs,
  and the compressed operator it came from as `KoopmanModel::compression()` (`KoopmanCompression`:
  dictionary, basis, action, feature readouts). Fits, residuals on new data, the stochastic fit,
  Rigged DMD, rollout and the periodic tools all take or return `KoopmanModel`. `SpectralData`,
  `SpectralResiduals`, the embedded `spectral_krom_contract_json` and the
  `dynsyslab.spectral-krom/v1` archive are gone; the koopman-spectral and periodic queries write
  kroms (`output_archive`) and take their path (`krom` / `archive`) instead of inline models, and
  return the operator as `compression`. Observable references to a krom's operator use
  `koopmanCompressionIdentity` (`KromSpectralObservables.hpp`); `krom-info` reports it.
- **The Spectrum is the whole computed spectrum; a krom is a plant built on one.** By Lebesgue
  decomposition the `Spectrum` holds the atomic part (eigenpairs: values, mode ids, residuals and now
  the eigenfunctions, their representations and training samples), the continuous part
  (`SpectralBand`: a named subset of C parametrized on a support, optionally on a grid, recording
  whether it is absolutely or singularly continuous only when its source distinguishes them, and
  holding its generalized eigenfunctions when known, sampled or on level sets), the decomposition of observables over both
  (each observable's Koopman modes, and its `SpectralMeasure` on each component with its wave
  packets), the pseudospectrum with its minimizers, and the compressed operator. A `KoopmanModel` is
  that spectrum plus input maps B_ψ and measurements (observables read out through their Koopman
  modes), bound to a system. Each fact is stored once: a measure's atoms are derived from the
  observable's Koopman modes (`Spectrum::atoms`, |c_j|² on unit-norm eigenfunctions), and the views
  in both directions (`Eigenpair::modes`, `Spectrum::decomposition`, `Spectrum::componentMeasures`)
  are assembled from one table. `SpectralMeasure` is now one observable's measure on one band
  (it no longer carries the band's grid or the atoms). Archives write `spectral_bands_json` and
  `spectral_measures_json`; older `continuous_spectrum_json` single-measure entries are read as one
  band with one measure. Rigged DMD names its observable and its band (`band`, `observable`; both
  default to the item's `name`) and stores the observable's Koopman modes when it has none.
- **Shell library entries are spectral bands.** A phase e^{inφ} with frequency nΩ(H) is not an
  eigenfunction where the frequency varies: it is the profile of the generalized eigenfunctions
  δ(nΩ(H(x)) − p) e^{inφ(x)} of a band of the imaginary axis (Mezić 2020, section 11).
  `libraryBands` loads shell entries so; `libraryEigenfunctionBank` puts them on its spectrum's bands
  beside the eigenpairs of the other entries; `libraryEigenfunctions` refuses them. The
  `reference_state` that pinned a shell entry to one orbit is gone from the library functions,
  `eigenfunction_expansion` and domain-field `library` functions (which plot the profile).
- **Stable mode ids.** Each pair has an id (`Spectrum::modeId`), 0..n-1 at the fit and kept by every
  selection. Atoms and a child krom's parent link (`mode_ids`) name pairs by id, so extraction no
  longer renumbers them; `krom-info` lists `mode_ids`.

- **Rigged DMD is a stage, and a measure carries its generalized eigenfunctions.** The new
  `rigged_measure` stage adds Rigged DMD measures (Colbrook, Drysdale & Horning 2024) to any krom
  whose spectral fit is a unitary compression, as mpEDMD's is (Colbrook 2023), and publishes a child
  krom; a child finds the fit through its parents. The requirement is checked on the operator
  (`compressionIsUnitary`), not the method's name. Each measure holds its wave packets, the
  generalized eigenfunctions, as coefficients on the frozen dictionary (`packets`), so they
  travel with their density, survive `krom_extract` and evaluate as `wave-packet` observables of
  a child krom. `SpectralWavePackets` and `spectralDiagnostics().wavePackets` are gone, and fitting
  stages refuse `rigged_measures` with a pointer to the new stage (the `koopman-spectral` query
  keeps it).
- **A measure's atoms are its eigenpairs.** For a unitary compression an observable's measure is
  sum_k |c_k|^2 delta(lambda_k): the atoms sit at the krom's eigenpairs, by mode id, with masses
  summing to the observable's squared norm, and mode selection keeps the selected pairs' atoms.
  `atomLocations` is gone.

## 0.10.3 — 2026-11-27

- **Data pack `rpe-psi-e-vs-xi-klqr-three-targets-2026-11-27`.** Regenerates the echo-only KLQR
  comparison of ψ(e) against ψ(ξ₁, ξ₂) on the mild, strong and hard targets, with every figure
  (radius and echo in time and frequency, and the controller's eigenfunction along each run),
  from one job group and the native suite alone.
- **`control_target` lifts a recorded trajectory over its own clock** when `time.start` or
  `time.stop` is not given, so a run that ended early is lifted to where it ended.
- `tools/Build-DataPackAssets.ps1` seals only the packs pinned to the release it runs with.

- **Viewer: independent right axis, stacked axes, legend row, sharper zoomed spectra.**
  `--curve-axis right` gives a curve its own fitted right ordinate, and `--stack-axes` puts the
  right curves in a band below the left ones, each band with its own ticks and title (for
  example Re ψ above, Im ψ below). The automatic legend goes in the first corner with no data
  under it; a time or spectrum plot with data in every corner gets it as one row under the title
  instead (`--legend top` forces the row, also for `render`). A single unlabelled series no
  longer gets "| Component 1" in its title. `--spectrum` with `--x-range` keeps every bin in the
  band before display thinning.
- **SVG, HTML and the Viewer window share them.** SVG and HTML exports draw the right ordinate
  (fitted or given), stacked bands and the legend in a clear corner or as a row; the HTML page
  gained a legend. HTML and window readouts give right-axis curves in their own units.
  `time-series` writes `.svg` and `.html` as `render` does.
- **`viewer_figure` jobs reach these options and the frequency domain:** `"spectrum"`,
  `"frequency_scale"`, `"legend"`, `"stack_axes"` and a curve's `"axis":"right"`.
- **`figure_dataset` `psi` evaluates causal-history K-ROMs.** Rows may be the K-ROM's own
  coordinates, such as ξ lifted by `control_target`, which a ψ(ξ) K-ROM requires
  (`"domain":"state|coordinates"` overrides the choice).

## 0.10.2 — 2026-11-27

- **Every shipped example runs from a fresh install.** `receiver-sensor-design` now solves its own
  training and held-out ringdowns (`training_radius`, `held_out_radius`) instead of reading
  archives given on the command line. `examples/native/long-running.json` names the renamed
  `experiments/` paths, so long experiments are validated and planned but not run.
  `rpe-control-identification`, `rpe-echo-delay-sweep/delay-injectivity` and the
  `rpe-clean-isolation-klqr` preset, which need a K-ROM, a target path or training trajectories
  from the user, stay in the private repository until they build their own inputs; their methods
  ship. 0.10.1 was tagged but never released.

## 0.10.1 — 2026-11-27

- **Public checkouts pass quickstart.** 0.10.0 removed `archives/`'s Python files, so a fresh
  clone had no `archives/` folder; the CLI did not recognize the checkout and `quickstart` could
  not find its examples. `archives/README.md` is tracked again. The figure test skips its
  private-only case-study check where those files are absent. Tagged but never released; 0.10.0
  was tagged but never released either.

## 0.10.0 — 2026-11-26

- **Eigenpairs, spectrum and pseudospectrum are core types.** New `core::Eigenpair` (an
  `Eigenvalue`, its `Eigenfunction` and an optional `EigenpairResidual {value, definition, scope}`)
  and `core::Pseudospectrum` (grid points z with the minimum residual; `levelSet(ε)`); `core::Spectrum`
  now holds the point part with each pair's residual, a continuous part of `SpectralMeasure`
  components and an optional pseudospectrum, and `KoopmanModel::eigenpair(j)` joins them. The krom
  stores them once on its spectrum (`eigenpair_residual`, `pseudospectrum_*`,
  `continuous_spectrum_json`) and a spectral fit's invariance, wave packets, stochastic residuals and
  RKHS adjoints as `spectral_diagnostics_json`; the separate `spectral_data_json` block, the copy in
  the embedded operator contract, SINDy's `training_residual_rms` and `EigenfunctionFitDiagnostics`'
  residual RMS are gone. ResDMD and the `koopman_spectral` family attach one-step residuals and the
  `residual_grid` pseudospectrum (Colbrook & Townsend 2024), SINDy its generator residual of the
  published eigenfunction (Kaiser, Kutz & Brunton 2021), history EDMD its successor-normalized
  pair score, H-DMD (single and pooled) the one-step residual of its evaluated representation
  along the training trajectory (Arbabi & Mezić 2017), replacing `eigenfunction_koopman_residual`;
  DMD, EDMD and hand-given expansions leave residuals empty. `krom_extract` keeps the selected pairs'
  residuals, and `KoopmanModel::pairs()` iterates the eigenpairs in mode order without copying. The Viewer's K-ROM spectrum shows each pair's residual and a
  lattice pseudospectrum as a heat map. Kroms written before this keep loading, without residuals.

- **SINDy given eigenfunctions fits the generator null space again.** Since 3dd2122 SINDy anchored
  its fit to the eigenfunctions' sample values by default and took their scale. For H-DMD -> SINDy
  on a decaying trajectory those values cover only the last window, near rest. The anchored
  polynomial was then dense and no eigenfunction, with a residual of order its values, and it took
  H-DMD's arbitrary scale. That broke KLQR in rpe-viscous-klqr-multisine. The default is now `fit:
  "nullspace"` (Kaiser, Kutz & Brunton 2021); `anchored` stays opt-in. A mode that disagrees with
  its references beyond `agreement_tolerance` keeps the unit-RMS normalization, recorded in
  `agreement.calibration`.

- **Side-car model families, pulses and input-map audits are native.** `core/FieldModels.hpp`
  holds compact radial, local tangent-chart, paired amplitude/phase, second-order, pair-network and
  damped-interior fields as JSON definitions, the filtered-library waveform fit, the waveform
  objective and fixed-support shooting calibration. The pooled stage `field_model` (validation
  rollouts, `calibrate`, replay `controls`) uses them (docs/architecture/FIELD_MODELS.md). New solve
  input `pulse_branches` and initial conditions `archive_states`; stages `pulse_response` (paired
  causal sensitivities) and `control_map_audit` (path representation error, design rank and
  condition; core `ControlMapAudit.hpp`); `input_map fit: "symmetric_pulse"` reads pulse-branch
  pairs. The named RPE identification policy is the experiment
  examples/native/experiments/rpe-control-identification. Deleted: the side-car compact_field,
  local_field/local_rhs, paired, structured, waveform_fit, waveform_objective, calibration,
  sparse_stlsq, compat_rpe and audit modules; the echo_pulse programs; and
  scripts/generate_rpe_control_identification_data.py.
- **Remaining identification and eigenfunction rows are native.** `koopman_validation` gains
  `segments` and the 2-D occupied-cell `binned_defect`; `krom_refit` gains `orient` and
  `coefficient_summary`; `sindy_dynamics` gains `derivatives: central_high_order` and `monomials`
  (Laurent) libraries; `svd`/`pca`/`pod` gain `amplitude_queries` (state-interpolated POD amplitudes
  and reconstruction); `control_error_compare` adds `absolute_maximum`. New stages `delay_pairs` and
  `delay_consistency`, and core `extendLockedBasis`, `historyEndpointDecoder` and `TangentReadout`.
  The rpe-corrected-echo `echo_rate_fit` program is deleted; its job is a postprocess job.
- **Second pass: K-ROM, solver and queue ledgers closed.** Multi-input `klqr`/`kmpc` through
  `actuation: "additive_state"` with an n x m `B` (core `KoopmanModel::setAdditiveInputMatrix`). Solver:
  native `rayleigh-plesset-dimensional-baseline`, `history.controller_call_log`,
  `history.keep_partial_history_on_failure`, PDE `communication: "halo_exchange"` (optional
  `DYNSYSLAB_WITH_MPI` transport) and adaptive repartitioning. Queue: checkpoint-before-deadline with
  requeue and continuation, `history_policy`, `queue.reuse: "extend"`, `queue.staging` with digests,
  `campaign restructure` and `campaign review`; `checkpoint_profile: recoverable` checkpoints inside
  one integration. Retired: the MATLAB `.mat` `U_source` path and the Python Duffing bilinear
  campaign (`operations/duffing_bilinear`, `scripts/search_duffing_bilinear_krom.py`), replaced by
  `krom_control_search`; the Antenna link and the policy `audit` stay thin Python by decision.
- **Remaining identification and eigenfunction rows are native.** `koopman_validation` gains
  `segments` and the 2-D occupied-cell `binned_defect`; `krom_refit` gains `orient` and
  `coefficient_summary`; `sindy_dynamics` gains `derivatives: central_high_order` and `monomials`
  (Laurent) libraries; `svd`/`pca`/`pod` gain `amplitude_queries` (state-interpolated POD amplitudes
  and reconstruction); `control_error_compare` adds `absolute_maximum`. New stages `delay_pairs` and
  `delay_consistency`, and core `extendLockedBasis`, `historyEndpointDecoder` and `TangentReadout`.
  The rpe-corrected-echo `echo_rate_fit` program is deleted; its job is a postprocess job.
- **Shadow KLQE→KLQR study and KLQE tuning sweep are experiments.** `control_score` gains
  `estimation` scores: per-component estimate error, bias and relative error, innovation relative
  size and whiteness at time lags, and the force error of a shadow controller. The reference signal
  is optional with them, and `run_values` stores a per-run abscissa. Experiment sweeps read fields of
  object-valued points (`${sweep.setup.krom}`). `viewer_figure` gains `fit_y_to` (model-scale pages),
  `time_key` and `scale`. The Viewer adds the `solenoid_suspension` and `cycle_clock` research figures
  and animates phase covers over time. The rpe-echo-mode-selection shadow and tuning Python scripts
  and their generated jobs are removed.
- **Case-study programs become experiments.** The forced-EDMDc, forced-EDMDc validation, manual
  and retrained PDF eigenfunction and joint H-DMD/KLQE case studies are experiment jobs
  (`examples/native/case-studies/*/experiment.json`); their C++ programs are deleted. New for them:
  `dmdc`/`edmdc` `pool_sources` and `validation_sources`, `krom_refit` `gauge_reference`,
  `linear_analysis` `klqe-assessment` `role: validation`, `select` `stands_for`, and
  `state_readout` mode `affine`.
- **Viewer reports, export and result documents are native (phase H).** `DynSysLabViewerCli render`
  writes SVG (`--output plot.svg`) or a self-contained interactive HTML page of every page
  (`--output plot.html`: hover, zoom, pan, page tabs). `DynSysLabViewerCli report SPEC.json` renders
  multi-page `dynsyslab.report/v1` reports (paragraphs, tables, Viewer figures, images) to HTML or PDF,
  and `dynsyslab-cli experiment report MANIFEST` builds one for an experiment: stage graph, method
  tables, results and Viewer plots. The Viewer opens periodic spectral comparison results, phase-cover
  geometry and `dynsyslab.research-figure/v1` documents (finite-cycle spectra, cocycles, coordinate
  reconstruction, clock changes) directly. New: analytic query `phase_cover` with its clock-ratio
  check; pipeline methods `bifurcation_points` (post-transient maxima) and
  `observable_spectrum_comparison`; `figure_dataset` operations norm, difference, diff and psi;
  `viewer_figure` curves with their own source and clock; Koopman-mode participation, observer poles
  and the estimation-error norm in the observability view; spectra that open on their dominant
  band; per-system default views and cameras; automatic archive refresh; campaign type labels
  (docs/architecture/VIEWER_REPORTS_AND_EXPORT.md). Removed: the Python Viewer research and
  presentation modules, notebook packaging, `tools/experiment_report.py`,
  `postprocessing/formal_report.py` and `postprocessing/koopman/phase_covers.py`.
- **Experiment sweeps and validation-only selection; receiver arrays; trajectory kernels.**
  Experiments gain `sweep` stages (a block of stages repeated per point of its variables) and
  `select` stages (the best point by a held-out score, with a selection record), and
  `${id.archives}` lists. New methods: `orbit_geometry` (cross-orbit crossings, peak closure and
  state ambiguity of coordinate charts), `receiver_signals`, `state_readout` and `ring_errors`
  (retarded multi-receiver echoes, neighbour and linear delay readouts, per-ring errors; the
  receiver side-car is removed), `affine_dynamics` (A, c and exact propagation), `prehistory`,
  `clock_audit` and `run_invariant` (a conserved polynomial from run identity). Derivative method
  `central_high_order`, `sindy_dynamics` library families (bounded, rational, localized, gated,
  paired_gated, harmonic) and `dmdc`/`edmdc` windows from record metadata
  (docs/architecture/TRAJECTORY_KERNELS.md, RECEIVER_ARRAYS.md, EXPERIMENTS.md).
- **Identification methods are native (phase D).** `hdmd` and `sindy` pool several trajectories
  (`additional_sources`) with no window or difference across a boundary; SINDy trains on a
  state-space `domain` grid or `domain_points`, and takes `rescale`, `sparsification_policy`
  (`single-absolute`), `directional_derivative` (`finite-difference`), any `dictionary` (radial,
  trigonometric, expression terms) and `readout_transfer` (keep a parent krom's C behind a validation
  gate, else refit). `sindy_dynamics` adds `ridge`, `sample_weights`, `speed_scale` and weak-form
  `weak_durations`; `dynamics_validation` scores rollouts on their own clock with peak matching
  (`peak_prominence`) and a `kinematics` chain-rule check. New:
  coordinate kind `delay_taps` (physical-time lags, quintic delay jets), IC `mode: "file"` with a
  SHA-256 check, HAVOK `derivative_order`, per-step `svd_driver` and `analysis_coordinates`,
  eigenvalue summaries (`growth_rate`, `angular_frequency`, `cyclic_frequency`, `quality_factor`)
  and empirical spectral weights. `examples/native/duffing-hdmd-sindy-sop.json` is the Duffing
  H-DMD to SINDy procedure (docs/architecture/IDENTIFICATION.md).
- **K-ROM control and estimation tools are native.** Classical in-loop estimators (`lqe`,
  `luenberger`, `static_map`) and KLQE design reuse (`design_archive`); multi-input `lqr`/`mpc`/
  `pid`, SDRE with user factorisations, PCHIP, `expression` and lifted targets, and the KLQR/KMPC
  `target_domain_policy` with an archived domain report. Post-processing gains mode rules
  `state_observability`, `nearest_frequency` and `validation_score`; validation windows, binned
  defects and the psi history; a held-out quality gate for `observable_reconstruction`;
  symmetric-pulse B_psi estimation; p95 error fields; and the methods `control_error_compare`,
  `krom_rollout`, `pod_galerkin`, `krom_refit` (fixed-multiplier refit, gauge, pruning) and
  `reconstruction_transfer`. `control_score` adds tone/harmonic fits, settling time, low-pass
  drive error, estimate RMSE, innovation whiteness and run differences; `linear_analysis` adds
  `modal-gramian` and `klqe-assessment`; `krom-audit` adds `control_map_path`. The K-ROM control
  search takes an explicit schedule, closure-weighted ordering, map variants on path, arc-length
  and tube samples, and `resume_from`. `dynsyslab-cli krom-training-plan` designs fingerprinted
  training-domain plans from targets and probes (RPE preset included). Presets for the RPE
  clean-isolation KLQR and training screening are tracked under examples/native/presets. The
  Python K-ROM training planners, their screening and `rom.pod_galerkin` are removed
  (docs/architecture/KROM_TOOLS.md).
- **Phase B finished.**
  - The `coordinate_transform` kind `resample` resamples any post-processing source (PCHIP,
    linear, cubic or nearest) and publishes a record that names its source.
  - Mackey-Glass and lattice solves write checkpoint archives (`history.checkpoint_interval`).
  - The Python copies now covered natively are deleted: `postprocessing/resampling.py`,
    `postprocessing/koopman/resampling.py`, `solver/checkpoints.py`, and the controlled-training
    generators in `postprocessing/koopman/workflows.py`.
  - Their users now run native jobs through `operations/native_controlled_training.py`.
  - Python fixed-lag methods point non-uniform sources to the native resample kind.
- **Native Lagrangian coherent structures and spectral submanifolds.** The `ftle` method computes
  forward and backward FTLE fields from the flow-map Cauchy-Green tensor on a grid of initial
  conditions, their second-derivative ridges and variational LCS (strainlines), as a grid field
  Viewer draws. The `ssm` method computes spectral submanifolds and their reduced dynamics by the
  parameterization method about an equilibrium (normal-form or graph style, exact Taylor
  coefficients by power-series arithmetic), or fits them from trajectories (SSMLearn style), and
  publishes the reduced model as a `dynamical_model` with its backbone curve as a field
  (docs/architecture/LCS_AND_SSM.md). The placeholder `postprocessing/lcs` and `postprocessing/ssm`
  MATLAB-toolbox adapters are removed.
- **The native job queue schedules like a batch system.** Jobs take a `queue` block: `retry_limit`,
  `depends_on` with `afterok`/`afterany`/`afternotok`/`aftercorr`, `resources`, `wall_time_seconds`,
  `hold` (side tray), `reuse: "identical"` and spec claims (no two runs of one scientific spec at
  once). `execution.max_threads`/`max_memory_mib` and `--max-threads`/`--max-memory-mib` set
  execution limits. Campaign jobs submit as job arrays chunked by `systems_per_job` with
  `max_concurrent`; `queue serve` runs them with pool admission (`--max-running`, `--pool-threads`,
  `--pool-memory-mib`), a pause watchdog that quarantines unresponsive workers, and an optional
  `--command-template` for SSH or scheduler submission. `queue pause|resume|tray|release|remove|
  watchdog|resources` complete the queue. Campaigns gain linspace and `driver.*` axes, quality,
  execution and checkpoint profiles, cycle-based time (`transient_cycles`, `retained_cycles`,
  `samples_per_cycle`, Lyapunov cycle profiles), a campaign registry and `campaign
  list|status|validate|repair|profiles`. Progress files carry a heartbeat and remaining-time
  estimate; derived archives record stage timing; post-processing plans report Hankel and SINDy
  geometry and refuse jobs over their memory budget before allocating. `dynsyslab-cli benchmark`
  and `benchmark gate` replace the Python `performance` harness; `template solve|postprocess|
  estimate` emits starter jobs (docs/architecture/JOB_QUEUE.md).
- **Native solver: phase B of the port.** New ODE methods: RK23 (Bogacki-Shampine), DOP853,
  Radau IIA, CVODE Adams, and LSODA-style Adams/BDF switching. They run in one integrator driver
  that also handles:
  - arbitrary output times (`time.output_times`);
  - state guards (`solver.state_bounds`, `max_state_magnitude`) and a per-trajectory step budget;
  - `on_failure: "reject"`;
  - post-solve resampling with monotone PCHIP or nearest (`time.sample_times`, keeping `raw_*`
    arrays);
  - checkpoints, pause and resume (`history.checkpoint_interval`, `pause_file`, `resume_jobs` in
    `<manifest>.outcome.json`);
  - continuation into linked child archives (IC mode `continue_from`);
  - dimensional integration of RPE and Marmottant (`time.coordinate_system: "dimensional"`);
  - vector, additive-state actuation (`actuation: "additive_state"`).

  `ScalarControlPolicy` is now `ControlPolicy`. Also new:
  - designed inputs `tabulated`, `command_tape`, `telegraph_multisine` and `symmetric_pulse`
    (archived `input_design` with `pair_id` and `polarity`);
  - IC modes `stratified`, `target_tube` and `concatenate`, with `repeat` and `clip`;
  - the Marmottant `shell_law` sigmoid and Gompertz;
  - preset drivers, references and processing metadata;
  - method-of-steps delay rollout;
  - the adaptive method of lines for PDEs;
  - extension entry points for delay, field and lattice models.

  See `docs/architecture/NATIVE_SOLVER.md`.
- **A K-ROM is one class and one data object.** `core::KoopmanModel` is a spectrum and its
  eigenfunctions (sample values, origin and named representations, the first evaluated), optionally
  with input maps B and readouts C; it absorbs `core::Eigenfunctions`, which is gone. Every fitting
  method (H-DMD, SINDy, DMD, EDMD, history EDMD, the `koopman_spectral` family including ResDMD,
  boundary and hand-given eigenfunctions, polynomial fits, mode selection) publishes one data-object
  kind, `krom` (`objects/krom/`, schema `dynsyslab.krom/v1`), with its readouts where it fits them.
  Steps that add to a K-ROM (`observable_reconstruction`, `input_map`, `control_regression`,
  `history_control_regression`, `krom_extract`, SINDy on a K-ROM, polynomial fits) publish a child
  krom that references its parent (path, SHA-256, modes) and stores only what it adds;
  `loadKoopmanModel` reads any krom, following parents. A K-ROM without B says so when control needs
  one. The kinds `eigenfunctions`, `reconstructions` and `koopman_model` and the `reconstructions`
  step setting are gone; regenerate old archives (docs/architecture/DATA_OBJECTS.md).

- **Archive management is native.** Archives can be written with LZMA, deflate or stored ZIP
  entries (`--compression`, or `DYNSYSLAB_COMPRESSION`), and `dynsyslab-cli archive recompress`
  re-encodes existing ones losslessly. Archives that keep their time mesh in a shared grid
  (`time_grid_ref`) read natively, and `archive share-time-grids` writes such grids. `archive
  edit-metadata` writes a new archive with patched metadata and records the edit. `archive audit`
  gains `--campaign` scope and `--report DIR` (JSON and Markdown files); `archive campaigns` lists
  every campaign from its manifests and solution metadata. `dynsyslab-cli storage` registers
  storage locations, copies with SHA-256 verification and relocates a campaign. The CLI honours
  `DYNSYSLAB_ARCHIVE_DIR` (docs/ARCHIVE_MANAGEMENT.md). The Python `archiver` audit, deduplication
  and CLI, `recompress_archive`, `rewrite_archive_metadata`, `deduplicate_solution_time_grids` and
  `recompress_derived` are removed; `archiver.storage` is a thin client over the CLI.
- **Measured data and external control maps are usable again.** `measurement_origin: "external"`
  lets laboratory data with no recorded system drive a physical K-ROM in estimation, and
  `control_map_origin: "external"` attaches a control map that records no K-ROM identity. Both are
  recorded in the results. Control regressions again accept inputs held per sample or per interval
  whatever the record's alignment flag says.
- **Type aliases removed.** Code names the real types: `numerics::ContinuousLqrResult` (was
  `RegulatorDesign`), `numerics::FiniteHorizonLqrResult` (was `FiniteHorizonLQRSolution`),
  `HankelLeftBasis` (was `PooledHankelBasis`), the `Eigenfunction*` validation types (were
  `Koopman*` aliases), and `ObservabilityMethod`/`ObservabilityOptions` for controllability, the
  dual problem (were `Controllability*` aliases).
- **One in-memory time-series container.** The workflow's `SourceData` now holds a
  `core::TimeSeriesRecord` (series, inputs, channels, origin) instead of its own sample arrays,
  and `core::ControlledData` is removed: control regressions take a `TimeSeriesRecord` whose
  `inputs` are per sample or per interval. The `timeSeriesRecord`/`sourceView` converters are gone.
- **The Python application layer is retired; its capabilities are native.** Every capability of
  the legacy Python packages, the MATLAB parity scripts and the side-car experiments was ported into
  the C++ core and job pipeline first (see `docs/architecture/native-port/`, every row COVERED), and
  then the Python copies were removed: `postprocessing`, `rom`, `control`, `estimation`, `dynsyslib`,
  `solver`, `job_manager`, `campaigner`, `archiver`, `archives`, `spectral`, `infrastructure`,
  `analysis_data`, `performance`, the Python Viewer, the Tk `gui`, `app.py`, `hierarchy.py`,
  `time_series.py`, `provenance.py`, the Python job executor, `scripts/`, the computational and
  presentation scripts in `tools/`, and `tools/experiments/`. Python is now the installable thin
  client `dynsyslab_client`, the `python -m dynsyslab` front door (native CLI and workflow
  adapters, `ui`/`viewer` launch the built executables), the audit (which forbids NumPy/SciPy in
  client packages), the test runner, the MCP harness and the diagram and maintenance tools. The
  pinned Colbrook upstream manifest moved to `docs/provenance/colbrook/`.
- **One schema key.** Every versioned document, native or Python, names its contract under `schema`; archive and
  manifest metadata no longer write `format`, K-ROMs and DMDc/EDMDc archives no longer write
  `model_schema`, and solves no longer write `time_series_format`. A method that names its own
  contract (for example `dynsyslab.koopman-model/v3`) keeps it; other post-processing archives are
  `dynsyslab.derived/v1`. Archives written before this change are not read as K-ROMs.
- **Last compatibility switches retired.** `unverified_transform_reason`,
  `unverified_legacy_reason` on estimation sources, and `allow_unverified_coordinate_contract` on
  periodic spectral comparisons are gone: a K-ROM without a measurement-map identity, a physical
  K-ROM measured from a source with no physical system, and an unreadable coordinate contract are
  refused. Display coordinates no longer special-case Python-reference archives.
- **Legacy paths retired.** The unverified-legacy binding (`allowUnverifiedLegacy`,
  `unverified_legacy_reason` on K-ROM loads) is gone: an archive that records no physical system
  binds to the system its caller names, with status `requested-system`. An external control map
  that records no K-ROM identity is refused (`unverified_control_map_reason` is gone). The Viewer
  and the archive index no longer read `dynsyslab.hierarchy/v1` manifests.
- **Duplicate types merged.** One LQR result (`RegulatorDesign`, the numerics backend's
  `ContinuousLqrResult`) replaces `ContinuousLQRSolution`; `FiniteHorizonLQRSolution` is the
  backend's finite-horizon result. The real-split bilinear form of a K-ROM's bilinear map is a
  `BilinearKrom` (A, B0, Bᵢ) instead of `ContinuousBilinearSplit`. Pooled history bases are
  `HankelLeftBasis` (`PooledHankelBasis` is now its alias; `delays` → `rows`, `trainingWindows` →
  `columns`, `totalHankelEnergy` → `totalEnergy`, `trainingTrajectories` → `trajectories`). Archive
  keys are unchanged.
- **A K-ROM references its eigenfunctions.** A `koopman_model` (`dynsyslab.koopman-model/v3`) names
  an eigenfunctions object (path, SHA-256, modes, representation) and stores only its own readouts,
  input maps, spectral diagnostics and dataset references; nothing of the eigenfunctions or their
  spectrum is copied. Every step that makes a K-ROM publishes the eigenfunctions object first, so
  those steps now publish two archives. Older K-ROM archives are refused with a message to
  regenerate them, and the legacy loaders (`loadPolynomialKoopmanModel`,
  `savePolynomialKoopmanModel`, `loadKoopmanEigenfunctionModel`) are gone. An extracted or
  regressed K-ROM no longer copies its parent's training states, eigenfunction values or spectrum.
- **One spectrum encoding.** Every archive that stores eigenvalues writes the same keys
  (`continuous_eigenvalues`, `discrete_eigenvalues`, `sample_interval`, `logarithm_branches`,
  `eigenvalue_domain`; `SpectrumArchive.hpp`), and readers use them only; the duplicate
  `eigenvalues` array is gone. `DMDResult`, `HankelDMDResult`, `EDMDResult` and `DmdControlResult`
  hold a `Spectrum` (`result.spectrum`) in place of separate eigenvalue vectors. `Spectrum` moved to
  the foundation library. The Viewer reads a K-ROM's spectrum through its eigenfunctions reference
  and classifies K-ROMs by their declared kind only.
- **One fit result.** `KoopmanSINDyResult` is gone. SINDy, EDMD, DMDc, history EDMD and manual
  coefficients (`polynomialEigenfunctions`) all return `EigenfunctionFitResult`. Removed with it:
  `KoopmanModel::eigenfunctions()`, `evaluatePolynomialEigenfunction`,
  `gradientPolynomialEigenfunction`, `DmdControlResult::expansion()` and
  `EdmdControlResult::expansion()` (use `eigenfunctionSet()`), and the SINDy option
  `materializeTrainingValues`.
- **Data-object kinds are declared, never inferred.** Every writer names its object's kind
  (`publishObject`, `stampDataObject`, `withDataObject`); the name-to-kind table is gone, and every
  archive is stamped when it is written. An archive's `method` is its step's name (`hdmd`, `sindy`),
  the same as `data_object.produced_by.method`. Readers check kinds and contents instead of
  method names, and the Viewer catalogue classifies by kind. Fixed: the DMDc/EDMDc fits are
  `dynamical_model`s, `specrkhs` output is a `report`, history transforms are `coordinate_map`s, the
  mode-selection K-ROM is a `koopman_model`, the validated K-ROM is filed and registered, and H-DMD's
  saved Hankel matrix (one builder with `hankel_matrix`) can be reread with `hankel_archive`.
  `DataObject` and `TimeSeriesRecord` moved to the foundation library. Old K-ROM layouts are no
  longer recognized by the catalogue.
- **SINDy adds representations to existing eigenfunctions.** SINDy accepts eigenvalues, a spectrum,
  eigenfunctions, a K-ROM, or training data alone. Given eigenfunctions (H-DMD → SINDy), it fits a
  polynomial anchored to their values, calibrates its scale, records the agreement per mode, and
  publishes the same eigenfunctions with the polynomial added: one object, three representations
  (`polynomial`, the default; `interpolation`; `time-delay`). It extends H-DMD's object by
  reference, copying nothing. Given training data alone, it also finds the eigenvalues (Kaiser,
  Kutz & Brunton 2021, Algorithm 1). Representations now have unique names. `krom_extract` takes
  `eigenfunction_representation`, and a time-delay K-ROM is refused. Earlier SINDy archives still
  read. H-DMD → SINDy experiments now produce extensions, so their SINDy stage results change.
- **One eigenfunction, all its representations.** An `Observable` can hold several named
  representations (`withRepresentation`, `as`, `representationNames`); the first is its default.
  `Eigenfunctions` (formerly `EigenfunctionSet`, the in-memory eigenfunctions object) holds named
  `FunctionRepresentation`s directly, and `eigenfunctions.eigenfunction(j)` returns mode j with every
  representation. The wrappers `EigenfunctionRepresentation`, `SharedRepresentation` and
  `WindowMapRepresentation` are gone: H-DMD's window map is an ordinary expansion on the window
  domain (`windowMapFromModes`). `readEigenfunctionSet`/`writeEigenfunctionSet` are now
  `readEigenfunctions`/`writeEigenfunctions`. Archives are unchanged.
- **Stage reuse checks the pipeline.** An experiment reuses a stage only when the same pipeline
  computed it: the manifest records each stage's `pipeline`, a SHA-256 over the running DynSysLab
  binaries. After a rebuild, rerunning an experiment recomputes it and shows the change. Before
  this, an identical job reused results from older code.
- **Staged studies are experiments.** The pipeline is DynSysLab's modules and data objects; a job
  that chains stages into a study is an *experiment* that uses it. The job kind `"pipeline"` is now
  `"experiment"` (the old kind is refused with a message to rename it). Runs record
  `archives/campaigns/experiments/<label>__<utc>.experiment.json` (`dynsyslab.experiment/v1`), and
  stage reuse reads only those records, so the first run of an existing experiment recomputes its
  stages. The examples moved to `examples/native/experiments/`, the guide to
  `docs/architecture/EXPERIMENTS.md` and the report tool to `tools/experiment_report.py`.
- **Hankel windows are causal by default.** `window_alignment` now defaults to `"end"` for the
  legacy keys (`matrix_size`, `sampling_window`) as well as the `window` object: a window is
  labelled by its newest sample, so an eigenfunction's value at time t uses only history. Jobs that
  relied on the old legacy default, `"start"`, change their time labels; give `"window_alignment":
  "start"` to keep them.
- The Viewer's phase-plane view names a window-map eigenfunction "time-delay". Several runs of
  one observable overlay on one phase plane (`--compare-source`). Each keeps its domain colouring,
  brightness uses one modulus scale for all runs, and the legend names no runs. Training runs are
  drawn bolder than test runs, from the trajectory's recorded data role.
- Every colour plot has a vertical colour bar right of the plot (time, scalar values, or phase from
  −π to π). Phase portraits mark each initial condition with an open circle labelled with its
  coordinates, and verified equilibria with filled circles; crowded labels move to a clear row.

## 0.9.0 — 2026-11-25

A maintenance release that brings the public tree up to date before a larger release. It contains
no data packs. **Archive formats changed**: eigenfunction archives written by 0.8 are refused with a
message to regenerate them.

**Archives hold data objects.** Each archive a processing step writes is one data object (see
`docs/architecture/DATA_OBJECTS.md`). It carries a `data_object` envelope: its kind, and the
method, settings and inputs (with SHA-256) that produced it. Archives are filed by kind under
`objects/<kind>/`, not by method under `derived/`.

- H-DMD publishes two objects. The eigenfunctions object holds the spectrum and stand-alone
  eigenfunctions; each eigenfunction has its own window-map row and the shared interpolation. The
  reconstructions object holds readouts written over those eigenfunctions. H-DMD copies none of its
  input.
- SINDy, DMD, EDMD and `eigenfunction_expansion` publish eigenfunctions objects. SINDy copies no
  training data.
- `krom_extract` and `control_regression` assemble a K-ROM from eigenfunctions and the
  reconstructions named by `reconstructions`.
- Pipelines can reference `${stage.object:KIND}`. `${stage.archive}` names a method's primary
  object.

**One interpolation framework for every observable.** `core::interpolateSamples` builds an
interpolation from the samples' full states, found through the series' origin and mapped through
the domain's state map (the full state by default). Each observable keeps its own interpolant. The
domain belongs to the eigenfunction; the K-ROM loader never re-domains.

**Observables along time series.** `Observable::evaluate(TimeSeries)` returns a time series, and
eigenfunctions inherit it. A domain can be a series window, so a window-map eigenfunction evaluates
new windows without the method that made it. `coordinate_transform` with `kind: observable` accepts
an `eigenfunction`.

**Coordinate changes store a record, not copies.** Reading one replays it from its digest-checked
source. `dynsyslab-cli materialize` writes a self-contained copy.

**Viewer.**
- The "Observable on the phase plane" view shows an observable's values along a trajectory,
  domain-coloured.
- Viewer shows composed objects, such as eigenfunctions with their reconstructions.
- K-ROM training states are found through references instead of copies.
- Also new: domain fields with domain colouring, 3-D slices, and an animation player (toolbar and
  `DynSysLabViewerCli animate`).

**Also new.**
- The system eigenfunction library.
- Domain grids and coordinate maps: pull-back, push-forward, round trip and fold set.
- Time-series crop, resample, spectrum and window histories.
- Redesigned architecture diagrams.
- I/O-delay control models.

## 0.8.1 — 2026-11-23

First published build of the 0.8 line; the 0.8.0 tag failed its release gate and was never released.

- Data packs keep exact bytes on Windows checkouts, so their manifests validate.
- Public documentation no longer links to private-only reports.

## 0.8.0 — 2026-11-23

**Data packs: version-pinned job files that regenerate published results offline.** See
`docs/DATA_PACKS.md`.

- Job kinds: `job_group` (child job files, dependency order, symbolic archive links, resume ledger,
  reference-counted cleanup, free-space floor) and `viewer_figure` (headless Viewer CLI render).
- Post-processing: `krom_recenter`, `krom_readout`, `reference_signal`, `control_score`, `figure_dataset`.
- `dynsyslab-cli datapack inspect|validate|plan|run|verify|seal|export|trace|rehash`.
- Archives record the resolved job, version, source commit and build identity (`run_provenance`).
- **Changes results:** the Hankel basis start matrix now uses a compiler-independent normal stream
  (`mt19937_64+as241-inverse-cdf/v1`; Wichura, Applied Statistics 37(3), 1988), so history-coordinate
  (xi) results can differ from earlier releases.

**Koopman output feedback (KLQG) away from the RPE.** Upgrades made during the 2026-11-20 KLQG study
of classical systems, so a K-ROM can be identified around an operating point and used by KLQE -> KLQR:

- `dmdc` / `edmdc`: `time_window` and `state_window` (`[[low, high], ...]` per snapshot component)
  keep only snapshot pairs whose two snapshots lie inside both windows, so a fit can be restricted to
  the neighbourhood of a target (for example an unstable equilibrium). `available_pairs` is recorded
  beside `pairs`. A window that keeps fewer than two pairs is an error.
- `edmdc`: `export_krom: true` also publishes the eigenfunction bank as a standard
  `koopman-model/v2` K-ROM (`derived/koopman-edmdc-krom`), with the fitted (windowed) training states,
  their eigenfunction values and a per-mode `mode_consistency` (relative one-step residual including
  the modal input term, in the spirit of ResDMD: Colbrook & Townsend, Comm. Pure Appl. Math. 77, 2024). `krom_extract`, `input_map`, KLQE and KLQR then use it directly.
- `krom_extract`: `mode_selection: {"rule": "principal", "target_state": [...]}` selects the principal
  eigenfunctions of an operating point: modes whose gradients at the target are independent, the first
  pick being the most consistent growing mode. Products and harmonics of selected eigenfunctions (zero
  gradient at the target) are never selected; at an unstable target they make the lifted (A, B)
  unstabilizable for a constant input map. `max_residual` (default 0.3) sets the consistency filter.
  Principal eigenfunctions follow Mauroy & Mezić (IEEE TAC 61(11), 2016) and Kvalheim & Revzen
  (Physica D 425, 2021).
- `input_map`: `state_window` restricts the B_psi regression to forced samples inside a state box;
  each run of consecutive inside samples is its own record.

## 0.7.0 — 2026-11-19

**DynSysLab Hub: a plain chat session greets you.**

- `dynsyslab-cli hub`: the DynSysLab greeting. On the first login after an install (tracked per
  version in `%LOCALAPPDATA%\DynSysLab\hub.json`) it includes the welcome and an overview of the
  suite and its architecture; every time it ends with "What would you like to do?" and numbered
  options. `--format json`; `--peek` does not record a login.
- `dynsyslab-cli mcp`: a Model Context Protocol server (stdio) for Claude Code, Codex and other
  agents. Its instructions open the Hub at the start of a DynSysLab conversation; tools: `hub`,
  `quickstart`, `list_systems`, `doctor`, `validate_job`, `plan_job`, `run_job`, `fourier`,
  `render_figure` (returns the PNG); the `hub` prompt is the same greeting as a slash command.
- `dynsyslab-cli agent-setup [--remove]`: registers the MCP server with Claude Code
  (`claude mcp add --scope user`, including the copy bundled with the Claude desktop app) and Codex
  (`codex mcp add`, or `~/.codex/config.toml`), adds a Claude Code SessionStart hook
  (`dynsyslab-cli hub --hook`: greets on the first login after an install and in the DynSysLab
  workspace, silent elsewhere), and writes `AGENTS.md`, `CLAUDE.md` and `.dynsyslab-workspace`
  into the workspace (`Documents\DynSysLab`). `--remove` undoes all of it and keeps entries it did
  not write.
- `install.ps1` runs `agent-setup` after installing (`-NoAgentSetup` skips it), then `quickstart`.
  `release-install.json` adds `workspace` and `hub_command`.

**Data policy: DynSysLab ships no solver output.** The release and the public repository contain
settings, parameters, schemas and instructions only; every shipped example generates its own
data and runs with an empty archive folder; numerical results live only in `archives/`.

- Converted to self-generating pipelines (same parameter values, data solved by a first stage):
  `examples/native/rpe-echo-history-koopman.json` (training and validation ring-downs),
  `pipelines/rpe-klqe/echo-to-state.json` (training and hold-out),
  `pipelines/rpe-coordinate-dynamics/study.json` (training and validation initial conditions),
  `pipelines/rpe-echo-jet-klqr-rediscovery/20kpa.json` (the 20 kPa, 100 kHz target orbit),
  `duffing-hdmd-sindy-postprocess.json` and `spectral-koopman-job.json` (their sources).
- Private development repository only (left out of the public export and the release with
  `export-ignore` in `.gitattributes`, which packaging reads too): `examples/native/case-studies/`
  (records of past studies, including `tuning-results.jsonl` and the fitted drive in
  `forced/hard.json`), `examples/duffing-minimal-exact-klqr-transfer-release/`, the mode-selection
  pools `pipelines/rpe-echo-mode-selection/{echo-pool,hdmd-pool,range-pool}.json` (they need
  derived K-ROMs and closed-loop runs), `docs/reports/`, `docs/notes/` (including the controller
  diagnostics JSON), `docs/case-studies/`, the local asset pointers, the RPE isolation SOP, the
  August architecture audit, `tools/analyze_rpe_echo_jet_nonlinear_sine.py`, two `scripts/` that
  read archived runs and the `rpe-successful-control` Viewer focus profile. The docs index lists
  them in the private `docs/STUDY_RECORDS.md`.
- Removed `docs/case-studies/assets/viewer-insets-2026-11-15/*.png`; `.gitignore` covers
  `/docs/case-studies/**/assets/` and `/docs/**/assets/*.png`.
- Release gate `tools/Test-ReleaseContents.ps1` (repository and package, in both workflows) fails on
  `archives/(solutions|derived|campaigns|hierarchies)/` paths, `.npz .npy .mat .h5 .parquet`,
  PNG/JPG outside the application icons, `.jsonl`, and text naming an archived run.
- The release install test validates and plans every shipped example on a fresh install with an
  empty archive folder and runs every one that finishes within 5 minutes
  (`examples/native/long-running.json` lists the longer RPE campaigns).

**CLI output paths.**

- CLI output paths: `run --progress progress.jsonl` (a bare file name) no longer fails with
  `create_directories: ... ""`. `--progress` and `--archive-root` resolve against the current
  directory when parsed; missing parent folders are created; output paths are checked after
  job validation and before any stage runs. Path failures are `dynsyslab.cli-error/v1` JSON
  naming the option and the resolved path (every CLI error is now that JSON). Progress and
  manifest writers, `coordinate-inverse` outputs and `DynSysLabViewerCli --output` share one
  helper (`core::prepareOutputFile`).

## 0.6.2 — 2026-11-19

- `dynsyslab-cli quickstart`: the first run as one command. It prints the welcome and
  overview, runs the bundled examples (Duffing double well, Lorenz 1963), reports each run
  (samples, solver steps, dominant frequency, final state, archive) and Viewer CLI figures as
  Markdown (`--format json` for tools), and ends with things to try next. No window opens.
- Installer: runs `quickstart` at the end (`-NoQuickstart` skips it) and no longer addresses
  agents in its output; `release-install.json` records `version`, `cli`, `welcome_document`,
  `archive_root` and `quickstart_command`.
- Release notes start with an "Install and run" procedure, generated from
  `.github/release-notes-template.md` by the release workflow.
- Docs: `AGENT_WELCOME.md` is plain user-facing content; INSTALL describes install and run as
  three commands. The release install test checks the first-run output, that no desktop
  application starts, repeated runs and a long working directory.

## 0.6.1 — 2026-11-19

- CLI: without `--archive-root`, results go to the archive folder the installer configured
  (`runtime.json`), or `<checkout>/archives` from a source build, never the working
  directory; `doctor` reports the folder and its source. `<command> --help` prints usage.
- Archives: runs in the same second get distinct names, manifests and batch identities
  (`...Z-2.npz`) instead of replacing one another; archive and manifest paths past the
  Windows 260-character limit work; a failed publication leaves no result without its
  manifest.
- Installer: never starts the applications; it ends with DynSysLab's welcome and overview,
  which agents present in the chat after installing.
- Source: personal absolute paths removed from tracked case-study files.

## 0.6.0 — 2026-11-19

- Classical linear-systems toolkit: gramians, balanced truncation, structure, LQG,
  transfer functions and Bode data, loop margins (classical, disk, sensitivity) for LQR,
  Kalman, LQG and loop-transfer-recovery loops; Viewer Bode, Nyquist, loop Bode and
  sensitivity views.
- K-ROM observability measures: empirical (nonlinear) observability gramians along
  trajectories, readout observability, obsv in discrete modal coordinates, and
  per-eigenfunction observability with Cramér–Rao and KLQE bounds.
- Estimation and control: Estimator module with echo-only KLQE, `estimated_state`
  feedback for any controller, shadow KLQE → KLQR runs (`applied_controller`), PID and
  LQI components with KLQR adapters, KLQE process covariance shaped from K-ROM residuals
  or the input direction, balanced-truncation KLQE/KLQR.
- Modelling: `mode_selection` for eigenfunction subsets, smooth polynomial fits of
  scattered eigenfunctions, offline control-target lifting, noise-robust numerical
  differentiation, deterministic pipeline jobs with plug-and-play inputs.
- Solver: `on_failure: "truncate"` archives the computed part of a failed run.
- Viewer and its CLI: archive figures without scripts, comparisons, time windows,
  spectra, stem plots with open-circle tips, integer index ticks, 3-D stem plots, mode weights.
- Agent front end: a first-run welcome and overview (`docs/AGENT_WELCOME.md`) for
  Claude Code, Codex and other agents; release now also attaches the Python client wheel.

## 0.5.2 — 2026-11-04

- Restored Python 3.10 compatibility in the optional reference HTML renderer.
- Made archive-discovery tests compare resolved Windows paths, including hosted
  runner short-path aliases.
- Replaced a machine-specific report link with its declared local-asset pointer,
  preserving the source-only public distribution.

## 0.5.1 — 2026-11-04

- Fixed the extension test build dependency so clean native release builds include
  the runtime-loaded test DLL instead of relying on a previous local build.
- Publish release downloads only after the ZIP, checksum, and installer have all
  uploaded, and avoid duplicating the suite build for the same tagged commit.

## 0.5.0 — 2026-11-04

- Added native DMDc and fourth-order-default EDMDc, manual polynomial
  eigenfunction construction, explicit continuous/discrete spectra, and
  separate training/validation dataset references.
- Established immutable echo-history transforms and reusable basis/projection
  stages, coordinate-driven control and estimation, model/map identities, and
  physical-parameter compatibility checks while retaining the feedback laws.
- Added true interactive 3-D Viewer plots, repaired mathematical axis labels,
  and improved eigenfunction domain/time-history composition.
- Added standard Duffing force and pendulum torque observables.
- Added a checksum-verified prebuilt Windows installer, release packaging,
  bundled first-run examples, and instructions discoverable by repository name.
- Kept generated scientific plots, PDF exports, and design-source graphics
  local, recording pointers and hashes instead of including them in the current
  source checkout. Historical Git commits remain unchanged.

- Added a Python-free, read-only archive audit that reports repeated plans and
  byte-verified exact solution duplicates, and separated the operations DLL from
  the scientific core link graph so archive/job edits do not invalidate Viewer
  or workflow builds.
- Standardized the compiled job queue on versioned JSON responses and added
  explicit cancellation, making submit/list/status/recover/run-next suitable for
  native UI and automation clients without console-text parsing.
- Routed the optional Python compute CLI through the ABI-versioned compiled
  workflow service by default, retaining the former Python executor only as an
  explicit `python-reference` parity backend.
- Added Python-free workflow planning for ODE, delay, lattice, and PDE jobs,
  including hierarchy counts and storage estimates, and made native planning
  the desktop and optional Python CLI default.
- Made the public Python compute API delegate to the native workflow and
  renamed the former implementation as an explicit reference-only backend.
- Standardized DDE, lattice, PDE, and ODE solution metadata so every campaign
  trajectory carries its campaign ID, kind, point index, hierarchy path, and
  controller configuration directly.

This project follows [Semantic Versioning](https://semver.org/).

## 0.10.0 — 2026-11-26

- Consolidated the Solver's physical parameters, dimensionless groups, and
  derived scales into one divided, vertically scrollable parameter book, and
  promoted **Open Viewer** to a context-free global workbench action. Parameter
  values now edit exclusively in place and round-trip decimal, `e`, rendered
  superscript, and TeX-style scientific notation. The parameter book now uses a
  client-drawn blue-and-black ornamental scrollbar instead of Windows chrome.
- Moved controller editing out of the System page. Uncontrolled systems now
  expose a compact **+ add control** action; controlled systems expose separate
  System and Control folder tabs connected to a framed editor. Solver/execution
  settings now remain in an independent, job-owned lower region while Batch,
  System, Cluster, and Trajectory selection replaces only the upper editor.
  The lower region remains enabled and unchanged at every tree level, and its
  execution contract is broadcast to every System only when the job is
  serialized for planning, execution, queueing, or saving. Viewer now
  routes data-tree selections only to native payload views,
  so selecting archived data can no longer launch Visual Studio through a
  Windows file association.
- Corrected the folder-tab chrome so its frame is painted behind the scientific
  controls instead of occupying an overlapping child window. Parameter and
  Control pages remain unobstructed, and tabs use the requested rounded-leading,
  diagonal-trailing orientation.
- Aligned Viewer's completed-solve navigator with the Solver's exact Batch →
  System → Cluster → Trajectory hierarchy. Campaign/free/forced identity is now
  metadata rather than an intervening tree level, live archives replace stale
  bundled snapshots at launch, and legacy hierarchy-v1 NPZ records remain
  readable without migration.
- Added compiled Solver UI surfaces for the durable native job queue and archive
  maintenance. Jobs can be submitted, inspected, run, cancelled, and recovered
  without Python; archive audit and deduplication retain scoped dry runs,
  confirmation, reference-safety checks, and recoverable moves.
- Centralized queued execution in a reusable native workflow service shared by
  the desktop app and CLI, with throttled cancellation polling so adaptive RHS
  and controller evaluation do not acquire a database query per step.
- Added a machine-readable native UI parity ledger and release gate covering
  Solver, operations, Post-processor, and Viewer workflows, with source and
  regression evidence for every retained human capability.
- Added paged native Viewer dashboards for registered scalar-observable time
  histories and two-state phase-plane heat maps, plus initial/final lattice
  configuration views. Corrected KLQE routing so state time/phase requests are
  not masked by the same archive's observability matrices.

- Added a native system coordinate-scaling contract and enforced it for
  prescribed and built-in forcing. RPE, Marmottant, and Reddy--Szeri waveform/pulse
  pressure, Hz, and time settings now convert to the same nondimensional
  coordinates used by their dynamics; multitone waveforms and explicit
  model-coordinate overrides are supported. Solution archives expose control
  units, physical scales, time scales, and controller-setting provenance for
  Viewer.

- Added native observability analysis through the classical block matrix,
  finite discrete and continuous Gramians, and a stable infinite-horizon
  Lyapunov solve. Derived archives retain the Gramian, ordered observable
  directions and strengths, rank, conditioning, effective rank, and method
  provenance for Viewer and KLQE workflows.

- Added native classical state-space LQR, sampled local SDRE-style LQR, PID,
  and finite-horizon MPC beside the existing KLQR/KMPC family. Added exact
  sampled controller clocks for fixed and BDF integration, while preserving
  continuous adaptive-RHS `B_Psi(x)` and Riccati recomputation as the KLQR
  default. Controller-family/clock provenance is archived and exposed in the
  compiled CLI and Solver UI.

- Added Python-free native Mackey--Glass DDE and 2-D/3-D Ising plus 2-D Potts
  lattice workflows, each in an independently compiled DLL with canonical
  archives, system-family metadata, progress, and installed-package gates.
- Added an independently compiled native structured-field PDE engine and 1-D
  heat-equation workflow, including stability/resource gates, field ensembles,
  canonical archives, campaigns, and native Viewer space-time plots.
- Added deterministic multidimensional PDE partition plans, boundary-aware
  ghost regions, bounded local worker execution, and serial/partitioned parity
  gates to the independently compiled PDE module.
- Generalized native cartesian campaigns across ODE, DDE, and lattice solves,
  including system-parameter and indexed-array axes, monotonic aggregate
  progress, and correct free-versus-forced Viewer modifiers.
- Corrected the retained Python Potts energy observable to count both positive
  lattice bond directions, matching its Metropolis Hamiltonian and the native
  implementation.
- Completed the suite architecture remediation: all maintained Python and
  native sources are at or below 500 lines, static package cycles and measured
  boundary violations are zero, and the strict audit enforces a 70% outward
  public-documentation floor.
- Split Viewer rendering, JobManager services, Duffing bilinear search, KROM
  capabilities, and the remaining preferred-size scientific modules behind
  compatible façades and versioned contracts.
- Added neutral analysis-data, spectral, persistence, controlled-data,
  coordination, and estimation seams to remove reverse package dependencies.
- Generalized KROM training-domain planning and screening across registered
  systems while retaining RPE as a convenience preset.
- Added a low-overhead native Solver progress bar driven by existing throttled
  heartbeat and hierarchy signals.
- Added a shared native UI-support library and Help/About diagnostics for the
  exact project, archive, UI, and schema versions.
- Expanded the `dynsyslab` front door to solve, post-process, archive, jobs,
  estimation, and generic KROM-training workflows.
- Retired one-off parity/rerun scripts whose evidence is already retained, and
  documented the lifecycle boundary for reusable research tools.
- Added Python-version, installed-wheel, sdist, strict-audit, and native-UI CI
  gates; fixed the wheel to include the compute workbench and exclude runtime
  archive records.

- Added first-class state observables with analytic/explicit numerical
  Jacobians, plus validated Koopman observable reconstruction matrices `C`.
- KROMs can now retain exact state-dependent, fitted bilinear, and fitted
  constant control-input representations simultaneously; KLQR/KMPC selects
  and archives the representation explicitly.
- Added typed controlled-trajectory ensembles, Korda--Mezic multi-step output
  regression for a constant lifted `B`, continuous/discrete conversion, and
  continuous bilinear lifted-residual regression.
- Added the retained Duffing scalar-H-DMD/full-state-SINDy SOP, exact reference
  IC table, controlled fixed-RK4 reproduction with explicit source-input
  scaling, and the accepted minimal exact-KLQR transfer/release example.
- Added explicit automatic, sampled, and continuous-RHS controller evaluation
  policies. Continuous mode rejects stateful plug-ins and separates its full
  internal evaluation tape from the accepted-state control series.
- Replaced the floating sample clock with integer ticks and made controller
  call logs record actual evaluations rather than every held-command reuse.
- Added a reproducible, bounded feedback-only RPE/KLQR policy diagnostic CLI.
- Corrected the default RPE input to physical external acoustic pressure, where
  positive pressure compresses the bubble, across dimensional, dimensionless,
  Jacobian, KROM, and native-adapter paths.
- Added an explicit legacy input convention for old archive reconstruction and
  provenance-preserving analytic-KROM control-system rebinding.
- Added fast grouped polynomial KROM observability selection, immutable CLI
  publication, and coefficient-evaluated subset values that avoid loading full
  eigenfunction matrices.
- Added KROM training-domain reports and default error gates for out-of-domain
  Koopman LQR/MPC state or target evaluation.
- Added first-class affine state-observation maps with explicit real/imaginary
  lifted coordinates, held-out validation thresholds, immutable archive
  publication, extraction invalidation, and independent reconstruction
  capability gates.
- Added vectorized polynomial observation-map fitting and a dry-run-first RPE
  KROM training-domain planner derived from canonical target envelopes, with
  dimensionless/physical boundary provenance and a mandatory screening gate.
- Added a non-persistent canonical ODE-kernel boundary for bounded diagnostics,
  target-path-aware RPE campaign screening, content-addressed screening
  records, filtered candidate reporting, and a hard publication gate.
- Added provenance-preserving KROM extraction by retained index or exact
  eigenvalue/eigenfunction, with default conjugate-dual expansion, independent
  spectral copies, constant-input row restriction, and independent closed
  bilinear principal restriction over the selected eigenfunction coordinates.
  Extracted KROMs never retain or evaluate through a parent KROM.
- Added executable KROM archive loading and immutable subset reservation with
  dictionary, coordinate, preprocessing, and source-lineage preservation.
- Koopman LQR/MPC now lift canonical state-space targets internally while
  archiving a physical-state display target; dimensionless solves convert the
  controller time/state boundary explicitly.
- Added compact Koopman-controller archive metadata that avoids traversing the
  cyclic KROM/dual graph, and made controller sample periods consistently use
  the public physical-time solver boundary.
- Added optional, provenance-recorded physical input saturation to KLQR so
  long controlled RPE evaluations can enforce explicit pressure bounds.
- Added immutable canonical harmonic RPE control targets with analytic radius
  and radial-velocity references.
- Added a small-amplitude, equilibrium-start multisine RPE target for safe
  long-horizon controller evaluation without target-induced bubble collapse.
- Enforced physical equilibrium `(R0, 0)` as the initial condition for every
  controlled RPE solve, rejecting request- and system-level overrides.
- Controlled solves now archive target histories and exact controller-call
  logs alongside the existing solution-aligned control history.
- Viewer recognizes controlled solution archives, overlays the target as a
  dashed red state/phase trace, and displays actual control histories in
  separate time-series panels.
- Viewer now displays archived RPE pressure histories as `p_c/P0` when the
  pressure scale is available, keeps the physical Pa archive untouched, and
  uses full-width horizontal legends/control panels to avoid squeezed plots.
- Added an explicit `auto`/`python`/`native` numerical execution policy and
  backend provenance to solver results.
- Added a separate optional `dynsyslab-native` C++17 wheel with pybind11
  bindings for single and batched Duffing/van der Pol Euler and RK4 kernels.
- Added reference/native numerical parity tests, native capability discovery,
  clear no-fallback behavior for explicit native requests, and cross-platform
  cibuildwheel CI.
- Added a versioned benchmark CLI, runtime/SIMD fingerprints, and same-runtime
  performance admission/regression gates.
- Retained the compiler-free Python/SciPy wheel and reference execution path.
- Extracted one shared result lifecycle so scalar and native-batched hierarchy
  solves preserve identical interpolation, archives, Viewer notifications,
  postprocessors, telemetry, and failure handling.
- Added single-call native cluster integration while retaining one canonical
  archive per trajectory and fixed hierarchy manifests to honor configured
  archive roots.
- Added Job resource-to-thread-pool limits to prevent BLAS/OpenMP
  oversubscription in serial and multi-process execution.
- Added autonomous KROM rollout and reconstruction with a vectorized NumPy
  reference; retained the slower comparison C++ kernel as explicit-only.
- Added an optional official SUNDIALS/CVODE adaptive backend, version and
  algorithm provenance, and cross-platform optional-backend CI.
- Added an explicit native 2-D Ising kernel with recorded PRNG semantics; auto
  retains the established NumPy stream because stochastic parity is not
  bitwise.
- Added within-run relative performance admission gates.
- Added a coordinate-explicit dimensionless Rayleigh--Plesset Euler/RK4 kernel
  to native 0.2.0, including natural-period/pressure-driver scaling, Python and
  end-to-end parity tests, model capability provenance, and a representative
  25,000-step performance gate.
- Consolidated pooled-trajectory Hankel DMD onto the shared SVD/rank/resource
  kernel, exposed the same SVD driver and tolerance controls, and recorded
  explicit no-cross-boundary shifted-pair provenance.
- Fixed autonomous KROM construction so unactuated plug-in systems can evolve
  and reconstruct without being forced to provide a control input matrix.
- Added an explicit, provenance-recorded H-DMD SVD thread limit and structured
  BLAS thread-pool benchmark fingerprints; the default continues to inherit
  caller/Job resources because optimal threading is hardware- and shape-specific.
- Added a separate reduced-eigendecomposition thread limit after exact
  2,000-mode operator benchmarks showed a different thread optimum from SVD.
- Added native adapter/binary version-skew gating so `auto` falls back instead
  of dispatching dimensionless RPE into an older 0.1 extension; legacy Duffing
  and van der Pol capability remains recognized.
- Added consistent `python -m` entry points for performance, post-processing,
  solver diagnostics, archive management, and the desktop GUI, backed by
  subprocess CLI smoke tests.
- Converted the public `solver` package into a lazy façade so importing request
  types or backend diagnostics no longer loads SciPy integration engines,
  archive sessions, hierarchy execution, DDE, PDE, and lattice pathways.
- Separated archive capability gateways from the archive-management façade and
  made SciPy interpolation lazy, so Viewer, solver, campaign, job, and
  post-processing imports no longer pull in auditing/storage machinery merely
  to obtain read/write authority.
- Converted the top-level post-processing package into a lazy façade: archive
  primitives import immediately, while PCA/POD, Koopman workflow orchestration,
  and SciPy resampling load only when requested.
- Converted `archiver` exports to lazy resolution so importing a read/write
  gateway no longer initializes audit or storage-management implementations.
- Converted the Viewer package façade to lazy exports so routing/API discovery
  no longer initializes plotting, sessions, NumPy arrays, or archive access.
- Converted the umbrella `dynsyslab` module to lazy subsystem/value exports,
  preserving its convenience API without coupling every import to all engines.
- Made the optional SUNDIALS extra's declared nanobind runtime dependency
  explicit and repaired the local environment so package consistency checks
  pass.
- Fixed fixed-step PDE Euler/RK4 dispatch and duplicate times at adaptive
  checkpoint segment boundaries.
- Extracted post-processing algorithm execution and derived-publication rules
  into closed Koopman and decomposition handler registries, leaving the
  processor responsible only for workflow ordering, source/coordinate policy,
  lineage, and timing.
- Added typed post-processing source resolution, analysis preparation, and
  per-trajectory workflow context; repeated attachments reuse one prepared
  coordinate view, invalid resampling controls fail explicitly, cyclic source
  graphs are rejected, and spectrum/archive lineage advances atomically.
- Added the conventional `PostprocessingPipeline` public API while retaining
  lowercase `processor` as a compatibility alias, and routed read-only planning
  through the same coordinate/resampling preparation contract as execution.
- Replaced mutable process-wide standard workflow defaults with the immutable
  named `TRAJECTORY_HDMD_SINDY_POLICY`; preset instances receive independent
  setting copies and propagate the policy name through descriptions, run
  summaries, and result attachment provenance.
- Added a typed complete-DMD linear-algebra backend boundary. The admitted
  SciPy/LAPACK path records its actual BLAS provider; an optional explicit-only
  PyTorch CUDA path keeps transfer, full `gesvd`, projection, eigendecomposition,
  and mode construction on-device with memory preflight and no silent fallback.
- Added backend discovery to diagnostics and `dynsyslab-postprocess backends`,
  `--linalg-backend` pipeline selection, and paired full-spectrum SciPy/CUDA
  benchmark cases for parity and performance admission.
- Made the standard H-DMD-to-SINDy policy publish coefficient-first SINDy
  archives. Polynomial eigenfunction sample arrays are now exact virtual arrays
  reconstructed lazily. Viewer shows the full spectrum and every retained KROM
  point while reconstructing only five dashboard modes by default; explicit
  display selection never truncates the model. Repeated Plotly coordinate arrays
  are stored once in the page payload. Generic
  archive calls keep their materialized-array default for compatibility, while
  the CLI exposes `--sindy-storage full` as an explicit override.
- Added archive-size planning and virtual-array contract tests. On the complete
  25,001-sample, 2,000-eigenfunction RPE result, the new payload measured
  459,218 bytes and 0.036 seconds to publish versus the prior 419,158,070-byte,
  24.30-second materialized result.
- Removed the same redundant matrix from the standard SINDy algorithm's live
  result: coefficient-first runs now defer training-value evaluation, avoiding
  a 25,001-by-2,000 complex allocation (about 763 MiB). Callable polynomial
  eigenfunctions and KROM behavior are unchanged, and full storage reconstructs
  the exact matrix when explicitly selected.
- Added a selectable lazy-eigenfunction reconstruction benchmark and
  `dynsyslab-benchmark --case NAME` / `--list-cases`, so focused backend and
  Viewer regressions no longer require running the entire benchmark suite.

## 0.1.0 — 2026-08-09

- Established the first version-controlled dynsyslab release.
- Added a durable agent-harness record and chat-snapshot policy.
- Added local historical chat archives with optional S3 mirroring.
