# Build speed

Why rebuilds were slow and wrong, what was changed, and how to keep them fast. Measured on the author's machine
(i7-1260U, 12 logical cores, 6 build jobs, Normal priority) on 2026-12-22 in a stream build
(`tools/streams/new.sh`, `tools/streams/build.sh`; see `PARALLEL_STREAMS.md`).

## 1. What a Viewer or UI edit rebuilds

The dependency direction is already right: `native/` (the core) and `workflow/` include no Viewer, UI or Workbench header
(`py -3.12 tools/build/layering-check.py` checks it), so **no edit under `viewer/`, `native_ui/` or `compute_workbench/`
recompiles a core or workflow library**. The 328 steps seen for `dynsyslab_compute` were all UI: that target is the whole
application (`DynSysLab.exe` = Workbench + the embedded Viewer), compiled from `compute_workbench/native`, `viewer/native`
and `native_ui`. The cost was in how widely those UI headers were included, in the link, and in the cache.

Ninja output of a Viewer-state edit (appending one declaration to `SweepFigure.hpp`, target
`dynsyslab_compute dynsyslab_viewer`; `tools/build/time-edit.sh`): 33 compile steps, every one in a UI target,
none in the core:

```
     23 dynsyslab_ui_support
      5 dynsyslab_viewer_services
      3 dynsyslab_viewer_workbench
      2 dynsyslab_viewer_interaction
```

## 2. Findings

| # | Finding | Evidence |
|---|---|---|
| 1 | **Ninja watched another worktree's headers.** On an sccache hit, sccache replays the compiler's `/showIncludes` notes of the worktree that first built the file. Ninja stored those absolute paths as the object's dependencies. | 17,773 of 30,697 recorded header dependencies of a fresh stream build pointed into `agent-a434…` and `stream-bifviewer`. After appending a line to `Model.hpp` in this worktree: `ninja: no work to do`. |
| 2 | **sccache's direct mode returned objects compiled against an older header.** | Two different appended declarations in `Model.hpp`, one `PlotScale.cpp.obj` rebuild each: both counted as cache hits. With `SCCACHE_DIRECT=false` the same edits missed and reverting hit. |
| 3 | **`SCCACHE_BASEDIRS` and `SCCACHE_DIRECT` are read by the server**, started by whichever client came first, and then served every worktree. | `sccache --show-stats` listed `Base directories: …/stream-bifviewer/` during another worktree's build. |
| 4 | **Linking cost more than a one-file compile.** `DynSysLab.exe` 18 s link plus 4 s vcpkg `applocal`, `DynSysLabViewer.exe` 15 s, with the default `/OPT:REF,ICF` and `/INCREMENTAL:NO`. | `.ninja_log`: a 17 s compile of `SweepPlotDraw.cpp` was followed by about 50 s of linking. |
| 5 | **A field added to `Figure` recompiled 217 files.** `Model.hpp` (268 translation units include it, 217 in the application targets) held about 100 plot fields and all sweep state, and the sweep stream adds fields most often. | `tools/build/include_fanout.py`; the probe below. |
| 6 | **The numerical and IO part of the sweep colouring was already in the core**; what the Viewer still owned was the plain data of the pipeline and the display cache. | `SweepColouring.cpp`, `SweepColourCache.cpp`. |

Findings 1 and 2 are the stale-object hazard of `PARALLEL_STREAMS.md` (S8, 2026-12-19): the objects were right for the
header's text at some time, and ninja either did not rebuild them or rebuilt them from stale cache entries.
`SCCACHE_RECACHE` hid it by overwriting entries; it is no longer needed.

## 3. What changed

1. **Compiler launcher** `tools/build/dsl_cc_launcher.cpp` (built once by `new.sh` into the main checkout's `build/`):
   runs `sccache cl.exe …` and rewrites each `Note: including file:` path that lies in a sibling worktree or the main
   checkout to the same relative file in this worktree. Ninja then records the right headers after hits too.
2. **One sccache server per worktree, in preprocessor mode** (`sccache_env` in `tools/streams/common.sh`:
   `SCCACHE_SERVER_PORT` from the worktree path, `SCCACHE_DIRECT=false`). Each server has its own `SCCACHE_BASEDIRS`, so
   worktrees still share hits, and the key is the preprocessed text, so a changed header always misses. All servers share the
   disk cache directory. The first build of a worktree under the new mode misses once (the keys of direct mode do not match)
   and refills the cache.
3. **Development link flags** for stream builds (`new.sh`): `/INCREMENTAL /OPT:NOREF /OPT:NOICF` for executables and DLLs.
   Release builds and the installer are untouched.
4. **`Figure` no longer carries the sweep state by value.** `SweepFigure.hpp` holds the sweep-only fields and types
   (`SweepFigure::SweepMode`, `Job`, `Run`, `Cascade`, `Curves`, `Lyapunov`, `sweepModes`, `sweepData`, …); a `Figure` owns one
   through `figure.sweep()` (a deep-copying `SweepFigureBox`, defined in `SweepFigure.cpp`; a const read of a figure
   that is not a sweep returns a shared empty value, a non-const access creates the state). A field added to
   `SweepFigure.hpp` recompiles the 33 files that use sweep state, not the 217 that use a `Figure`.
5. **Sweep colour data contract in the core**, `native/include/dynsyslab/core/SweepColourData.hpp` (version
   `kSweepColourDataVersion`, `native/src/SweepColourData.cpp`): `SweepOrbitRef`, `SweepOrbitColour`, `SweepColourMode`,
   `SweepColourSnapshot`, the label index (`IndexedSweepLabels`, `loadSweepLabelIndex`: one folder listing, six reader
   threads, process cache) and the display cache (`sweepColourSignature`, `readSweepColourCache`,
   `writeSweepColourCache`). `Figure::SweepMode` is `core::SweepColourMode`. The Viewer's `SweepColouring.cpp` only maps
   categories to palette colours and legends. Test: `dynsyslab_sweep_colour_data_tests`. The cache format and its file names
   are unchanged, so existing caches stay valid.
6. **Tools** (all in `tools/build/`):
   - `time-edit.sh STREAM FILE "TARGETS" [real|dry]`: `real` appends a one-line edit, rebuilds, prints wall time, compile and
     link steps, core objects, sccache hits and the steps per target, then restores the file; `dry` (seconds) lists the objects
     that record FILE as a dependency (`rebuild_set.py`, from `ninja -t deps`) without compiling.
   - `timing-suite.sh STREAM [real]`: the four standard probes with budgets on compile steps and a check that a UI edit
     rebuilds no object of `native/` or `workflow/`; exit 1 when broken. Steps are deterministic, wall time is not. The default
     `dry` mode takes under a minute and counts the test executables as well (a probe's budget is a little above its count):
     `SweepPlotDraw.cpp` 1, `SweepPlot.hpp` 22, `SweepFigure.hpp` 37, `Model.hpp` 276, core objects 0 each.
   - `sample_stacks.py PID`: the functions in which the busiest threads of a running program are (its header says how to link with
     symbols). Copy the core DLLs too when a program is measured outside its build folder.
   - `deps-check.sh STREAM [--repair]`: counts recorded dependencies that lie in another worktree; `--repair` reconfigures an
     old build with the launcher and rebuilds it once from the cache. `test-merge.sh` runs it for `mergefix`.
   - `include_fanout.py [--header NAME]`: how many translation units a header edit recompiles, by directory.
   - `layering-check.py`: the core includes no UI header.

## 4. Timings (before and after)

Edit = append one line, rebuild `dynsyslab_compute dynsyslab_viewer`. "Real" means the object text differs, so every
affected file really compiles (sccache misses).

| Edit | Before | After |
|---|---|---|
| a `.cpp` in `viewer/native` (`SweepPlotDraw.cpp`) | 65 s wall (17 s compile, 3 links) | **32 s** (1 compile, 3 links) |
| a sweep field (before: in `Model.hpp`; after: in `SweepFigure.hpp`) | 217 compile steps (575 s when every file really compiles, measured on the same set after the split) | **33 steps, 101 s** |
| `SweepPlot.hpp` | 19 steps, 59 s with cache hits | 19 steps, 76 s with real compiles |
| `Model.hpp` itself (a plot field) | 217 steps | 217 steps, 575 s real (unchanged: every plot file includes it) |
| a core header | recompiles the core | unchanged, by design (the UI depends on the core, not the reverse) |

The "before" wall times of header edits were taken in direct mode, where the "compiles" were served from stale cache entries
(finding 2), so they understate the real cost; step counts are the comparable figure. A header edit in a worktree whose
dependencies pointed at another worktree could also rebuild nothing at all (finding 1). A clean worktree's first build is 1,201 steps,
mostly cache hits; the cache is shared by all worktrees.

## 5. Rules that keep it fast

- UI code never goes into `native/` or `workflow/`; the core never includes a Viewer, UI or Workbench header
  (`layering-check.py`). Computation that a drawing routine needs is a core function behind a small versioned header
  (`SweepColourData.hpp` is the pattern), and the Viewer maps its result to pixels.
- A header that many files include (`Model.hpp`, `PlotCanvas.hpp`, `Theme.hpp`, `Json.hpp`) should change rarely. State only
  one feature uses goes in that feature's header (`SweepFigure.hpp`), reached through an accessor, not as a member of `Figure`.
  Check a new header with `include_fanout.py --header NAME`.
- Prefer a forward declaration and `std::shared_ptr` or a pointer to an included type in headers; include the definition in the
  `.cpp`.
- Run `bash tools/build/timing-suite.sh <stream>` after changing a widely included header (and `py -3.12
  tools/build/layering-check.py`); a broken budget means a header gained dependents.
- Interface work: turn the fast mode on (below). Unity chunks are not used.

### The interface loop

```bash
bash tools/build/ui-loop.sh STREAM on                          # compile the interface for fast edits
bash tools/build/ui-loop.sh STREAM workbench sweep_plot --run  # build, run the matching tests, open a copy
bash tools/build/ui-loop.sh STREAM off                         # before an install
```

`on` sets `DYNSYSLAB_DEV_UI` (`cmake/DevUi.cmake`): no optimisation, one precompiled header of system headers, for the interface
only; the core and its tests are the ordinary build. `cmake --install` refuses such a build. sccache cannot keep objects that
use a precompiled header, so the first build after switching compiles the interface once (about 160 s) and the ordinary build
comes back from the cache.

| One edit of (2026-12-23, `time-edit.sh`, target `dynsyslab_compute`) | before | ordinary build now | fast mode |
|---|---|---|---|
| `WorkbenchPages.cpp` | 25 s | 17 s | 8 s |
| `SweepPlotDraw.cpp` | 36 s | 26 s | 12 s |
| `SweepPlot.hpp` (26 files) | 98 s | | 29 s |
| `Model.hpp` (228 files) | 516 s | | about 145 s |
| all 334 test programs linked again | 350 s | 84 s | |

Two costs were paid by every build and are gone: `vcvars64.bat` (about 5 s; `compiler_env` in `tools/streams/common.sh` writes its
variables to `build/compiler-env.bat` once per compiler version), and for each test program a PowerShell search for DLLs that
the libraries had already put in place, with a second, incremental link (`native/cmake/TestPrograms.cmake`).

`tools/build/install-local.ps1` installs a build beside the earlier ones and moves the taskbar link; `tools/build/settings-check.py`
compares the names of the job defaults in the code with `resources/settings/job-defaults.json`.

## 6. Open

- `Model.hpp` still holds `Figure`, `Trace` and `Payload`; splitting the catalogue types and the payload from the plot types
  would cut the 217 further, but every plot file needs `Figure`, so the gain is for edits to the catalogue and payload parts only.
- `native_ui/CMakeLists.txt` compiles Viewer sources into `dynsyslab_ui_support`, `dynsyslab_viewer_interaction` and
  `dynsyslab_viewer_services`. A one-file edit relinks three static libraries and two executables; making the Viewer a DLL
  would remove the executable relink but changes the packaging, so it is not done here.
- The rest of the sweep payload (`SweepPayload.cpp`: the figure assembly) and the attractor-identity palette in
  `SweepColouring.cpp` still mix data and presentation; the next candidates for the same contract.
