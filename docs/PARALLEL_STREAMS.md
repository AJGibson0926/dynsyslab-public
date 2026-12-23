# Parallel streams in DynSysLab

How to run several research or code streams at once (subagents or sessions that edit code, build,
or run long computations) without build-lock fights, broken shared builds or wasted tokens. The
tools are in `tools/streams/` (bash scripts; from PowerShell run them as `bash tools/streams/<script>.sh`, with Git for
Windows' bash). They work the same for Claude Code and Codex.

This procedure exists because one shared working tree, one build directory and eight writers cost
hours on 2026-12-10:
- the build lock served waiters in no order, and a killed build left a stale lock behind;
- every CMake edit re-ran vcpkg's install step, which took about 11 minutes, and its helpers ran at
  Idle priority and were starved by the sweeps;
- one stream's half-written code broke everyone's configure;
- a query run from the shared `bin` locked its DLLs, so every link failed;
- the coordinator polled builds by hand and restarted agents that had handed back early.

## 1. Plan the streams
- **A finish line for each stream:** a named deliverable, tests, a FINDINGS.md, and a commit on its
  own branch. An analysis-only stream needs no worktree.
- **Budget the machine.** Check it first with `Get-CimInstance Win32_Processor`. The author's
  machine is an i7-1260U: 15 W, with 2 performance and 8 efficiency cores.
  - bulk runs (sweeps): at most half the logical cores (6 of 12 here), at BelowNormal priority, never High;
  - each research run: at most 2 threads, at Normal priority;
  - builds: 6 jobs at Normal priority (`build.sh` sets both), compiled through sccache.
- **2–4 streams at a time,** not 8. More streams mean more hand-backs, messages and coordinator
  context than the parallelism gains.

## 2. One worktree and build directory per code stream
```
bash tools/streams/new.sh <name>        # .claude/worktrees/stream-<name>, branch stream/<name>, build dir build/sf
bash tools/streams/reuse.sh <name> <old> # small fix: take over finished stream <old>'s built worktree
bash tools/streams/build.sh <name> build/<name>-1.log "own_test_target dynsyslab_cli" "own_test_regex"
bash tools/streams/status.sh            # ahead/behind/dirty/last build/size per stream
bash tools/streams/land.sh <name>       # merge a green branch into main; refuses when main is dirty in the same files
bash tools/streams/remove.sh <name>     # after landing: delete worktree, build dir and branch
```
- **sccache.** Every stream build compiles through sccache (`winget install Mozilla.sccache` once;
  `common.sh` finds it). Each build strips its own worktree path before hashing (`SCCACHE_BASEDIRS`),
  so a new stream's first build reuses the objects any other stream compiled and recompiles only the
  files that differ. Without it each new worktree compiled all ~980 steps, about an hour. The cache
  holds 10 GB in `%LOCALAPPDATA%\Mozilla\sccache`; `build.sh` logs the hit rate.
  sccache cannot cache a compile that uses a precompiled header, so `new.sh` configures streams with
  `CMAKE_DISABLE_PRECOMPILE_HEADERS=ON`; the Eigen modules' header only helps a build that never repeats.
  Stream builds also link for development (`/INCREMENTAL /OPT:NOREF /OPT:NOICF`): relinking `DynSysLab.exe` after a one-file
  UI edit took 65 s of wall time with the default flags and 22 s with these.
- **Stale objects after a header change (fixed 2026-12-22, details in `docs/BUILD_SPEED.md`).** Two causes, both in the
  cache and not in the headers. (1) sccache's direct mode served an object compiled against an older version of a changed
  header (two different edits of `Model.hpp` both hit). (2) On a hit sccache replays the `/showIncludes` notes of the worktree
  that first compiled the file, so ninja recorded another worktree's headers as this object's dependencies: an edit here
  rebuilt nothing. Stream builds now run one sccache server per worktree in preprocessor mode (`sccache_env` in `common.sh`) and
  compile through `tools/build/dsl_cc_launcher.cpp`, which rewrites the replayed paths to the worktree's own. No
  `SCCACHE_RECACHE`, no deleting objects. `bash tools/build/deps-check.sh NAME` counts the foreign dependencies of a build;
  `--repair` reconfigures an old build with the launcher and rebuilds it once from the cache.
- **Small fixes.** `reuse.sh NEW OLD` starts NEW in finished stream OLD's worktree and build directory
  (OLD must be clean and merged into main; its branch is deleted). Only what changed since OLD's build
  recompiles. Never reuse a worktree another session is still using.
- **No locks.** Builds run in parallel. Configuring reuses main's installed vcpkg packages with
  `VCPKG_MANIFEST_INSTALL=OFF`, and takes about 2 minutes. A stream build of a few targets uses
  2–3 GB of disk.
- **Targets.** Build only your own test targets, and `dynsyslab_cli` only when you need to run
  queries.
- **Long runs.** Run them from a copy of `build/sf/bin`, never from `build/sf/bin` itself.
- **Others' work.** Pick up landed work with `git -C <worktree> merge main`. Never rebase, force
  or push.
- **Moving uncommitted work out of main (once).**
  1. Make a patch of only your own files and your own hunks.
  2. Apply it in the worktree.
  3. Get the build green and commit.
  4. Only then reverse the same patch in main.
- **The main checkout** is for the coordinator and for what the user watches live (the Viewer).
  - Builds there use `build/locked-build.sh`, a first-come-first-served lock that clears dead holders.
  - Keep `VCPKG_MANIFEST_INSTALL=OFF` in its CMakeCache.txt.

## 3. Long runs
- **Sweeps and campaigns** go through the job queue (`dynsyslab-cli sweep submit` / `sweep serve`).
  - Prefer several single-worker servers until the scheduler's in-process contention is fixed.
  - Run them at BelowNormal priority and cap workers at half the logical cores. NEVER High: on 2026-12-10 eight High-priority
    compute threads with throttling off froze this laptop (no input, Task Manager unusable) until a hard reboot.
  - Restarting a server discards each in-flight chunk's progress, so restart rarely.
- **Research runs:** make them queue jobs where the pipeline allows. Otherwise run them in the
  background and record their PIDs in FINDINGS.md.
- **Pausing:** suspend runs rather than kill them (`NtSuspendProcess` / `NtResumeProcess`).

## 3a. Token-saving tools (read their one-line output, never the logs)
- `tools/streams/jobs.sh submit NAME [options] -- CMD...` starts CMD at BelowNormal (never High) and records it in
  `research/_jobs/NAME.json` of the main checkout, so every worktree shares one slot count. `jobs.sh status` prints one line
  per job; `jobs.sh wait NAME` blocks and prints only the job's `SUMMARY`/`PASS`/`FAIL`/`RESULT` line (run it with
  `run_in_background` so the harness notifies; do not poll); `jobs.sh kill NAME` ends the job's whole process tree.
  Options, all before the `--`:
  - `--queue`: wait for free slots instead of refusing. The limit is 6 slots (`JOBS_MAX` or `--max N` change it).
  - `--threads N`: the job counts as N slots (default 1); the runner never starts a job whose slots would exceed the limit.
  - `--timeout SECONDS`: kill the process tree after that wall time; exit code 124 and a `TIMEOUT` line in `NAME.err`.
  - `--progress FILE`: a file the job appends one JSON object per line to (for instance `{"stage":"cover","fraction":0.4}`).
    `status` shows the last line as `[hb stage=cover fraction=0.4]`; a missing, empty or malformed file is tolerated.
  - `--output FILE` and `--resume`: a repeated submit of NAME is skipped (`resumed ...`) when the last run exited 0 and the
    output exists (`FILE`, else `NAME.out`); a missing output or a non-zero exit reruns.
  - `--cache-key FILE...`: result cache. The key is the SHA-256 of the command line, the working directory and the content
    of every named file; a hit restores `NAME.out` and `--output` without running anything (the record says `cached`).
    Entries are stored only for exit 0, in `research/_jobs/cache/`; delete a key's files to force a rerun.
  The `cpu` column is the CPU seconds of the whole process tree (sampled every second for the first minute, every 10 s after
  that, children that already exited kept), live while the job runs. A child that lives under one second between samples is
  missed. `bash tools/streams/jobs-selftest.sh` checks all of this in a scratch directory (about 3 minutes).
- **Relaying a job to the other PC** (docs/architecture/REMOTE_JOBS.md): `jobs.sh submit NAME --remote --input F... --expect R --timeout S
  -- OPERATION ARGS...` runs an allowlisted `dynsyslab-cli` operation (`analytic`, `mathematics`, ... or `tool:NAME` for an approved
  tool spec) on the worker PC at BelowNormal and brings `R`, `NAME.out` and `NAME.err` back; `--remote-ok` relays only when all
  local slots are taken and the worker has free ones; `--host NAME` pins a host. `status`, `wait`, `kill` and the heartbeat work
  as for local jobs (state `remote:leased@HOST`; remote jobs do not count against the 6 local slots). Needs `DYNSYSLAB_CLI`
  and a coordinator (`DYNSYSLAB_COORDINATOR`). The job is identified by a hash of its work, so resubmitting is free.
  `bash tools/streams/jobs-remote-selftest.sh CLI` runs a loopback coordinator and worker and checks it end to end.
- `tools/streams/digest.sh` shows the same status lines, heartbeats included.
- Certified fixed points are cached inside every process (`certify/FixedPointCache.hpp`): the first
  `certifyFixedPoint(setup)` of a run computes, later calls with the same setup return the stored value; threads asking for
  the same setup at once compute once. To share results between runs and tests, set
  `DYNSYSLAB_FIXED_POINT_CACHE=research/_cache/fixed-point` (git-ignored; one text file per key, bitwise exact; bump
  `kFixedPointCacheVersion` when the algorithm changes).
- `tools/streams/test-merge.sh BRANCH REGEX` merges, fast-forwards the `mergefix` worktree, touches sources that include
  changed headers (with `SCCACHE_RECACHE=1`), builds, tests, prints `PASS n/n` or failing names, and pushes `origin main`
  only on PASS. `--no-merge` tests the current main.
- `tools/streams/digest.sh` is the one-screen state: worktrees ahead of main, jobs, Lean, disk, top CPU.
- Agent briefs ask for a 10-line report (verdict, numbers, files, next step); detail goes in the stream's note file.

## 4. Coordinating
- **Briefs.** Give each stream this document, its worktree name, its targets, its CPU budget and its
  finish line. Require FINDINGS.md.
  - If the harness refuses a subagent's write to research/, the subagent returns the text and the
    coordinator saves it.
- **Waiting.** Wait for notifications; never poll. Wait on processes with one background watcher.
- **Hand-backs.** Resume a stream the harness forced to hand back once, after its runs finish, not
  on every notification.
- **Others' code.** Never edit another stream's files to fix its build. Tell that stream.
- **Writing C++ from scripts.** Use byte-level replacement or the Edit tool. Shell heredocs can turn
  `\n` into a real newline inside a character constant.
- **What the user watches comes first.** Suspend the other work, build and show it, then resume.
