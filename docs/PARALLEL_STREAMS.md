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
