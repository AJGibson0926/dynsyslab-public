#!/usr/bin/env bash
# Shared settings for the parallel-stream tools (sourced, not run).
# Each code stream gets its own git worktree and Ninja build directory; see
# .claude/skills/parallel-streams/SKILL.md for the coordination procedure.
MAIN=$(git worktree list --porcelain | sed -n '1s/^worktree //p')
[ -n "$MAIN" ] || { echo "not inside a DynSysLab git checkout" >&2; exit 2; }
WT_ROOT="$MAIN/.claude/worktrees"
VS="${DYNSYSLAB_VS:-C:\\Program Files\\Microsoft Visual Studio\\2022\\Community}"
VCPKG_TOOLCHAIN="${DYNSYSLAB_VCPKG_TOOLCHAIN:-C:/Program Files/Microsoft Visual Studio/2022/Community/VC/vcpkg/scripts/buildsystems/vcpkg.cmake}"
# Packages are installed once, for main; streams reuse them read-only (no vcpkg step per configure).
VCPKG_INSTALLED="$MAIN/build/vcpkg_installed"
stream_dir() { echo "$WT_ROOT/stream-$1"; }
# Write a batch file that loads the MSVC environment and runs the given lines, then run it.
run_msvc() {
  local bat; bat="$MAIN/build/.stream-$$-$RANDOM.bat"
  mkdir -p "$MAIN/build"
  {
    echo '@echo off'
    echo 'set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"'
    echo "call \"$VS\\VC\\Auxiliary\\Build\\vcvars64.bat\" >nul"
    printf '%s\n' "$@"
  } > "$bat"
  cmd //c "$(cygpath -w "$bat")"; local code=$?; rm -f "$bat"; return $code
}
