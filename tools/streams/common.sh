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
# A stream's worktree: its own directory, or the finished stream's worktree it took over (reuse.sh).
stream_dir() {
  if [ -f "$WT_ROOT/stream-$1.reuses" ]; then cat "$WT_ROOT/stream-$1.reuses"; else echo "$WT_ROOT/stream-$1"; fi
}
# sccache (https://github.com/mozilla/sccache) caches compiled objects for every worktree. Each build strips
# its own worktree path before hashing (SCCACHE_BASEDIRS), so a new stream compiles only the files that
# differ from a build some stream already made. Install once with: winget install Mozilla.sccache
SCCACHE="${DYNSYSLAB_SCCACHE:-$(command -v sccache 2>/dev/null || true)}"
[ -n "$SCCACHE" ] || SCCACHE=$(ls "$LOCALAPPDATA"/Microsoft/WinGet/Packages/Mozilla.sccache_*/sccache-*/sccache.exe 2>/dev/null | tail -1 || true)
[ -n "$SCCACHE" ] && SCCACHE=$(cygpath -m "$SCCACHE")
export SCCACHE_CACHE_SIZE="${SCCACHE_CACHE_SIZE:-10G}"
# Write a batch file that loads the MSVC environment and runs the given lines, then run it at Normal
# priority whatever the caller's priority: builds are interactive work; only sweeps run below Normal.
# BASEDIR, when set, is the worktree whose path sccache strips.
run_msvc() {
  local bat outer; bat="$MAIN/build/.stream-$$-$RANDOM.bat"; outer="${bat%.bat}-run.bat"
  mkdir -p "$MAIN/build"
  {
    echo '@echo off'
    echo 'set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"'
    echo "call \"$VS\\VC\\Auxiliary\\Build\\vcvars64.bat\" >nul"
    [ -n "$BASEDIR" ] && echo "set \"SCCACHE_BASEDIRS=$(cygpath -w "$BASEDIR")\""
    printf '%s\n' "$@"
  } > "$bat"
  printf '@echo off\r\nstart "" /b /wait /normal cmd /c "%s"\r\nexit /b %%errorlevel%%\r\n' "$(cygpath -w "$bat")" > "$outer"
  cmd //c "$(cygpath -w "$outer")"; local code=$?; rm -f "$bat" "$outer"; return $code
}
