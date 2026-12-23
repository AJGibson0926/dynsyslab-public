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
# One sccache server per worktree, in preprocessor mode. Both settings are read by the SERVER when it starts, so a shared
# server keeps the first client's: its SCCACHE_BASEDIRS (every other worktree then hashes its own absolute paths and misses)
# and its direct mode. Direct mode also served an object compiled against an OLDER version of a changed header (verified
# 2026-12-22: two different edits of Model.hpp both hit); preprocessor mode keys on the preprocessed text, so a changed
# header always misses. SCCACHE_RECACHE is not needed. See docs/BUILD_SPEED.md.
sccache_env() {
  export SCCACHE_DIRECT=false
  export SCCACHE_SERVER_PORT=$(( 4300 + $(printf '%s' "$(cygpath -m "$1")" | cksum | cut -d' ' -f1) % 2500 ))
}
# The variables vcvars64.bat sets, written once to a batch file: calling it costs about 5 seconds, reading them back nothing. Written
# again after an update of Visual Studio. Falls back to vcvars64.bat itself.
compiler_env() {
  local own="$MAIN/build/compiler-env.bat" vc ask base
  vc="$(cygpath -u "$VS")/VC/Auxiliary/Build"
  if [ ! -s "$own" ] || [ "$vc/vcvars64.bat" -nt "$own" ] || [ "$vc/Microsoft.VCToolsVersion.default.txt" -nt "$own" ]; then
    mkdir -p "$MAIN/build"; ask="$MAIN/build/.env-$$.bat"
    base='C:\WINDOWS\system32;C:\WINDOWS;C:\WINDOWS\System32\Wbem;C:\WINDOWS\System32\WindowsPowerShell\v1.0'
    { echo '@echo off'; echo "set \"PATH=$base\""; echo 'set INCLUDE='; echo 'set LIB='; echo 'set LIBPATH='
      echo "call \"$(cygpath -w "$vc/vcvars64.bat")\" >nul || exit /b 1"; echo set; } > "$ask"
    if cmd //c "$(cygpath -w "$ask")" 2>/dev/null | tr -d '\r' | BASE="$base" awk '
      BEGIN { print "@echo off" }
      { at=index($0,"="); name=substr($0,1,at-1); value=substr($0,at+1); gsub(/%/,"%%",value) }
      toupper(name)=="PATH" { cut=index(value, ENVIRON["BASE"]); if (cut>1) { print "set \"PATH=" substr(value,1,cut-1) "%PATH%\""; ok=1 } next }
      name ~ /^(INCLUDE|LIB|LIBPATH|EXTERNAL_INCLUDE|VC.*|VS.*|Windows.*|UCRT.*|Universal.*|DevEnvDir|ExtensionSdkDir|Framework.*|__VSCMD.*|__DOTNET.*)$/ { print "set \"" name "=" value "\"" }
      END { exit !ok }' > "$own.new"; then mv "$own.new" "$own"; else rm -f "$own.new"; fi
    rm -f "$ask"
  fi
  if [ -s "$own" ]; then echo "$own"; else echo "$vc/vcvars64.bat"; fi
}

# Write a batch file that loads the MSVC environment and runs the given lines, then run it at Normal
# priority whatever the caller's priority: builds are interactive work; only sweeps run below Normal.
# BASEDIR, when set, is the worktree whose path sccache strips.
run_msvc() {
  local bat outer; bat="$MAIN/build/.stream-$$-$RANDOM.bat"; outer="${bat%.bat}-run.bat"
  mkdir -p "$MAIN/build"
  {
    echo '@echo off'
    echo 'set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"'
    echo "call \"$(cygpath -w "$(compiler_env)")\" >nul"
    [ -n "$BASEDIR" ] && echo "set \"SCCACHE_BASEDIRS=$(cygpath -w "$BASEDIR")\""
    printf '%s\n' "$@"
  } > "$bat"
  printf '@echo off\r\nstart "" /b /wait /normal cmd /c "%s"\r\nexit /b %%errorlevel%%\r\n' "$(cygpath -w "$bat")" > "$outer"
  cmd //c "$(cygpath -w "$outer")"; local code=$?; rm -f "$bat" "$outer"; return $code
}

# The compiler launcher that repairs the include notes sccache replays on a cache hit (tools/build/dsl_cc_launcher.cpp,
# docs/BUILD_SPEED.md). Built once into the main checkout's build directory with the MSVC compiler, rebuilt when its
# source is newer. Prints the executable's path (mixed slashes).
ensure_launcher() {
  local src="$1/tools/build/dsl_cc_launcher.cpp" exe="$MAIN/build/dsl-cc-launcher.exe"
  if [ ! -f "$exe" ] || [ "$src" -nt "$exe" ]; then
    mkdir -p "$MAIN/build"
    run_msvc "cl /nologo /O2 /EHsc /std:c++17 /Fo\"$(cygpath -w "$MAIN/build")\\dsl-cc-launcher.obj\" /Fe\"$(cygpath -w "$exe")\" \"$(cygpath -w "$src")\"" >&2 || return 1
  fi
  cygpath -m "$exe"
}
