#!/usr/bin/env bash
# Usage: bash tools/streams/build.sh NAME LOGFILE "TARGET ..." ["CTEST_REGEX"] [JOBS]
# Builds only the named targets in the stream's own build directory, at Normal priority, and runs the
# matching tests. No lock: nobody else builds there. JOBS defaults to 6, half the author's 12 logical
# cores. Compiles go through sccache (common.sh); the log ends with the cache's hit rate and "exit N".
# Run long jobs from a copy of bin, never from build/sf/bin.
. "$(dirname "$0")/common.sh"
name="$1"; log="$2"; targets="$3"; regex="$4"; jobs="${5:-6}"
wt=$(stream_dir "$name")
sccache_env "$wt"
[ -d "$wt/build/sf" ] || { echo "no build dir: run tools/streams/new.sh $name"; exit 2; }
lines=("cmake --build \"$(cygpath -w "$wt/build/sf")\" -j $jobs --target $targets" 'if errorlevel 1 exit /b 12')
[ -n "$regex" ] && lines+=("ctest --test-dir \"$(cygpath -w "$wt/build/sf")\" -j $jobs --output-on-failure -R \"$regex\"")
BASEDIR="$wt" run_msvc "${lines[@]}" > "$log" 2>&1; code=$?
[ -n "$SCCACHE" ] && "$SCCACHE" --show-stats 2>/dev/null | grep -E "^Cache (hits|misses) +[0-9]|hits rate " | sed 's/^/sccache, all builds since its server started: /' >> "$log"
echo "exit $code" >> "$log"
exit $code
