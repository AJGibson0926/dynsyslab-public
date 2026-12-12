#!/usr/bin/env bash
# Usage: bash tools/streams/build.sh NAME LOGFILE "TARGET ..." ["CTEST_REGEX"] [JOBS]
# Builds only the named targets in the stream's own build directory and runs the matching tests.
# No lock: nobody else builds there. JOBS (default 4) keeps CPU for sweeps and other streams.
# The last line of LOGFILE is "exit N". Run long jobs from a copy of bin, never from build/sf/bin.
. "$(dirname "$0")/common.sh"
name="$1"; log="$2"; targets="$3"; regex="$4"; jobs="${5:-4}"
wt=$(stream_dir "$name")
[ -d "$wt/build/sf" ] || { echo "no build dir: run tools/streams/new.sh $name"; exit 2; }
lines=("cmake --build \"$(cygpath -w "$wt/build/sf")\" -j $jobs --target $targets" 'if errorlevel 1 exit /b 12')
[ -n "$regex" ] && lines+=("ctest --test-dir \"$(cygpath -w "$wt/build/sf")\" -j $jobs --output-on-failure -R \"$regex\"")
run_msvc "${lines[@]}" > "$log" 2>&1; code=$?
echo "exit $code" >> "$log"
exit $code
