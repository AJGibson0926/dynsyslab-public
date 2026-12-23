#!/usr/bin/env bash
# Edit, build, test, look: the short loop for interface work.
#   bash tools/build/ui-loop.sh STREAM on|off               compile the interface for fast edits, or as it ships (cmake/DevUi.cmake)
#   bash tools/build/ui-loop.sh STREAM viewer|workbench [TESTS] [--run]
# Builds only that program and the test programs that match TESTS (a regular expression over CTest names), runs those tests, prints
# the seconds of each part, and copies the program with its libraries and resources to build/ui-run, so a copy that is open never
# blocks the next link. --run then opens it. Normal priority, 6 jobs (tools/streams/build.sh). Turn it off before an install.
set -u
. "$(dirname "$0")/../streams/common.sh"
name="${1:-}"; what="${2:-}"
[ -n "$name" ] && [ -n "$what" ] || { sed -n '2,8p' "$0"; exit 2; }
wt=$(stream_dir "$name"); cd "$wt" || exit 2
sccache_env "$wt"; mkdir -p build/timing
case "$what" in
  on|off)
    BASEDIR="$wt" run_msvc "cmake -DDYNSYSLAB_DEV_UI=${what^^} \"$(cygpath -w "$wt/build/sf")\"" > build/timing/ui-mode.log 2>&1; code=$?
    [ $code = 0 ] && echo "interface build for fast edits: $what" || tail -20 build/timing/ui-mode.log
    exit $code ;;
  viewer) target=dynsyslab_viewer; program=DynSysLabViewer.exe ;;
  workbench) target=dynsyslab_compute; program=DynSysLab.exe ;;
  *) sed -n '2,8p' "$0"; exit 2 ;;
esac
shift 2; tests=""; run=0
for a in "$@"; do [ "$a" = --run ] && run=1 || tests="$a"; done
targets="$target"
[ -n "$tests" ] && targets="$targets $(cat viewer/native/CMakeLists.txt compute_workbench/native/CMakeLists.txt workflow/native/CMakeLists.txt native/CMakeLists.txt native/cmake/Tests.cmake \
  | grep -oE 'add_executable\((dynsyslab_[a-z0-9_]*_tests)' | cut -d'(' -f2 | grep -E "$tests" | sort -u | tr '\n' ' ')"
log=build/timing/ui-loop.log
t0=$(date +%s.%N)
bash tools/streams/build.sh "$name" "$log" "$targets" >/dev/null 2>&1; code=$?
t1=$(date +%s.%N)
awk -v a="$t0" -v b="$t1" 'BEGIN{printf "build %.0f s, ", b-a}'
echo "$(grep -c '^\[.*Building' "$log") compiled, $(grep -c '^\[.*Linking' "$log") linked"
[ $code = 0 ] || { grep -E 'error|FAILED' "$log" | sort -u | head -20; exit $code; }
if [ -n "$tests" ]; then
  BASEDIR="$wt" run_msvc "ctest --test-dir \"$(cygpath -w "$wt/build/sf")\" -j 4 --output-on-failure -R \"$tests\"" > build/timing/ui-tests.log 2>&1; code=$?
  t2=$(date +%s.%N)
  awk -v a="$t1" -v b="$t2" 'BEGIN{printf "tests %.0f s, ", b-a}'; grep -E 'tests passed|\*\*\*' build/timing/ui-tests.log
  [ $code = 0 ] || exit $code
fi
if [ $run = 1 ]; then   # the look at the result: a copy, so the next link is free
  to=build/ui-run/$(date +%H%M%S); rm -rf build/ui-run 2>/dev/null; mkdir -p "$to/bin"
  cp build/sf/bin/*.dll "build/sf/bin/$program" build/sf/bin/dynsyslab-cli.exe "$to/bin/"; cp -r resources "$to/"
  powershell -NoProfile -Command "Start-Process -FilePath '$(cygpath -w "$wt/$to/bin/$program")'"
fi
