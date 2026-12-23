#!/usr/bin/env bash
# Usage: bash tools/build/timing-suite.sh STREAM [real]
# Build-timing regression check (docs/BUILD_SPEED.md). Applies a one-line edit to each probe file below, rebuilds
# dynsyslab_compute and dynsyslab_viewer, and checks two things that do not depend on the machine's load:
#   * the number of compile steps stays within the file's budget (a header that suddenly includes more shows up here);
#   * a UI-only edit recompiles no object of native/ or workflow/ (core_steps = 0).
# Default mode `dry` asks ninja what a touch of the file would rebuild: seconds, nothing compiles. `real` appends a
# declaration and rebuilds, which measures wall time (about 25 minutes in all). Exit status 1 when a budget is broken.
# To change a budget after a deliberate change, edit PROBES and record the new numbers in docs/BUILD_SPEED.md.
name="$1"; mode="${2:-dry}"
here="$(cd "$(dirname "$0")" && pwd)"
# file | max compile steps
PROBES=(
  "viewer/native/src/SweepPlotDraw.cpp|1"
  "viewer/native/src/SweepPlot.hpp|30"
  "viewer/native/include/dynsyslab_viewer/SweepFigure.hpp|45"
  "viewer/native/include/dynsyslab_viewer/Model.hpp|300"
)
fail=0
printf '| edit | compile steps (budget) | wall s | core objects rebuilt |\n|---|---|---|---|\n'
for probe in "${PROBES[@]}"; do
  file="${probe%%|*}"; budget="${probe##*|}"
  out=$(bash "$here/time-edit.sh" "$name" "$file" "dynsyslab_compute dynsyslab_viewer" "$mode" 2>&1)
  steps=$(sed -n 's/.*compile_steps=\([0-9]*\).*/\1/p' <<<"$out" | head -1)
  wall=$(sed -n 's/^wall=\([0-9]*\)s.*/\1/p' <<<"$out" | head -1)
  foreign=$(sed -n 's/.*core_steps=\([0-9]*\).*/\1/p' <<<"$out" | head -1); [ "${foreign:-0}" = 0 ] && foreign=""
  mark=ok
  if [ -z "$steps" ] || [ "$steps" -gt "$budget" ] || [ -n "$foreign" ]; then mark=OVER; fail=1; fi
  printf '| %s | %s (%s) %s | %s | %s |\n' "$(basename "$file")" "${steps:-?}" "$budget" "$mark" "${wall:-?}" "${foreign:-0}"
done
exit $fail
