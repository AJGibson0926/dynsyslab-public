#!/usr/bin/env bash
# Usage: bash tools/build/time-edit.sh STREAM FILE "TARGET ..." [real|comment]
# Build-timing probe: applies a one-line edit to FILE in the stream's worktree, rebuilds TARGETs, prints
# wall seconds, ninja steps, the directories those steps compiled (so "a UI edit rebuilt only UI targets" is
# visible), the sccache hit/miss delta, then restores FILE (git checkout) and rebuilds so the tree is clean again.
#   real    appends a declaration with a fresh value: the objects genuinely differ (sccache must miss).
#   comment appends a comment: sccache still misses (the preprocessor keeps comments); same cost as `real`.
#   dry     touches FILE only and asks ninja what it would rebuild (ninja -n): seconds, no compile, FILE unchanged. The step
#           counts are exact, wall time and sccache figures are not measured. This is what tools/build/timing-suite.sh uses.
# Output goes to build/timing/<stamp>-<file>.log; run from any worktree. Never High priority (build.sh).
set -u
. "$(dirname "$0")/../streams/common.sh"
name="$1"; file="$2"; targets="$3"; mode="${4:-real}"
wt=$(stream_dir "$name"); cd "$wt" || exit 2
sccache_env "$wt"
mkdir -p build/timing
if [ "$mode" = dry ]; then
  stamp=$(date +%Y%m%d-%H%M%S); log="build/timing/$stamp-$(basename "$file").dry.log"
  NINJA="$(cmd //c "where ninja" 2>/dev/null | head -1 | tr -d '\r')" python "$(dirname "$0")/rebuild_set.py" build/sf "$file" > "$log"
  steps=$(grep -c 'Building' "$log"); core=$(grep -c -E 'Building CXX object (native|workflow)\\' "$log")
  echo "file=$file mode=dry targets=[$targets] exit=0"
  echo "wall=0s compile_steps=$steps core_steps=$core link_steps=0 sccache_hits=0 misses=0"
  echo "compile steps by target:"
  grep 'Building' "$log" | sed -E 's/.*CMakeFiles\\([^\\]+)\.dir\\.*/\1/' | sort | uniq -c | sort -rn | sed 's/^/  /' | head -12
  exit 0
fi
stamp=$(date +%Y%m%d-%H%M%S); base=$(basename "$file"); log="build/timing/$stamp-$base.log"
ext="${file##*.}"
probe="build_timing_probe_$RANDOM$RANDOM"
case "$mode" in
  real) if [[ "$ext" == hpp || "$ext" == h ]]; then printf '\nnamespace dsl_build_timing { inline constexpr int %s = %s; }\n' "$probe" "$RANDOM" >> "$file"
        else printf '\nnamespace dsl_build_timing { extern const int %s; const int %s = %s; }\n' "$probe" "$probe" "$RANDOM" >> "$file"; fi ;;
  comment) printf '\n// build-timing probe %s\n' "$RANDOM" >> "$file" ;;
esac
stats() { "$SCCACHE" --show-stats 2>/dev/null | awk '/^Cache hits +[0-9]/{h=$3}/^Cache misses +[0-9]/{m=$3}END{print h+0, m+0}'; }
read h0 m0 < <(stats)
t0=$(date +%s)
bash "$(dirname "$0")/../streams/build.sh" "$name" "$log" "$targets" >/dev/null 2>&1; code=$?
t1=$(date +%s)
read h1 m1 < <(stats)
steps=$(grep -c '^\[[0-9]*/[0-9]*\] Building' "$log")
links=$(grep -c '^\[[0-9]*/[0-9]*\] Linking' "$log")
echo "file=$file mode=$mode targets=[$targets] exit=$code"
core=$(grep -c -E 'Building CXX object (native|workflow)\\' "$log")
echo "wall=$((t1-t0))s compile_steps=$steps core_steps=$core link_steps=$links sccache_hits=$((h1-h0)) misses=$((m1-m0))"
echo "compile steps by target:"
grep '^\[[0-9]*/[0-9]*\] Building' "$log" | sed -E 's/.*CMakeFiles\\([^\\]+)\.dir\\.*/\1/' | sort | uniq -c | sort -rn | sed 's/^/  /' | head -12
git checkout -- "$file"
bash "$(dirname "$0")/../streams/build.sh" "$name" "build/timing/$stamp-restore.log" "$targets" >/dev/null 2>&1
exit $code
