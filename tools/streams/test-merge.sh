#!/usr/bin/env bash
# Usage: bash tools/streams/test-merge.sh BRANCH "CTEST_REGEX" [--no-merge] [--no-push]
# Merges BRANCH into main (--no-ff), fast-forwards the mergefix stream worktree, builds with build.sh (ninja rebuilds
# what includes a header the merge changed; tools/build/deps-check.sh keeps its dependency log honest: no recache, no touching),
# runs the tests, prints ONE verdict: "PASS n/n" or failing test names with the first error line of each.
# Only on PASS: git push origin main (private repo). Never run on a dirty main.
. "$(dirname "$0")/common.sh"
br="$1"; rx="${2:-.}"; shift 2 || true
cd "$MAIN"; wt=$(stream_dir mergefix); log="$MAIN/build/testmerge-$(date +%H%M%S).log"
if [[ " $* " != *" --no-merge "* ]]; then
  [ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "REFUSED: main has uncommitted changes"; exit 3; }
  old=$(git rev-parse HEAD)
  git merge --no-ff -m "Merge $br

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>" "$br" >/dev/null 2>&1 || { git merge --abort 2>/dev/null; echo "MERGE CONFLICT in $br: $(git diff --name-only --diff-filter=U | head -5 | tr '\n' ' ')(aborted; resolve by hand)"; exit 4; }
else old=$(git rev-parse HEAD~1); fi
git -C "$wt" merge --ff-only main >/dev/null 2>&1 || { echo "mergefix worktree cannot fast-forward"; exit 5; }
# The build watches the right headers since the compiler launcher rewrites sccache's replayed include notes
# (docs/BUILD_SPEED.md); no touching and no SCCACHE_RECACHE needed. A mergefix build configured before that is repaired once.
bash "$MAIN/tools/build/deps-check.sh" mergefix >/dev/null 2>&1 || bash "$MAIN/tools/build/deps-check.sh" mergefix --repair >/dev/null 2>&1
bash "$MAIN/tools/streams/build.sh" mergefix "$log" "all" "$rx" 6 >/dev/null 2>&1
if grep -q "tests passed, 0 tests failed" "$log" && tail -1 "$log" | grep -q "exit 0"; then
  n=$(grep -oE "100% tests passed, 0 tests failed out of [0-9]+" "$log" | grep -oE "[0-9]+$")
  echo "PASS $n/$n ($br)"; git push origin main 2>&1 | tail -1; exit 0
fi
if grep -q "error" "$log" && ! grep -q "tests passed" "$log"; then
  echo "BUILD FAIL ($br): $(grep -m1 -E 'error [A-Z]*[0-9]*:|FAILED:|error:' "$log" | cut -c1-200)"; exit 1; fi
echo "TEST FAIL ($br): $(grep -E 'tests failed out of' "$log" | head -1)"
sed -n '/The following tests FAILED/,$p' "$log" | grep -E '^\s+[0-9]+ - ' | cut -c1-90
exit 1
