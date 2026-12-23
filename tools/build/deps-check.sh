#!/usr/bin/env bash
# Usage: bash tools/build/deps-check.sh STREAM [--repair]
# Counts the header dependencies ninja recorded for the stream's build that lie OUTSIDE its own worktree (another
# worktree's headers, recorded when an old sccache hit replayed that worktree's /showIncludes notes). A non-zero count means
# an edit here may not rebuild its dependents (a stale object) and an edit there rebuilds this tree for nothing.
# --repair reconfigures with the compiler launcher (tools/build/dsl_cc_launcher.cpp, via tools/streams/new.sh) and deletes
# the dependency log, so the next build recompiles every object once (from sccache hits, a few minutes) and records
# the right paths. Details: docs/BUILD_SPEED.md.
. "$(dirname "$0")/../streams/common.sh"
name="$1"; wt=$(stream_dir "$name"); b="$wt/build/sf"
[ -d "$b" ] || { echo "no build dir for $name"; exit 2; }
NINJA=$(cygpath -u "$(cmd //c "where ninja" 2>/dev/null | head -1 | tr -d '\r')" 2>/dev/null)
[ -x "$NINJA" ] || NINJA="/c/Program Files/Microsoft Visual Studio/2022/Community/Common7/IDE/CommonExtensions/Microsoft/CMake/Ninja/ninja"
total=$(cd "$b" && "$NINJA" -t deps 2>/dev/null | grep -c '^    ')
own=$(basename "$wt")
foreign=$(cd "$b" && "$NINJA" -t deps 2>/dev/null | grep '^    ' | grep -E '(^    (\.\./){3}[^.])|worktrees/' | grep -v -F "worktrees/$own/" | grep -c .)
launcher=$(grep -c "dsl-cc-launcher" "$b/CMakeCache.txt")
echo "$name: $foreign of $total recorded header dependencies lie in another worktree; launcher configured: $([ "$launcher" -gt 0 ] && echo yes || echo NO)"
if [ "$2" = "--repair" ]; then
  bash "$(dirname "$0")/../streams/new.sh" "$name" >/dev/null 2>&1 || exit 3
  rm -f "$b/.ninja_deps"
  echo "repaired: configured with the launcher; .ninja_deps removed, the next build recompiles everything once from the cache"
fi
[ "$foreign" -eq 0 ] && [ "$launcher" -gt 0 ]
