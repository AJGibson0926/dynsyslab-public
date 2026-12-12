#!/usr/bin/env bash
# Usage: bash tools/streams/land.sh NAME
# Merges a green stream branch into main (merge commit, never rebase or push). Refuses when the stream
# has uncommitted work, or when main has uncommitted changes in files the stream branch touches.
# Conflicts in CHANGELOG.md or CMakeLists.txt are normally resolved by keeping both sides.
set -e
. "$(dirname "$0")/common.sh"
name="$1"; wt=$(stream_dir "$name")
[ -d "$wt" ] || { echo "no stream $name"; exit 2; }
[ -z "$(git -C "$wt" status --porcelain --untracked-files=no)" ] || { echo "stream $name has uncommitted changes"; exit 3; }
cd "$MAIN"
base=$(git merge-base main "stream/$name")
touched=$(git diff --name-only "$base" "stream/$name")
dirty=$(git status --porcelain --untracked-files=no -- $touched | sed 's/^...//')
if [ -n "$dirty" ]; then echo "main has uncommitted changes in files stream $name touches:"; echo "$dirty"; exit 4; fi
git merge --no-ff -m "Merge stream/$name" "stream/$name"
echo "landed stream/$name on main; other streams pick it up with: git -C <their worktree> merge main"
