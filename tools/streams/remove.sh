#!/usr/bin/env bash
# Usage: bash tools/streams/remove.sh NAME
# Removes a stream whose branch is fully merged into main: deletes its worktree (and build directory)
# and its branch. Refuses an unmerged branch or uncommitted work; nothing is force-deleted.
set -e
. "$(dirname "$0")/common.sh"
name="$1"; wt=$(stream_dir "$name")
cd "$MAIN"
git merge-base --is-ancestor "stream/$name" main || { echo "stream/$name is not merged into main"; exit 3; }
[ -z "$(git -C "$wt" status --porcelain --untracked-files=no)" ] || { echo "stream $name has uncommitted changes"; exit 4; }
rm -rf "$wt/build"
git worktree remove "$wt"
git branch -d "stream/$name"
rm -f "$WT_ROOT/stream-$name.reuses"
echo "removed stream $name"
