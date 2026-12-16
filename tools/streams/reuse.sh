#!/usr/bin/env bash
# Usage: bash tools/streams/reuse.sh NEW OLD [BASE]
# Starts stream NEW in finished stream OLD's worktree, so a small fix builds in an already-built
# directory: only the files that differ from OLD's last build recompile (and those mostly hit sccache).
# OLD must be idle, clean and merged into main, because its worktree and build directory now belong
# to NEW. Its branch is deleted; NEW gets branch stream/NEW from BASE (default main), and every
# stream tool finds NEW's worktree through .claude/worktrees/stream-NEW.reuses.
set -e
. "$(dirname "$0")/common.sh"
new="$1"; old="$2"; base="${3:-main}"
[ -n "$new" ] && [ -n "$old" ] || { echo "usage: reuse.sh NEW OLD [BASE]"; exit 2; }
wt=$(stream_dir "$old")
[ -d "$wt/build/sf" ] || { echo "stream $old has no build directory"; exit 2; }
[ ! -e "$(stream_dir "$new")" ] || { echo "stream $new already exists"; exit 2; }
cd "$MAIN"
oldbranch=$(git -C "$wt" branch --show-current)
git merge-base --is-ancestor "$oldbranch" main || { echo "$oldbranch is not merged into main"; exit 3; }
[ -z "$(git -C "$wt" status --porcelain --untracked-files=no)" ] || { echo "stream $old has uncommitted changes"; exit 4; }
git -C "$wt" switch -c "stream/$new" "$base"
git branch -d "$oldbranch"
rm -f "$WT_ROOT/stream-$old.reuses"
echo "$wt" > "$WT_ROOT/stream-$new.reuses"
echo "stream $new: reuses $wt (branch stream/$new from $base), build dir $wt/build/sf"
