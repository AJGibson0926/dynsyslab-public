#!/usr/bin/env bash
# Usage: bash tools/streams/status.sh
# One line per stream: commits ahead of / behind main, uncommitted files, last build log result, size.
. "$(dirname "$0")/common.sh"
cd "$MAIN"
printf '%-18s %6s %6s %6s  %-28s %s\n' stream ahead behind dirty "last build" size
for wt in "$WT_ROOT"/stream-*; do
  [ -d "$wt" ] || continue
  branch=$(git -C "$wt" branch --show-current); name=${branch#stream/}   # a reused worktree holds its new stream
  ahead=$(git rev-list --count "main..stream/$name" 2>/dev/null)
  behind=$(git rev-list --count "stream/$name..main" 2>/dev/null)
  dirty=$(git -C "$wt" status --porcelain --untracked-files=no | wc -l)
  log=$(ls -t "$MAIN"/build/"$name"-*.log 2>/dev/null | head -1)
  last="-"; [ -n "$log" ] && last="${log##*/}: $(tail -1 "$log")"
  size=$(du -sh "$wt/build" 2>/dev/null | cut -f1)
  printf '%-18s %6s %6s %6s  %-28s %s\n' "$name" "$ahead" "$behind" "$dirty" "$last" "$size"
done
