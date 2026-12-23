#!/usr/bin/env bash
# Usage: bash tools/streams/digest.sh   -- one screen of everything: worktree heads, jobs, Lean, disk, top CPU.
. "$(dirname "$0")/common.sh"; cd "$MAIN"
echo "== main $(git rev-parse --short HEAD) (origin $(git rev-parse --short origin/main), ahead $(git rev-list --count origin/main..main))"
echo "== worktrees ahead of main (non-zero only); last build verdict"
git worktree list --porcelain | awk '/^worktree /{w=$2}/^branch /{print w, $2}' | grep '/.claude/worktrees/' | while read -r w b; do
  b=${b#refs/heads/}; a=$(git rev-list --count main.."$b" 2>/dev/null); [ "${a:-0}" -gt 0 ] || continue
  d=$(git -C "$w" status --porcelain --untracked-files=no | wc -l)
  printf '  %-30s %s ahead, %s dirty  %s\n' "$(basename "$w")" "$a" "$d" "$(git log -1 --format=%s "$b" | cut -c1-60)"; done
echo "== jobs"; bash "$MAIN/tools/streams/jobs.sh" status 2>&1 | cut -c1-200   # cpu is the whole process tree; [hb ...] is the job's last progress line
echo "== Lean"; f=$(ls -t research/koopman-renormalization/lean/*.log research/koopman-renormalization/lean/*progress* 2>/dev/null | head -1); [ -n "$f" ] && echo "  $(basename "$f"): $(tail -1 "$f" | cut -c1-120)" || echo "  (no progress file)"
echo "== disk"; df -h "$MAIN" | tail -1 | awk '{print "  free "$4" of "$2}'
echo "== top CPU (process, pid, cpu s, command)"
powershell -NoProfile -Command "Get-CimInstance Win32_Process | ForEach-Object { \$p=Get-Process -Id \$_.ProcessId -EA 0; if(\$p){[pscustomobject]@{N=\$_.Name;P=\$_.ProcessId;C=[int]\$p.CPU;L=(\$_.CommandLine -replace '\s+',' ')}} } | Sort-Object C -Desc | Select -First 5 | ForEach-Object { '  {0,-14} {1,6} {2,7}s {3}' -f \$_.N,\$_.P,\$_.C,(\$_.L.Substring(0,[Math]::Min(90,\$_.L.Length))) }"
