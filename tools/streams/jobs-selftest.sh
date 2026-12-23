#!/usr/bin/env bash
# Usage: bash tools/streams/jobs-selftest.sh      -- self-test of jobs.sh in a scratch directory (about 2 minutes, BelowNormal).
# Checks: tree CPU, live heartbeat, timeout, resume, input-hash result cache, slot limit with --threads, argument passing.
here=$(cd "$(dirname "$0")" && pwd); J="bash $here/jobs.sh"
export JOBS_DIR=$(mktemp -d); w=$(mktemp -d); cd "$w"; export JOBS_MAX=3
fail=0; ok() { echo "PASS $1"; }; bad() { echo "FAIL $1"; fail=1; }
check() { if eval "$2"; then ok "$1"; else bad "$1"; fi; }
PS="powershell -NoProfile -Command"
field() { powershell -NoProfile -Command "(Get-Content '$(cygpath -w "$JOBS_DIR")/$1.json' -Raw | ConvertFrom-Json).$2"; }

# 1. tree CPU: the job's child burns about 4 s of CPU; the wrapper itself burns none. Heartbeat line shown while running.
echo '{"stage":"s1","fraction":0.25}' > hb.json
$J submit tree --progress hb.json -- $PS "\$p = Start-Process powershell -PassThru -NoNewWindow -ArgumentList '-NoProfile','-Command','\$e=(Get-Date).AddSeconds(9); while((Get-Date) -lt \$e){}'; \$p.WaitForExit(); Write-Output 'RESULT tree done'" >/dev/null
sleep 6; st=$($J status); check "heartbeat in status while running" '[[ "$st" == *"[hb stage=s1 fraction=0.25]"* ]]'
check "cpu column filled while running" '[[ "$st" =~ tree.*running.*cpu\ +[1-9] ]]'
$J wait tree >/dev/null; cpu=$(field tree cpu); check "tree cpu summed over children (got $cpu s)" 'awk "BEGIN{exit !($cpu >= 2)}"'
check "absent progress file tolerated" '$J submit nohb --progress missing.json -- $PS "Write-Output RESULT x" >/dev/null && $J wait nohb >/dev/null'

# 2. timeout kills the whole tree and exits 124.
$J submit slow --timeout 12 -- $PS "Start-Sleep 120" >/dev/null; $J wait slow >/dev/null; code=$?
check "timeout exit code 124 (got $code)" '[ $code -eq 124 ]'

# 3. resume: a finished successful job with its output is not rerun; a failed one is.
$J submit r1 --output r1.txt --resume -- $PS "Add-Content r1.txt x; Write-Output RESULT r1" >/dev/null; $J wait r1 >/dev/null
msg=$($J submit r1 --output r1.txt --resume -- $PS "Add-Content r1.txt x"); check "resume skips finished job" '[[ "$msg" == resumed* ]] && [ $(wc -l < r1.txt) -eq 1 ]'
$J submit f1 --resume -- $PS "exit 3" >/dev/null; $J wait f1 >/dev/null
msg=$($J submit f1 --resume -- $PS "exit 0"); check "resume reruns a failed job" '[[ "$msg" == submitted* ]]'; $J wait f1 >/dev/null

# 4. result cache keyed by command plus input content.
echo one > in.txt
$J submit c1 --cache-key in.txt --output c.txt -- $PS "Add-Content runs.txt x; Set-Content c.txt result; Write-Output 'RESULT c'" >/dev/null; $J wait c1 >/dev/null
rm -f c.txt; $J submit c2 --cache-key in.txt --output c.txt -- $PS "Add-Content runs.txt x; Set-Content c.txt result; Write-Output 'RESULT c'" >/dev/null; $J wait c2 >/dev/null
check "cache hit: command not rerun, output restored" '[ $(wc -l < runs.txt) -eq 1 ] && [ -f c.txt ]'
echo two > in.txt
$J submit c3 --cache-key in.txt --output c.txt -- $PS "Add-Content runs.txt x; Set-Content c.txt result; Write-Output 'RESULT c'" >/dev/null; $J wait c3 >/dev/null
check "cache miss when an input file changes" '[ $(wc -l < runs.txt) -eq 2 ]'

# 5. slots: limit 3; a 2-thread job plus a 2-thread job is refused, a 1-thread job fits.
$J submit big --threads 2 -- $PS "Start-Sleep 25" >/dev/null; sleep 5
check "second 2-thread job refused" '! $J submit big2 --threads 2 -- $PS "Start-Sleep 1" >/dev/null 2>&1'
check "1-thread job fits" '$J submit small -- $PS "Start-Sleep 1" >/dev/null 2>&1'
$J wait big >/dev/null; $J wait small >/dev/null

# 6. arguments with spaces and quotes arrive intact.
echo 'Write-Output ("RESULT " + $args.Count + " [" + $args[0] + "] [" + $args[1] + "]")' > args.ps1
$J submit args -- powershell -NoProfile -File "$(cygpath -w "$PWD/args.ps1")" "a b" 'c"d' >/dev/null; $J wait args >/dev/null
check "arguments with spaces and quotes pass" 'grep -q "^RESULT 2 \[a b\] \[c\"d\]" "$JOBS_DIR/args.out"'

rm -rf "$w" "$JOBS_DIR"
[ $fail -eq 0 ] && echo "SELFTEST PASS" || echo "SELFTEST FAIL"; exit $fail
