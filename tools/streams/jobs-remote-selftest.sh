#!/usr/bin/env bash
# Usage: bash tools/streams/jobs-remote-selftest.sh PATH/TO/dynsyslab-cli   (a copy of a bin folder build; about 2 minutes, BelowNormal)
# End-to-end check of `jobs.sh submit --remote` against a loopback coordinator and worker on 127.0.0.1 (REMOTE_JOBS.md): a relayed
# analytic query comes back (stdout, exit code, record state), --remote-ok relays only when the local slots are full, and the
# local mode keeps working beside it. Nothing here touches the real coordinator: its own port, token, archive root and scratch.
cli=$(cygpath -m "$1"); [ -f "$cli" ] || { echo "usage: jobs-remote-selftest.sh PATH/TO/dynsyslab-cli"; exit 2; }
here=$(cd "$(dirname "$0")" && pwd); J="bash $here/jobs.sh"
T=$(mktemp -d); w=$T/work; mkdir -p "$w"; cd "$w"
export JOBS_DIR=$T/jobs JOBS_MAX=1 DYNSYSLAB_CLI="$cli" DYNSYSLAB_TOKEN_FILE=$(cygpath -m "$T/token.txt")
port=$((20000 + RANDOM % 20000)); export DYNSYSLAB_COORDINATOR=127.0.0.1:$port
fail=0; ok() { echo "PASS $1"; }; bad() { echo "FAIL $1"; fail=1; }
check() { if eval "$2"; then ok "$1"; else bad "$1"; fi; }
"$cli" queue token new "$DYNSYSLAB_TOKEN_FILE" >/dev/null
"$cli" queue coordinator --listen 127.0.0.1:$port --archive-root "$(cygpath -m "$T/root")" --token-file "$DYNSYSLAB_TOKEN_FILE" > "$T/coordinator.log" 2>&1 & cpid=$!
"$cli" queue worker --coordinator 127.0.0.1:$port --token-file "$DYNSYSLAB_TOKEN_FILE" --scratch "$(cygpath -m "$T/scratch")" --workers 1 --poll-seconds 0.5 > "$T/worker.log" 2>&1 & wpid=$!
# Only the two processes started here are stopped (their Windows ids, from ps); nothing is killed by name.
stopit() { local w; w=$(ps -p "$1" 2>/dev/null | awk 'NR==2{print $4}'); [ -n "$w" ] && taskkill //PID "$w" //T //F >/dev/null 2>&1; }
trap 'stopit $wpid; stopit $cpid; sleep 1; cd /; [ -n "$KEEP" ] || rm -rf "$T"' EXIT
for i in $(seq 1 90); do "$cli" queue rjob capacity 2>/dev/null | grep -q '"hosts_polling":1' && break; sleep 1; done
check "worker connected to the loopback coordinator" '"$cli" queue rjob capacity | grep -q "\"hosts_polling\":1"'
cat > query.json <<'Q'
{"schema":"dynsyslab.analytic-query/v1","operation":"horseshoe","map":{"kind":"henon","a":1.4,"b":0.3},
 "start":[0.1,0.1],"search":{"max_iterate":8,"samples":2000,"margin":0.14,"width_factor":1.2},"crossed_form":false}
Q
msg=$($J submit r1 --remote --input query.json --timeout 120 -- analytic query.json); check "submit --remote relays" '[[ "$msg" == *remotely* ]]'
check "status shows the remote job" '$J status | grep -q "^r1 .*remote:"'
$J wait r1 > r1.line; code=$?
check "wait returns the remote exit code (got $code)" '[ $code -eq 0 ]'
check "stdout came back as NAME.out" 'grep -q "\"proved\":true" "$JOBS_DIR/r1.out"'
check "record is done with exit 0" '$J status | grep -q "^r1 .*exit 0"'
msg=$($J submit r1b --remote --input query.json --timeout 120 -- analytic query.json); check "identical work is recognised" '[[ "$msg" == *"identical work already known"* ]]'
$J wait r1b >/dev/null
check "a refused operation is refused before sending" '! $J submit bad --remote -- powershell -c x >/dev/null 2>&1'

# --remote-ok: local while a slot is free, relayed when the single local slot is taken.
msg=$($J submit ok1 --remote-ok --input query.json -- "$cli" analytic query.json); check "--remote-ok runs locally when a slot is free" '[[ "$msg" != *remotely* ]]'
$J wait ok1 >/dev/null
$J submit hold -- powershell -NoProfile -Command "Start-Sleep 25" >/dev/null; sleep 2
msg=$($J submit ok2 --remote-ok --input query.json -- "$cli" analytic query.json); check "--remote-ok relays when the local slots are full" '[[ "$msg" == *remotely* ]]'
$J wait ok2 >/dev/null; check "relayed --remote-ok job finished" '$J status | grep -q "^ok2 .*exit 0"'
$J kill hold >/dev/null
[ $fail -eq 0 ] && echo "SUMMARY jobs-remote-selftest: all checks passed" || echo "SUMMARY jobs-remote-selftest: FAILURES"
exit $fail
