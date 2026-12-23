#!/usr/bin/env bash
# Usage: bash tools/streams/jobs.sh submit NAME [--queue] [--timeout S] [--threads N] [--progress F] [--output F] [--resume]
#          [--cache-key F...] -- CMD... | status | wait NAME | kill NAME      (see jobs.ps1)
# Arguments travel in an environment variable so PowerShell does not parse "--" or flags. POSIX paths that exist (/c/..., /tmp/...)
# become Windows paths, because the command and the files are opened by Windows programs. Records go to the MAIN checkout's
# research/_jobs so that the slot limit is shared by every worktree.
here=$(dirname "$0")
args=()
for a in "$@"; do
  if [[ "$a" == /* && -e "$a" ]]; then a=$(cygpath -m "$a"); fi
  args+=("$a")
done
export JOBS_ARGS=$(printf '%s\x1f' "${args[@]}")
export JOBS_CWD=$(pwd -W 2>/dev/null || pwd)
if [ -z "$JOBS_DIR" ] && [ -z "$JOBS_ROOT" ]; then
  main=$(git -C "$here" worktree list --porcelain 2>/dev/null | sed -n '1s/^worktree //p')
  [ -n "$main" ] && export JOBS_ROOT=$(cygpath -w "$main")
fi
[ -n "$JOBS_DIR" ] && export JOBS_DIR=$(cygpath -w "$JOBS_DIR")
exec powershell -NoProfile -ExecutionPolicy Bypass -File "$(cygpath -w "$here/jobs.ps1")"
