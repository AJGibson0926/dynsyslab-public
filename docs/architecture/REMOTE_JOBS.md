# Remote jobs: any allowlisted operation on the other PC

[REMOTE_WORKERS.md](REMOTE_WORKERS.md) lets a second computer compute parameter-sweep chunks. This page adds a second
job kind on the same coordinator, worker, token and build check: a **generic job**, one allowlisted `dynsyslab-cli`
operation (or a tool spec the worker machine has approved) with its input files, run on the worker at BelowNormal
priority, with its result files returned and verified. It is for heavy analytic queries, certificates and tools that
you would otherwise run through `tools/streams/jobs.sh` on this machine.

Nothing about sweep chunks changes. Generic jobs use separate `/v1/gjob/` endpoints and their own files under
`<archive root>/job_manager/remote/`. A worker leases a sweep chunk first and a generic job only when no chunk is queued.

Code: `workflow/native/src/RemoteJob*.cpp` (library `dynsyslab_remote`), public API
`dynsyslab/workflow/RemoteJobs.hpp`; CLI `dynsyslab-cli queue rjob ...`; shell front end `tools/streams/jobs.sh submit
--remote` (`tools/streams/jobs-remote.ps1`). Test: `dynsyslab_remote_job_tests` (loopback).

## What a job is

A job specification (`dynsyslab.remote-job/v1`) holds:

| Field | Meaning |
| --- | --- |
| `op` | an allowlisted verb, or `tool:NAME` |
| `args` | positional arguments; any path in them is relative to the job's work folder |
| `inputs` | files `{path, sha256, size}` placed in the work folder before the job starts |
| `outputs` | files the job must write; each comes back with its SHA-256 |
| `heartbeat` | optional file whose last line (a JSON object) is the job's heartbeat |
| `timeout_seconds`, `threads` | wall-time budget (default 3600, at most 7 days) and slots the job counts for |
| `cache_key` | free text; change it to force a recomputation |

The **job id** is the first 24 hex characters of the SHA-256 of `(op, args, input paths and hashes, outputs, cache_key,
threads)`. The name, timeout and heartbeat are not part of it. Submitting the same work again is the same job: an
unfinished one is not duplicated, and a finished one is returned as it is (nothing is recomputed or re-uploaded).
Standard output and standard error are always returned as `stdout.txt` and `stderr.txt`.

## Safety

- **Allowlist.** `queue rjob ops` lists the verbs: `analytic`, `special-function`, `mathematics`, `periodic-analysis`,
  `koopman-spectral`, `observable`, `observable-closure`, `lie-algebra`, `krom-audit`, `research`, `phase-space`. They
  read a query file and print JSON. The worker runs `dynsyslab-cli VERB ARGS...` with no shell, so no argument is
  interpreted. Anything else is refused by the client, again by the coordinator (HTTP 422) and by the worker.
- **Tools.** `tool:NAME` runs `tools/jobs/NAME.json` from the worker's tool checkout, and only when that
  spec contains `"remote_ok": true` and starts with `py`, `python` or `python3`. The coordinator cannot add tools to the
  worker's approved set.
- **Paths.** Every input, output, heartbeat and argument path must be relative with no `..`, drive or root; the work
  folder is private to the job and is deleted after delivery.
- **Token.** Every request carries the shared token as for sweeps (REMOTE_WORKERS.md). A specification that contains the
  token is refused; the token is never written to a spec, a state file or a log (the test scans for it).
- **Resources.** The worker process and each job run at BelowNormal (never higher). The job and its whole process tree are
  in one Windows job object: killed on timeout (exit 124), on cancellation, or if the worker dies. Each worker host may
  hold at most `--job-slots` slots (default 4) of generic jobs on the coordinator; the worker's own `--workers N` (clamped
  to cores minus two) bounds what it leases at once.
- **Files.** Inputs are sent only when named with `--input`, by content hash, once (the coordinator and the worker both
  keep a content-addressed cache), at most 64 MiB each. A larger file is refused with its size in the message; archives
  are never staged implicitly.

## Lifecycle, idempotence and resume

`queued` to `leased` (attempt n, worker `remote:HOST/slot`) to `done` or `failed`; `cancelled` from `queued`.
A job is leasable only when every input blob is present. The worker heartbeats every 20 s (CPU seconds, the heartbeat
file's last line); a lease silent for 120 s returns to `queued`, and after 3 attempts the job fails. Every state change is
a file write, so a coordinator restart loses nothing. The worker keeps a finished job's `result.json` and files under
`<scratch>/gjobs/ID/` until the coordinator has them: a restarted worker delivers instead of recomputing. Delivery retries
over a broken link for 30 minutes; a damaged upload is resent. `done` is idempotent. A job whose exit code is not 0, whose
declared output is missing, or whose uploaded hashes disagree is `failed` with the reason in `error`.

## Using it

On the coordinator machine (the one the user works on), once per session:

```powershell
$env:DYNSYSLAB_CLI = 'C:\DynSysLab\bin-coordinator\dynsyslab-cli.exe'        # the same build the coordinator runs
$env:DYNSYSLAB_COORDINATOR = '100.x.y.z:8765'                                # or ~/.dynsyslab/remote-coordinator.txt
```

Relay a job with the job scheduler. Paths are relative to the current folder:

```
bash tools/streams/jobs.sh submit cert1 --remote --input query.json --expect result.json --timeout 7200 -- analytic query.json
bash tools/streams/jobs.sh submit cert2 --remote-ok --input q2.json -- "$DYNSYSLAB_CLI" analytic q2.json   # local if a slot is free
bash tools/streams/jobs.sh status           # remote jobs show as remote:leased@HOST with the heartbeat and CPU
bash tools/streams/jobs.sh wait cert1       # brings back --expect files, NAME.out (stdout) and NAME.err
bash tools/streams/jobs.sh kill cert1       # cancel (a running job stops at its next heartbeat)
```

With `--remote-ok` the command must also be runnable here, so give it as `-- /path/to/dynsyslab-cli VERB ARGS`; the client strips the program name when it relays. `--remote-ok` runs the job locally when a local slot is free and relays it only when all local slots are taken and the worker
reports free ones. A relayed job has no local process: its record in `research/_jobs/NAME.json` has state `remote`, which the
local runner does not count against the slot limit. `--host NAME` pins a job to one worker host. `--progress FILE` becomes the
heartbeat; `--output FILE` is expected back.

The same commands without the shell front end:

```
dynsyslab-cli queue rjob submit --name cert1 --input query.json --expect result.json -- analytic query.json
dynsyslab-cli queue rjob status ID | --all
dynsyslab-cli queue rjob fetch ID --into DIR          # every output, SHA-256 verified
dynsyslab-cli queue rjob cancel ID | capacity | ops
```

## Enabling it on the worker PC

A worker or coordinator must run the same build as the other (the existing build check applies to generic leases too).
After this feature is built into the coordinator's bin copy, the coordinator is restarted from it once, the worker bootstrap
(REMOTE_WORKERS.md step 4) is rerun to fetch the new bundle, and the worker restarted. No further install: the generic
jobs use the same token and port. The worker finds its tool checkout, in order, from `--repo DIR`, the environment variable
`DYNSYSLAB_TOOL_REPO`, then the `tool-repo` folder beside its `dynsyslab-cli.exe`. The bundle carries that folder: `dynsyslab-cli queue bundle
stage-tools --repo DIR [--bin-dir BIN]` copies the `remote_ok` specs and the Python files they run (their folder's `*.py`, plus
`tools/hr` for `tools/two_koopman`) into `BIN/tool-repo` with `tool-repo-manifest.json` (commit, tools, files). The folder is part
of the build digest, so staging new tools and restarting the coordinator makes every worker update and restart on the next idle
moment. Refresh after changing tools: stage into the coordinator's runtime bin, restart the coordinator. `tool:remote_probe`
prints the worker's Python, numpy and scipy versions.
`tool:remote_pip_install` makes a fresh worker ready: it runs exactly `pip install --user --only-binary=:all: numpy==2.1.3 scipy==1.14.1`
(default PyPI index, no arguments accepted, `--selftest` prints the command without running it). It is the only package installer
the relay offers; there is deliberately no general remote pip.

```powershell
& $Cli queue worker --coordinator archive-host:8765 --workers 4 --scratch D:\DynSysLabWorker\scratch `
  --token-file "$env:USERPROFILE\.dynsyslab\remote-token.txt" [--repo C:\src\dynsyslab]
```

`--generic-jobs off` makes a worker refuse generic jobs. On the coordinator, `queue coordinator --job-slots N` or the embedded
coordinator's `genericJobSlots` sets the per-host cap; `queue coordinator status` shows `generic_jobs` counts.

## Protocol

All endpoints are `POST /v1/gjob/NAME` with the token header; bodies are JSON except the two binary uploads.

| Endpoint | From | Purpose |
| --- | --- | --- |
| `submit` | client | queue a spec; the reply lists input hashes the coordinator still needs |
| `blob` | client | upload one input (header `x-dynsyslab-sha256`); verified |
| `lease`, `input` | worker | take a job (build digest checked, host policy and slot cap applied); fetch an input by hash |
| `beat` | worker | CPU and heartbeat line; the reply says whether to continue (false after `cancel` or a lost lease) |
| `output`, `done` | worker | upload each output (hash verified), then the exit code and the list of hashes; the coordinator re-hashes what it stored |
| `release` | worker | give a lease back unspent (worker stopping) |
| `status`, `fetch`, `cancel`, `capacity` | client | job state; one output (the client verifies its SHA-256); cancel; slots and queue |

Limits of this version: operations that write archives (`run`, `sweep`) are not allowlisted; a running job's stdout is
available only when it finishes; capacity counts hosts that polled within 30 s.
