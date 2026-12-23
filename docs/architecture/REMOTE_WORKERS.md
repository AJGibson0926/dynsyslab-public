# Remote workers

A second computer can compute queue jobs for the machine that owns the archive root. The owner runs a
**coordinator**; the other machine runs a **worker**. The worker leases a job, computes it with the
same workflow code into a scratch folder, and uploads the result. The coordinator verifies the upload
and publishes it through the local publication path. Status files, the sweep point store, `campaign
validate` and the Viewer cannot tell a remote chunk from a local one, except that `workers[].host`
names the remote computer.

Remote leases cover **parameter-sweep chunks** (the bulk work). Allowlisted analytic operations and approved tools
run as generic remote jobs on the same coordinator and worker: see [REMOTE_JOBS.md](REMOTE_JOBS.md). Other queue job
kinds stay with local `queue serve` workers.

This page is a complete runbook. Every command prints JSON and takes `--help`. Codex, Claude or a
person can follow it without any other context.

Library `dynsyslab_remote` (`workflow/native/src/Remote*.cpp`); C++ API
`dynsyslab/workflow/Remote.hpp`; CLI `dynsyslab-cli queue coordinator|worker|token|bundle|hosts|host`.

## Example machines

These examples use two placeholder machines on one Tailscale tailnet. Substitute your own names and addresses.

| Role | Name | Tailscale address |
| --- | --- | --- |
| Coordinator (owns the archive root) | `archive-host` (laptop) | `192.0.2.10` |
| Worker | `compute-worker` (desktop PC) | `100.64.10.21` |

The port is `8765` (any free port works; use the same one everywhere).

## Prerequisites

- Both machines are on the same tailnet and `tailscale ping` reaches the other one.
- The coordinator machine has a DynSysLab build (this page calls its `dynsyslab-cli.exe` `$Cli`).
  Run long-lived processes from a **copy** of a bin folder, never from a build directory, so a later
  build can still link.
- The worker machine needs nothing but Windows PowerShell 5.1 or later and the Microsoft Visual C++
  2015–2022 x64 runtime (installed with most software; the bootstrap reports a missing
  `VCRUNTIME140.dll` if not). It does not need a release: it downloads the coordinator's own build.
- An inbound firewall rule on the coordinator (step 2). The worker only connects outward.

## Setup, once

### 1. Token (coordinator machine)

The token is a shared secret. Every request carries it in the `X-DynSysLab-Token` header. It is never
printed, logged or put in a URL.

```powershell
$Cli = 'C:\DynSysLab\bin-coordinator\dynsyslab-cli.exe'   # a copy of your bin folder
New-Item -ItemType Directory -Force "$env:USERPROFILE\.dynsyslab" | Out-Null
& $Cli queue token new "$env:USERPROFILE\.dynsyslab\remote-token.txt"
```

Success:

```json
{"characters":64,"created":true,"path":"C:/Users/<you>/.dynsyslab/remote-token.txt","permissions":"current user and SYSTEM only (protected ACL)","schema":"dynsyslab.remote-token/v1"}
```

Copy the file to the same place on the worker machine over a channel you trust, for example
Taildrop (`tailscale file cp "$env:USERPROFILE\.dynsyslab\remote-token.txt" compute-worker:`) and then,
on the PC, move it out of Downloads and restrict it:

```powershell
New-Item -ItemType Directory -Force "$env:USERPROFILE\.dynsyslab" | Out-Null
Move-Item "$env:USERPROFILE\Downloads\remote-token.txt" "$env:USERPROFILE\.dynsyslab\remote-token.txt"
icacls "$env:USERPROFILE\.dynsyslab\remote-token.txt" /inheritance:r /grant:r "${env:USERNAME}:F"
```

`--force` replaces a token; copy the new file to every worker afterwards.

### 2. Firewall rule (coordinator machine, administrator PowerShell)

This is your security setting; DynSysLab never creates or changes it. The rule admits TCP 8765 only
on the Tailscale address and only from tailnet addresses (100.64.0.0/10):

```powershell
New-NetFirewallRule -DisplayName 'DynSysLab coordinator (Tailscale)' -Direction Inbound -Action Allow `
  -Protocol TCP -LocalPort 8765 -LocalAddress 192.0.2.10 -RemoteAddress 100.64.0.0/10 -Profile Any
```

Remove it with `Remove-NetFirewallRule -DisplayName 'DynSysLab coordinator (Tailscale)'`.

### 3. Start the coordinator (coordinator machine)

An archive root has one scheduler (`queue serve`, [SCHEDULER.md](SCHEDULER.md)), and a remote lease is
a claim of that scheduler, so the coordinator runs inside it. Two ways:

**A. Local and remote workers (usual).** Start the root's scheduler with the coordinator options:

```powershell
& $Cli queue serve --archive-root D:\archives\main --workers 6 `
  --coordinator-listen 192.0.2.10:8765 --token-file "$env:USERPROFILE\.dynsyslab\remote-token.txt"
```

`sweep serve`, `sweep submit --detach` and `queue serve --detach` pass the two options on as well. With
a coordinator the scheduler does not idle-exit; `queue coordinator stop` stops it. A scheduler already
running without the options must be restarted with them (between chunks when you can: a restart
discards the progress of chunks running locally). Form A writes `remote coordinator listening on ...`
to stderr.

**B. Remote workers only**, when no scheduler runs:

```powershell
& $Cli queue coordinator --listen 192.0.2.10:8765 --archive-root D:\archives\main `
  --token-file "$env:USERPROFILE\.dynsyslab\remote-token.txt"
```

It takes the root's scheduler lock itself (no local workers) and refuses to start (exit 3,
`"started":false`, naming the running scheduler) when a scheduler already serves the root. It binds
only the given address, prints one `ready` line and serves until stopped:

```json
{"archive_root":"D:/archives/main","build":{"commit":"...","digest":"3f9c...","modified":true,"platform":"windows-x64","version":"0.12.2"},"listen":"192.0.2.10:8765","operation":"coordinator","port":8765,"schema":"dynsyslab.remote-cli/v1","state":"ready"}
```

### 4. Bootstrap the worker (worker machine, once per coordinator build)

The coordinator serves a zip of its own bin folder (`GET /v1/bundle`, with its SHA-256 at
`/v1/bundle/info`). Print the bootstrap on the coordinator machine:

```powershell
& $Cli queue bundle script --coordinator archive-host:8765 --workers 8 `
  --token-file 'C:\Users\<pc-user>\.dynsyslab\remote-token.txt' --scratch 'D:\DynSysLabWorker\scratch' `
  --output "$env:USERPROFILE\Desktop\dynsyslab-bootstrap.ps1"
```

The script it writes is the following (with your values). Paste it into PowerShell on the worker:

```powershell
$ErrorActionPreference = 'Stop'
$Coordinator = 'http://archive-host:8765'
$TokenFile = 'C:\Users\<pc-user>\.dynsyslab\remote-token.txt'
$Scratch = 'D:\DynSysLabWorker\scratch'
$Headers = @{ 'X-DynSysLab-Token' = (Get-Content -Raw -LiteralPath $TokenFile).Trim() }
$Info = Invoke-RestMethod -Method Get -Uri "$Coordinator/v1/bundle/info" -Headers $Headers
$Root = Join-Path $env:LOCALAPPDATA 'DynSysLab\remote-worker'
$Dest = Join-Path $Root ('build-' + $Info.build.digest.Substring(0, 12))
New-Item -ItemType Directory -Force -Path $Root | Out-Null
$Zip = "$Dest.zip"
Invoke-WebRequest -UseBasicParsing -Method Get -Uri "$Coordinator/v1/bundle" -Headers $Headers -OutFile $Zip
$Hash = (Get-FileHash -Algorithm SHA256 -LiteralPath $Zip).Hash.ToLowerInvariant()
if ($Hash -ne $Info.sha256) { Remove-Item -LiteralPath $Zip; throw "bundle digest $Hash is not $($Info.sha256)" }
if (Test-Path -LiteralPath $Dest) { Remove-Item -Recurse -Force -LiteralPath $Dest }
Expand-Archive -LiteralPath $Zip -DestinationPath $Dest
Remove-Item -LiteralPath $Zip
$Cli = Join-Path $Dest 'dynsyslab-cli.exe'
& $Cli queue bundle verify $Dest
if ($LASTEXITCODE -ne 0) { throw 'bundle verification failed' }
Write-Host "Installed in $Dest. Start the worker with:"
Write-Host "& '$Cli' queue worker --coordinator archive-host:8765 --token-file '$TokenFile' --workers 8 --scratch '$Scratch'"
```

Success: `queue bundle verify` prints `{"ok":true,"problems":[],...}` and the script prints the worker
command. The first request builds the zip on the coordinator (a few seconds). Use the MagicDNS name
(`archive-host`) or the address (`192.0.2.10`); both work.

### 5. Start the worker (worker machine)

```powershell
$Cli = "$env:LOCALAPPDATA\DynSysLab\remote-worker\build-<digest>\dynsyslab-cli.exe"   # printed by the bootstrap
& $Cli queue worker --coordinator archive-host:8765 --workers 8 --scratch D:\DynSysLabWorker\scratch `
  --token-file "$env:USERPROFILE\.dynsyslab\remote-token.txt"
```

`--workers N` is the number of chunks computed at once (one core each; leave a core or two for the
desktop). `--max-threads N` caps threads per job. It prints a `starting` line, then runs until stopped,
reconnecting with exponential backoff (2 s up to 60 s) whenever the link drops.

The worker is clamped like every DynSysLab compute process (SCHEDULER.md, "Machine safeguards"): it runs at BelowNormal priority, defaults to half the logical cores, and never uses more than logical cores minus two, so the worker machine stays usable.

For continuation, the coordinator sends the saved predecessor and any known
orbits that can seed a step in the leased chunk. A line that joins an existing
branch can also read between its join point and its first parameter value.
Lease heartbeats update progress using the chunk range recorded at assignment.

## Run at Windows logon

Use the task installer in a source checkout or copy its two PowerShell scripts together.
On the worker, use the same token file and scratch folder as the manual setup.

```powershell
.\tools\Install-DynSysLabRemoteTask.ps1 -Role Worker -Endpoint archive-host:8765 `
  -TokenFile "$env:USERPROFILE\.dynsyslab\remote-token.txt" -Scratch D:\DynSysLabWorker\scratch -Workers 8 -Start
```

On the archive host, point the coordinator task at a stable copy of the CLI.

```powershell
.\tools\Install-DynSysLabRemoteTask.ps1 -Role Coordinator -Endpoint 192.0.2.10:8765 `
  -TokenFile "$env:USERPROFILE\.dynsyslab\remote-token.txt" -ArchiveRoot D:\archives\main -Cli $Cli -Start
```

The tasks run hidden under the installing user's account at logon. The worker fetches and
verifies the coordinator's bundle, checks its SHA-256, and keeps each installed build in a
separate directory. Its supervisor waits for active chunks to publish before restarting its
own worker on an updated build. A manually started worker using the same scratch directory
can continue until it exits. Native reconnects continue between supervisor checks.
The coordinator task uses the normal scheduler lock if a coordinator already serves the root.

Inspect the task in Task Scheduler and its `supervisor.log` under the task's directory in
`%LOCALAPPDATA%\DynSysLab`. Omit `-Start` to install for the next logon without starting a process.
Use the normal clean stop commands before disabling or replacing a running task.

## What success looks like

On the coordinator machine:

```powershell
& $Cli queue coordinator status --archive-root D:\archives\main
& $Cli queue hosts --archive-root D:\archives\main
```

`coordinator status` shows `"running":true` and, under `hosts`, `compute-worker` with its CPU, build and
counters (`leased`, `completed`, `failed`). `queue hosts` lists each host with `"connected":true`, its
policy and its running leases (job, progress, heartbeat age).

In the sweep's `status.json` (and therefore the Viewer's running-job strips and run indicator) each
chunk the PC computes appears in `workers[]` with `"host":"compute-worker"`, `"alive":true`,
`points_done` and `current_point_fraction`. A remote worker is alive while its heartbeat (every 20 s)
is younger than 120 s. Published chunks are ordinary chunk archives; each records the computing host
and CPU in `metadata_json.run_provenance.computed_by`, and the job result (`queue status ID`) carries a
`remote` block (host, worker, CPU, archive SHA-256 and bytes, compute seconds).

On the worker machine, `queue worker status --scratch DIR` shows `"running":true`, `"connected":true`,
each slot's job and progress, and counters.

## Stopping cleanly

| What | Command | Effect |
| --- | --- | --- |
| Worker, after its current chunks | `queue worker stop --scratch DIR` | No new leases; running chunks finish and publish, then it exits. |
| Worker, now | `queue worker stop --scratch DIR --now` (or Ctrl+C) | Running chunks are given back to the queue without spending an attempt; it exits. |
| One host, from the coordinator | `queue host drain compute-worker` | No new leases for it; running ones finish. `queue host allow compute-worker` undoes it. |
| Revoke a host | `queue host revoke compute-worker` | Every request from it is refused; its leases are requeued at once. |
| Coordinator (in form A, with its scheduler) | `queue coordinator stop --archive-root ROOT` (or Ctrl+C) | Stops serving. Leases still running on workers are requeued 120 s after their last heartbeat, by the next scheduler's steward. Workers keep retrying and resume when it returns. |

Stop the worker before the coordinator when you can: then nothing waits for a 120 s timeout.

## Troubleshooting

| Symptom | Cause and remedy |
| --- | --- |
| Worker exits with code 5, `"state":"refused"`, `"error":"build mismatch: ..."` | The coordinator runs a different build (version, commit or binaries). Rerun the bootstrap (step 4); it installs the coordinator's current build in a new folder. |
| `"error":"token refused"` (HTTP 401) | The token files differ. Copy the coordinator's file to the worker again. |
| `"error":"host compute-worker is revoked"` (HTTP 403) | `queue host allow compute-worker --archive-root ROOT` on the coordinator. |
| Worker status shows `"connected":false`, `last_error` "cannot connect to archive-host:8765" | Coordinator not running, firewall rule missing, wrong port, or Tailscale down. Check `queue coordinator status` on the coordinator, `Get-NetFirewallRule -DisplayName 'DynSysLab coordinator (Tailscale)'`, and `Test-NetConnection 192.0.2.10 -Port 8765` from the worker. |
| Coordinator does not start: "cannot listen on 192.0.2.10:8765" | The address is not this machine's (Tailscale down or a different address) or the port is in use. |
| Coordinator does not start: "a coordinator ... already serves this archive root" | One coordinator per archive root: stop the other one, or `queue coordinator status` to find it. |
| `queue coordinator` prints `"started":false`, "a scheduler already serves this archive root" | Use form A: restart that scheduler (`queue scheduler` names it) with `--coordinator-listen` and `--token-file`. |
| A chunk shows `"alive":false` in the status, sweep `stalled` | The worker lost its link or its machine slept. After 120 s without heartbeats the lease is requeued (`message` "requeued: remote worker ... silent ...") and computed again by the next worker. A job is failed only after `retry_limit + 3` lost attempts. |
| Bootstrap: "bundle digest ... is not ..." | The download was damaged or the coordinator restarted with another build in between; run it again. |
| Bootstrap or worker: `VCRUNTIME140.dll` was not found | Install the Microsoft Visual C++ 2015–2022 x64 Redistributable on the worker. |
| Sweep runs only locally | Remote leases take only sweep chunks; a chunk waiting for its predecessor (continuation) is leased when that one publishes. |

## Controlling it from a chat session on the worker (Bridge option)

A Claude session in DynSysLab on the PC with Remote Control on can be messaged from the laptop or a
phone to run the bootstrap and to start or stop the worker. It runs exactly the commands above:
`queue bundle verify`, `queue worker ...`, `queue worker status`, `queue worker stop`. The session never
needs the token's value: the commands read the token file. Do not paste the token into the chat.

## How it works

### Protocol (`dynsyslab.remote/v1`, protocol version 1)

HTTP/1.1, one request per connection, `Content-Length` bodies, JSON except file transfers. Every
request carries `X-DynSysLab-Token`; a wrong token gets 401 and nothing else.

| Endpoint | Request | Answer |
| --- | --- | --- |
| `POST /v1/hello` | protocol, host, build (version, commit, platform, digest), machine, workers | 200 with heartbeat and lease intervals, or 409 with `remedy` on a protocol or build mismatch |
| `POST /v1/lease` | host, slot, build digest | `job` (id, attempt, worker, manifest), point-store `records`, input `files` (path, SHA-256, size), or `job: null` |
| `POST /v1/file` | job, attempt, worker, path (one of the lease's inputs) | the file, with `X-DynSysLab-Sha256` |
| `POST /v1/heartbeat` | job, attempt, worker, fraction, message, points done, current point fraction | `continue: true`, or false with the reason (cancelled, paused, requeued, revoked) |
| `POST /v1/result` | the chunk archive bytes; headers job, attempt, worker, archive flag, SHA-256, compute seconds | 200 with the job result, 422 on a damaged upload (sent again) or a result that does not fit the job |
| `POST /v1/fail` | job, attempt, worker, error, `release` | requeued under the retry limit, or given back unspent with `release` |
| `GET /v1/bundle/info`, `GET /v1/bundle` | — | the bundle digest and build; the zip |
| `GET /v1/status` | — | the coordinator status |

The HTTP layer (`RemoteHttp.hpp`, RFC 9112 framing over Winsock or POSIX sockets) is about 400 lines
behind a four-function interface, so a full HTTP library can replace it.

### Build identity

Both ends must run the same build. The build digest is the SHA-256 of the sorted list of (relative
path, SHA-256) of the bin folder's `.exe` and `.dll` files, test executables excluded. A worker
unpacked from the coordinator's bundle therefore has the coordinator's digest exactly, and any other
build (even one from the same commit with other uncommitted changes) is refused at `hello` and at
every lease.

### Leases

A lease is a claim through `JobStore::claimNext` with the local rules (dependencies, array caps, spec
claims), restricted by `AdmissionPolicy::accept` to sweep chunks. It is a claim of the root's single
scheduler (the coordinator runs inside it, or holds its lock), with the scheduler's priority and
fair-share order; a chunk's plan reference is expanded to its full job before it is shipped. The job is running with
process id 0, worker `remote:<host>/<slot>` and host `<host>`. `recoverOrphans` never probes a remote
process; instead `JobStore::recoverRemoteLeases` (coordinator steward every 5 s, and every `queue serve`
steward) requeues a remote lease whose heartbeat (`updated_utc`) is older than 120 s, while attempts
≤ retry_limit + 3. `JobStore::releaseRemoteLease` gives a lease back without spending an attempt. A
pause request is acknowledged at the next heartbeat; a cancelled or requeued job tells its worker to
stop. The recovery update checks the observed attempt and heartbeat timestamp before
requeueing or failing a lease. A heartbeat that arrives during recovery preserves that lease.
The coordinator returns leases and acknowledges heartbeats without rebuilding the sweep summary
when its steward is enabled. Summary work runs separately from lease recovery and coordinator status. A sweep
summary resolves each archive path once even when it contains many orbits. Preparing a lease
queries the point store and hashes missing files outside the lock used by heartbeats.

Remote leases count as running jobs for `queue serve --max-running` admission.

### Inputs: the point store

A sweep chunk reads the point store: known orbits are reused, and continuation starts from final
states stored in other chunk archives. With each lease the coordinator ships the point-store records
the chunk can read (its own orbits, the previous point's, and for continuation the known orbits of each
branch between the origin or the previous point and the chunk's last point) and, for continuation,
the chunk archives they name, with their SHA-256. The worker caches archives by digest (they are
immutable), installs the records in a scratch archive root and runs the job there with the queue's own
path (`queuedJob`, `runCheckpointed`), so the unchanged chunk code sees the store it would see locally.

### Publication

The upload's SHA-256 is checked, the archive is read back and must be this chunk's (sweep id, first
point, point count), and it is placed where a local run puts it. The coordinator then runs the job's
own publication path: the chunk code finds its archive and records its orbits in the point store,
writes the campaign manifest and registry record and refreshes the status. The job completes with the
same result document as a local run plus the `remote` block. An upload without an archive (every orbit
was already known) is accepted only when the point store holds every orbit of the chunk.

### Provenance

The worker runs each job under `core::ScopedRunProvenance`, so every archive it writes records
`run_provenance.computed_by` (host, CPU, logical cores, worker, coordinator, job, attempt, build). The
numerics are the same code; the record keeps results attributable.

### Files

| Path | Content |
| --- | --- |
| `<root>/job_manager/remote/coordinator.json` | `dynsyslab.remote-coordinator/v1` status (written every 5 s) |
| `<root>/job_manager/remote/coordinator.stop` | stop request |
| `<root>/job_manager/remote/hosts.json` | hosts seen |
| `<root>/job_manager/remote/host-policy.json` | drain / revoked hosts |
| `<root>/job_manager/remote/bundle/dynsyslab-<digest>.zip` | the served bundle |
| `<scratch>/worker-status.json`, `<scratch>/worker.stop` | worker status and stop request |
| `<scratch>/leases/<job>-<attempt>/` | one lease's scratch archive root, removed after upload |
| `<scratch>/cache/<sha256>.npz` | input chunk archives |

## C++ API

`dynsyslab/workflow/Remote.hpp`: `RemoteCoordinator` (start, `port`, `steward`, `status`, `stop`),
`runRemoteCoordinator`, `remoteCoordinatorStatus`, `requestRemoteCoordinatorStop`, `remoteHosts`,
`setRemoteHostPolicy`, `runRemoteWorker`, `remoteWorkerStatus`, `requestRemoteWorkerStop`,
`newRemoteToken`, `readRemoteToken`, `remoteTokenMatches`, `localRemoteBuild`, `remoteBuildMismatch`,
`createRemoteBundle`, `verifyRemoteBundle`, `remoteBootstrapScript`. Job store:
`JobStore::markRemoteLease`, `recoverRemoteLeases`, `releaseRemoteLease`, `remoteLeases`,
`AdmissionPolicy::accept`.

## Tests

`dynsyslab_remote_protocol_tests`: HTTP framing and a live round trip, the token file and its
comparison, bundle and folder digest verification, refusal of a wrong token, build, protocol and a
revoked host. `dynsyslab_remote_loopback_tests`: a coordinator on 127.0.0.1 and an in-process worker
compute a continuation sweep and a plain sweep; the status shows the remote host alive, a released
lease returns unspent, a silent lease is requeued, every chunk publishes and validates with the remote
host in its provenance.

## Tool checkout in the bundle

The bundle includes `tool-repo/` (the `remote_ok` tool specs and their Python files, from `queue bundle stage-tools`), so a worker started from an unpacked bundle runs `tool:` jobs with no `--repo`. It counts in the build digest: a tool change propagates through the same drain-and-restart update as a binary change. See REMOTE_JOBS.md.
