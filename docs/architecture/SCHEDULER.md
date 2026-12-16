# Campaign and job scheduler

The native queue ([JOB_QUEUE.md](JOB_QUEUE.md)) schedules every job of an archive root, and the
campaigns and sweeps ([PARAMETER_SWEEPS.md](PARAMETER_SWEEPS.md)) are job arrays in it. This page
describes how they are submitted, claimed, retried, controlled and watched. After submission every
step is deterministic.

| Concern | Where |
|---|---|
| Claim rules, read from the scheduling index | `native/src/JobReadiness.cpp`, `JobScheduling.cpp` (`JobStore::claimNext`) |
| Control over many jobs, readiness, counts | `native/src/JobArrayControl.cpp` (`JobStore::cancelJobs`, `pauseJobs`, `resumeJobs`, `setPriority`, `readiness`, `arrayCounts`, `state`) |
| One-transaction registration, spec bindings, duplicates | `native/src/CampaignRegistry.cpp` (`registerCampaign`, `campaignForSpec`, `bindSpec`, `markDuplicate`) |
| Content ids, plan references | `workflow/native/src/QueuePlanRef.cpp` |
| Single scheduler, control, dedupe, migration, `queue top` | `workflow/QueueControl.hpp`: `QueueService.cpp`, `QueueControl.cpp`, `QueueTop.cpp` |
| Plans by reference, identity, benchmark | `workflow/QueueControl.hpp`: `QueueIdentity.cpp` (`expandedJob`, `campaignIdentity`, `campaignJobs`), `QueueBenchmark.cpp` |
| CLI | `queue serve|top|scheduler|migrate|expand|benchmark`, `campaign cancel|pause|resume|priority|dedupe|repair|identity|jobs`, `sweep submit|serve|cancel|pause|resume|priority|queue` |

Every command above prints JSON and answers `--help` with a `dynsyslab.cli-help/v1` document (usage,
options, output schema, the C++ function behind it), for example
`dynsyslab-cli campaign resume --help`. The [runbook](#runbook) below needs nothing but the CLI.

## Submission is idempotent

A campaign's id is a content hash of its normalized spec: the resolved job without `label`, `queue`,
`execution`, `campaign.id`, `campaign.point_range`, `campaign.systems_per_job` and the sweep's resolved
`origins` and `status_interval_seconds`. Numbers are rounded to 12 significant digits, as for the
point store's keys. The id is the hash's first 16 hex digits, and the full hash is bound to the id in
`campaign_specs`. So the same settings, axes and starts always give the same campaign, whatever the
label or chunk size.

- Submitting a spec whose campaign exists returns that campaign (`existing_campaign: true`; `sweep submit`
  reports `existing: true`). Its failed, cancelled, paused or quarantined jobs are requeued with a fresh
  retry budget. Resubmitting after a failed or partial run therefore resumes it.
- A registration that was interrupted before it was one transaction (older binaries registered chunk
  by chunk) is completed on resume or resubmission: the chunks of the stored plan that have no record
  are registered in one transaction (`CampaignRegistry::addMissingChunks`), with deterministic ids, each
  after the chunk before it in its line. Fully known chunks are published, not queued. A campaign whose
  chunks have other boundaries (`campaign restructure`, `campaign repair`) is not completed.
- Registration is one SQLite transaction (`CampaignRegistry::registerCampaign`): the plan, the spec
  binding, every chunk record and every queue job. Chunk job ids are deterministic too
  (`chunkJobId(campaign, first point, points)`). Two concurrent submits of one spec register it once:
  the second finds the plan and returns it.
- The point store's member rows and the publication of fully known chunks happen before that
  transaction. Both are idempotent (members are replaced per sweep, a published chunk is not recomputed).
- An explicit `campaign.id` still names a campaign.

## Plans stored once

A chunk job no longer embeds its campaign's plan. Its manifest is a `dynsyslab.campaign-plan-ref/v1`
reference: label, campaign id, point range and queue block, a few hundred bytes. The plan is stored once
in `campaign_plans`. `JobQueue::runNext`, `JobQueue::find`, command-template runs and `campaign
restructure` expand the reference into exactly the job that was stored before: the plan with those
four fields set. Jobs with full manifests stay readable unchanged. `queue migrate --compact` rewrites
them as references, but only where the expansion reproduces the stored manifest byte for byte.

## One scheduler per archive root

`queue serve` holds `job_manager/scheduler.lock`. The lock is exclusive and, on Windows, deleted when
the process dies; on POSIX it is an `flock`. The scheduler describes itself in
`job_manager/scheduler.json` (`dynsyslab.queue-scheduler/v1`: process id, host, workers, admission, start
time, and a heartbeat rewritten every steward pass, 5 s). It is alive when the lock file exists and
its process runs (same host), or its heartbeat is younger than 120 s (another host). `queue scheduler`
prints this.

- A second `queue serve` finds the scheduler alive, prints it (`started: false`) and exits 0.
- `sweep submit` only enqueues. `--detach` (and `queue serve --detach`) starts `queue serve
  --idle-exit 900` in the background (log `job_manager/scheduler.log`) only if no scheduler is alive;
  otherwise it names the live one.
- `sweep serve ID` and `sweep run` serve the root's queue as its scheduler until the sweep settles.
  When a scheduler already serves the root they wait for the sweep to settle instead of serving.
- Workers: `--workers N`, or by default the machine's logical cores minus two, bounded by
  `--max-running` and `--pool-threads` (`schedulerWorkers`). Admission (threads, memory) still applies
  per claim.

## Claims

Claims read job data through the covering index `jobs_scheduling` (status, priority, array id and
index, array cap, spec key, threads, memory, not-before time, dependencies, id). Dependency statuses
come from `jobs_state` (id, status, pause flag), and aftercorr from `jobs_array_state`. Sweep claims
also look up registered chunk ranges and exact orbit keys through the campaign and point indexes.
Only the chosen job's manifest is loaded.

A queued job is claimable when:

1. its dependencies are met (Slurm semantics: afterok, afterany, afternotok, aftercorr). A dependency
   that can no longer be met cancels the job with the reason, and its own dependents follow in the same
   pass;
2. its retry backoff has passed (`not_before`);
3. its array is under `max_concurrent`, its spec key is not running, and it fits the pool (admission).

An exact unpublished orbit belongs to at most one running chunk. If two eligible queued sweeps share
an unpublished orbit, the sweep with fewer planned parameter points gets that work. The larger sweep
can claim a different ready chunk and reuse the shared result after publication. Equal-size sweeps
use the normal order below. An ineligible worker target or a waiting dependency does not reserve
shared work. The scheduling decision preserves each campaign's planned points and orbit memberships.

Among claimable jobs the scheduler takes the first claimable job of each job array (a campaign; jobs
outside arrays form one group), then chooses among those, deterministically, by:

1. the highest `priority` (`queue.priority`, an integer, default 0; give backfill and labelling jobs
   negative values; `campaign priority ID N` / `sweep priority ID N` change a campaign's jobs);
2. fair share: the array with the fewest running jobs (Kay & Lauder 1988, in its simplest form), so the
   continuation chains of several sweeps interleave instead of the oldest sweep taking every worker;
3. the oldest job (rowid).

The scan and the claim are one `BEGIN IMMEDIATE` transaction, so two workers never claim one job.

## Workers

Each worker of `queue serve` claims a job and computes it on its own thread. A monitor thread per running
job (`workflow/native/src/QueueMonitor.hpp`) does everything that waits on the store or the clock:

- every 100 ms it reads the job's state and pause request (index only), checks the wall time and any
  external probe, and sets atomic stop flags;
- at most once a second it writes the latest progress the computation reported.

The computation's cancellation check, made at every right-hand-side evaluation (`core/Execution.hpp`),
is therefore one atomic load, and the computation never waits for SQLite's write lock. A sweep chunk
refreshes the sweep's status file at most once per `status_interval_seconds` (default 5 s), and the
status reads job summaries without their manifests (`JobStore::findSummary`).

Throughput on the author's machine (i7-1260U, 15 W, 2 performance and 8 efficiency cores; driven
pendulum sweep of 96 orbits, 2,000-period transient; research/.../scheduler/FINDINGS.md) is the same for
one `queue serve --workers 4` as for four single-worker servers on separate roots (about 290 orbits per
minute each way, CPU per orbit within 5%), so the worker pool shows no in-process contention at 4 workers.
Throughput per worker falls as workers are added because the cores share a 15 W budget.

## Machine safeguards

On 2026-12-10 one `queue serve` with eight compute threads at High priority, with Windows power
throttling turned off, froze the author's 15 W laptop: no keyboard or mouse input, and Task Manager could
not end it. A hard reboot was needed. DynSysLab now prevents that itself (`workflow/ComputeGuard.hpp`):

- **Priority.**
  - Every `dynsyslab-cli` process runs at BelowNormal priority by default, so the desktop, input and
    Task Manager always come first.
  - `--compute-priority idle|below_normal|normal` chooses another level. Anything higher (`high`,
    `above_normal`, `realtime`) is refused with an error.
  - A watchdog thread checks every 5 s and lowers the priority again if anything raised it above Normal
    (a script, Task Manager, `Set-RunPriority.ps1` from an older checkout).
- **Workers.**
  - `queue serve`, `sweep serve` and `queue worker` default to half the logical cores (6 of 12 on the
    author's laptop).
  - An explicit `--workers` is capped at logical cores minus two.
- **No raising.** No DynSysLab tool raises priority above Normal or turns power throttling off for
  compute. `tools/streams/Set-RunPriority.ps1` accepts Idle, BelowNormal or Normal only.

## Failures, retries and recovery

- **Retries with backoff.** A failure is requeued while `attempts <= retry_limit`, not before
  `retry_backoff_seconds * 2^(attempt-1)` seconds (at most an hour; `queue.retry_backoff_seconds`,
  default 0). `sweep submit` defaults to `retry_limit` 2 and a 60 s backoff unless the spec sets them or
  an `execution_profile`.
- **A failed chunk in a continuation chain.** After its retries the chunk fails and its dependents
  are cancelled with the reason (shown as `blocked`). `sweep resume ID` / `campaign resume ID`, or
  submitting the sweep again, requeues the failed chunk and its cancelled chain in place, with the same
  job ids and dependencies, so the chain continues.
- **Crash recovery.** The scheduler's steward requeues running jobs of this host whose worker process
  has exited, in submission order (`recoverOrphans`), without charging the job until
  `retry_limit + 3` attempts. With one scheduler per root no other server can hold them. A chunk that
  had already published its archive is not recomputed.
- **Control.** `campaign|sweep cancel ID` cancels every unfinished job of the campaign. `pause`
  holds queued jobs and asks running ones to stop at their next safe boundary. `resume` requeues
  paused, quarantined, failed and cancelled jobs with a fresh retry budget. Each is one transaction over
  the registry's current chunk jobs; a job that `campaign repair` replaced is left alone.

## Observability

`queue top [--format text]` and `sweep queue [--format text]` (`dynsyslab.queue-top/v1`) show the
scheduler (alive, process, workers, heartbeat age), then for each campaign:

- running jobs;
- queued jobs by what they wait on: `ready`, `dependency` (with the states of the jobs waited on),
  `backoff`, `array_cap`, `spec_claim`, `admission`;
- blocked (cancelled by a failed dependency), failed, paused, quarantined, completed and cancelled jobs;
- throughput in jobs per hour over the last 10 minutes and the last hour, and the ETA of the
  unfinished jobs at the last hour's rate;
- `duplicate_of` for a campaign recorded as a duplicate.

The view reads the scheduling indexes and opens no write transaction.

## Duplicates and migration

`campaign dedupe [--apply] [--keep ID]... [--duplicate DUP=KEPT]...` groups registered campaigns by
spec hash. In each group it keeps a campaign: an explicit `--keep`, else the one with most published
chunks, then most completed jobs, then the oldest. `--duplicate` declares a pair whose specs differ.
Without `--apply` it only reports (`dynsyslab.campaign-dedupe/v1`). With `--apply` it does three things
for each duplicate:

- cancels the duplicate's unfinished jobs;
- records it in `campaign_duplicates`;
- binds its spec hash to the kept campaign, so a resubmission of either spec returns the kept one.

Plans, jobs, chunk archives and computed orbits are never deleted. The report also lists
`orphan_members`: point-store member rows (a sweep's planned orbits) of sweep ids that have no
registered plan, left by submissions that failed before registering. `--apply --prune-members` removes
those rows; the orbits they name stay in the point store. Run it while no submission is in progress,
since a submission records members just before it registers.

`queue migrate [--compact] [--compact-unstarted] [--vacuum]` (`dynsyslab.queue-migration/v1`):

1. Adds the columns `priority`, `retry_backoff` and `not_before` and the four indexes (any new binary
   does this when it opens the store). Older binaries keep working: they name their columns and
   ignore the new ones. On a large store, `CREATE INDEX` reads the table once (seconds).
2. Binds the spec hash of every registered campaign whose hash is unambiguous. Ambiguous groups are
   listed for `campaign dedupe`.
3. `--compact` rewrites finished chunk jobs (completed, failed, cancelled) as plan references.
   `--compact-unstarted` also rewrites queued, paused, reserved and quarantined ones. Use it only after
   every server started from an older binary has exited, because an older server cannot expand a
   reference. Each rewrite is checked (exact expansion, unchanged stored length) and done in
   transactions of 100 jobs.
4. `--vacuum` returns the freed pages to the disk. It needs free space about the store's size and
   holds the database exclusively while it runs.

## Runbook

Every command takes `--archive-root ROOT`; below, `R` stands for it. Output is one JSON document unless
`--format text` is given.

### Submit

```
dynsyslab-cli campaign identity spec.json --archive-root R     # optional: the id it will get
dynsyslab-cli sweep submit spec.json --archive-root R
```

Expected: `"sweep_id"` (16 hex digits, the content id), `"existing": false`, `"chunk_count"`,
`"orbits_to_compute"`, `"reused_orbits"`. Submitting the same spec again prints the same `sweep_id`
with `"existing": true` and queues nothing new; if the sweep was stopped or failed, it resumes.

### Serve

```
dynsyslab-cli queue scheduler --archive-root R                 # "alive": is one running?
dynsyslab-cli queue serve --detach --archive-root R            # start one in the background
```

Expected: `"started": true, "process_id": N, "log": ".../job_manager/scheduler.log"`, or
`"started": false` with the live scheduler's `process_id` when one already serves the root. Run only
one scheduler per root; it sizes its worker pool from the machine (`--workers N` overrides). It exits
after 900 s without work. `sweep submit --detach` does the same as `queue serve --detach`.

### Watch

```
dynsyslab-cli queue top --format text --archive-root R
dynsyslab-cli sweep status SWEEP_ID --archive-root R
```

`queue top` shows, per campaign: `running`, `ready`, the waiting reasons (`dependency`, `backoff`,
`array_cap`, `spec_claim`, `admission`), `blocked`, `failed`, `paused`, completed jobs per hour and the
ETA. A continuation sweep normally shows one running job per line and the rest waiting on
`dependency`.

### Pause, resume, cancel, priority

```
dynsyslab-cli sweep pause SWEEP_ID --archive-root R     # queued jobs wait; running ones stop at a safe point
dynsyslab-cli sweep resume SWEEP_ID --archive-root R
dynsyslab-cli sweep cancel SWEEP_ID --archive-root R
dynsyslab-cli sweep priority SWEEP_ID -10 --archive-root R
```

`campaign pause|resume|cancel|priority CAMPAIGN_ID` do the same for any campaign. Expected:
`dynsyslab.campaign-control/v1` with `"changed"` (jobs whose state changed) and `"status"` (counts).

### Recover

| Symptom (`queue top`, `sweep status`) | Cause | Do |
|---|---|---|
| `failed` > 0, `blocked` > 0 | a chunk failed after its retries; its line is cancelled behind it | read the error with `queue status JOB_ID`, fix the cause, then `sweep resume SWEEP_ID` |
| jobs `running` but `queue scheduler` says not alive | the scheduler died | `queue serve --detach`; its steward requeues the orphaned jobs within 5 s |
| everything `ready`, nothing `running` | no scheduler | `queue serve --detach` |
| all waiting on `admission` | `--max-running`/`--pool-threads` too low | restart the scheduler with larger limits |
| `registered_chunks` > 0 after `campaign resume` | the campaign's registration had been interrupted | none: the missing chunks are now queued |
| two sweeps of one spec | submitted by a binary older than content ids | `campaign dedupe`, then `campaign dedupe --apply --keep KEPT_ID` |
| `database is locked` | an old binary (before 10-minute busy waits) | upgrade every server on the root |

`campaign repair ID` resubmits chunks whose jobs vanished. `queue expand JOB_ID` shows the full job a
chunk runs (its plan reference expanded).

### Upgrade an existing root

```
dynsyslab-cli queue migrate --archive-root R                   # columns, indexes, spec bindings
dynsyslab-cli campaign dedupe --archive-root R                 # report duplicates
dynsyslab-cli campaign dedupe --apply --keep ID ... --archive-root R
dynsyslab-cli queue migrate --compact --archive-root R         # finished chunks -> plan references
dynsyslab-cli queue migrate --compact-unstarted --vacuum --archive-root R   # after old servers exit
```

### Benchmark

```
dynsyslab-cli queue benchmark create --jobs 4000 --manifest-kib 126 --archive-root SCRATCH
dynsyslab-cli queue benchmark claim --claims 200 --archive-root SCRATCH
```

Prints claim latency (median, p90, max, ms) and claims per second (`dynsyslab.scheduler-benchmark/v1`).
`create` refuses a root that has a store and `claim` refuses a store `create` did not make.

## References

- Yoo, A. B., Jette, M. A. & Grondona, M. (2003). SLURM: Simple Linux Utility for Resource Management.
  *JSSPP 2003*, LNCS 2862 (dependency conditions, job arrays, admission).
- Kay, J. & Lauder, P. (1988). A fair share scheduler. *Communications of the ACM* 31(1), 44-55.
- SQLite file format, sec. 1.6 (overflow pages) and the query planner's covering indexes
  (https://www.sqlite.org/fileformat2.html, https://www.sqlite.org/queryplanner.html).
