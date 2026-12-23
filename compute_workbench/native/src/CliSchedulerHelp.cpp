// `--help` of the scheduler's commands (CliScheduler.hpp): one JSON document per command,
// dynsyslab.cli-help/v1, so that any agent or script can discover usage, options, output and the C++
// API behind each command without reading the source. Runbook: docs/architecture/SCHEDULER.md.
#include "CliScheduler.hpp"

#include <dynsyslab/core/Text.hpp>

#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::cli {
namespace {

namespace json = dynsyslab::core::json;

struct Help {
    const char* group;
    const char* operation;
    const char* usage;
    const char* summary;
    std::vector<std::pair<const char*, const char*>> options;
    const char* output;
    const char* api;
};

const std::vector<Help>& helpTable() {
    static const std::vector<Help> table{
        {"queue", "serve", "queue serve [--detach] [--workers N|auto] [--max-running N] [--pool-threads N] "
            "[--pool-memory-mib M] [--max-threads N] [--max-memory-mib M] [--poll-seconds S] [--idle-exit S] "
            "[--max-jobs N] [--command-template T] --archive-root ROOT",
         "Serves the root's queue as its single scheduler (lock job_manager/scheduler.lock). A second serve "
         "finds the live scheduler, prints it with started:false and exits 0. --detach starts it in the "
         "background (log job_manager/scheduler.log, idle exit 900 s) unless one is alive.",
         {{"--detach", "background process; returns {started, process_id, log, scheduler}"},
          {"--workers", "worker threads; default (or auto): logical cores minus two, bounded by --max-running and --pool-threads"},
          {"--max-running", "admission: at most N jobs running"},
          {"--pool-threads", "admission: total threads of running jobs"},
          {"--idle-exit", "exit after S seconds without work (-1: never)"},
          {"--max-jobs", "exit after starting N jobs"}},
         "dynsyslab.queue-cli/v1 {completed, failed, cancelled, requeued, paused, quarantined, started, workers}",
         "JobQueue::serve (Queue.hpp), SchedulerLease (QueueControl.hpp)"},
        {"queue", "top", "queue top [--format text] --archive-root ROOT",
         "Job board: the scheduler, then per campaign running, queued by what it waits on (ready, dependency, "
         "backoff, array_cap, spec_claim, admission), blocked, failed, paused, completed, throughput and ETA.",
         {{"--format text", "a table instead of JSON; finished campaigns hidden"}},
         "dynsyslab.queue-top/v1", "queueTop, queueTopText (QueueControl.hpp)"},
        {"queue", "audit-overlap", "queue audit-overlap [--latest] --archive-root ROOT",
         "Audit shared orbit work and reusable chunks in the scheduler index.",
         {{"--latest", "read the last background audit without a new scan"}},
         "dynsyslab.sweep-queue-overlap/v1", "sweepQueueAudit (SweepQueueAudit.hpp)"},
        {"queue", "scheduler", "queue scheduler --archive-root ROOT",
         "Whether a scheduler serves the root: process, host, workers, heartbeat age, alive.", {},
         "dynsyslab.queue-scheduler/v1", "schedulerInfo (QueueControl.hpp)"},
        {"queue", "migrate", "queue migrate [--compact] [--compact-unstarted] [--vacuum] --archive-root ROOT",
         "Adds the scheduler's columns and indexes (safe while older servers run), binds spec hashes of "
         "registered campaigns, and optionally rewrites chunk manifests as plan references.",
         {{"--compact", "rewrite finished chunk jobs whose manifest repeats the plan"},
          {"--compact-unstarted", "also queued/paused jobs; only after every older server has exited"},
          {"--vacuum", "return freed pages to the disk (needs free space about the store's size)"}},
         "dynsyslab.queue-migration/v1", "queueMigrate (QueueControl.hpp)"},
        {"queue", "expand", "queue expand <job-id> --archive-root ROOT",
         "The job's full manifest: a chunk's plan reference expanded from its registered plan.", {},
         "dynsyslab.queue-job-manifest/v1 {reference, stored_bytes, manifest}", "expandedJob (QueueControl.hpp)"},
        {"queue", "benchmark", "queue benchmark create [--jobs 4000] [--arrays 20] [--line 10] [--manifest-kib 126] "
            "--archive-root NEW | queue benchmark claim [--claims 200] [--threads 1] --archive-root NEW",
         "Claim latency and throughput on a synthetic store. create refuses a root that has a store; claim "
         "runs only on a store made by create (it completes jobs).",
         {{"--jobs/--arrays/--line", "store shape: arrays of continuation lines"},
          {"--manifest-kib", "manifest size per job (a sweep chunk that embeds its plan: about 126)"},
          {"--claims/--threads", "claims to make and worker connections"}},
         "dynsyslab.scheduler-benchmark/v1", "createSchedulerBenchmarkStore, measureSchedulerClaims (QueueControl.hpp)"},
        {"campaign", "cancel", "campaign cancel <campaign-id> --archive-root ROOT",
         "Cancels every unfinished job of the campaign (one transaction).", {},
         "dynsyslab.campaign-control/v1", "campaignControl (QueueControl.hpp)"},
        {"campaign", "pause", "campaign pause <campaign-id> --archive-root ROOT",
         "Queued jobs wait; running jobs stop at their next safe boundary.", {},
         "dynsyslab.campaign-control/v1", "campaignControl (QueueControl.hpp)"},
        {"campaign", "resume", "campaign resume <campaign-id> --archive-root ROOT",
         "Requeues paused, quarantined, failed and cancelled jobs with a fresh retry budget (a failed "
         "continuation chain continues in place) and registers chunks an interrupted registration left out.", {},
         "dynsyslab.campaign-control/v1 {jobs, changed, registered_chunks, status}",
         "campaignControl (QueueControl.hpp), JobQueue::resumeCampaign (Queue.hpp)"},
        {"campaign", "workers", "campaign workers <campaign-id> local|all|HOST... --archive-root ROOT",
         "Which computers may take the campaign's jobs that are not running.", {}, "dynsyslab.campaign-control/v1",
         "campaignWorkers (QueueControl.hpp)"},
        {"campaign", "priority", "campaign priority <campaign-id> <N> --archive-root ROOT",
         "Queue priority of every job of the campaign; higher runs first (backfill and labelling: negative).", {},
         "dynsyslab.campaign-control/v1", "campaignPriority (QueueControl.hpp)"},
        {"campaign", "dedupe", "campaign dedupe [--apply] [--keep ID]... [--duplicate DUP=KEPT]... [--prune-members] "
            "--archive-root ROOT",
         "Groups campaigns by spec hash; reports which to keep. --apply cancels the duplicates' unfinished jobs, "
         "records them and binds their spec hash to the kept campaign. Nothing is deleted.",
         {{"--apply", "act; without it, report only"}, {"--keep", "preferred survivor"},
          {"--duplicate", "an explicit pair whose specs differ"},
          {"--prune-members", "with --apply: remove member rows of sweep ids that never registered"}},
         "dynsyslab.campaign-dedupe/v1", "campaignDedupe (QueueControl.hpp)"},
        {"campaign", "repair", "campaign repair <campaign-id> --archive-root ROOT",
         "Resubmits the chunks of a campaign whose jobs failed or vanished.", {},
         "dynsyslab.campaign-repair/v1", "campaignRepair (Campaign.hpp)"},
        {"campaign", "identity", "campaign identity <spec.json> --archive-root ROOT",
         "The id a submission of this spec gets (content hash) and whether it is registered already.", {},
         "dynsyslab.campaign-identity/v1 {spec_hash, campaign_id, registered}", "campaignIdentity (QueueControl.hpp)"},
        {"campaign", "jobs", "campaign jobs <campaign-id> --archive-root ROOT",
         "The campaign's current queue jobs in point order, with their status.", {},
         "dynsyslab.campaign-jobs/v1", "campaignJobs (QueueControl.hpp)"},
        {"sweep", "submit", "sweep submit <spec.json> [--detach] [--workers N] --archive-root ROOT",
         "Enqueues the sweep under its content id; an identical spec returns the existing sweep (existing:true), "
         "resumed when stopped. --detach starts the root's scheduler unless one is alive.",
         {{"--detach", "start `queue serve` in the background if no scheduler is alive"}},
         "dynsyslab.sweep-cli/v1 {sweep_id, existing, chunk_count, reused_orbits, orbits_to_compute, server}",
         "submitSweep (Sweep.hpp)"},
        {"sweep", "serve", "sweep serve <sweep-id|status.json> [--workers N] --archive-root ROOT",
         "Serves the root as its scheduler until the sweep settles, or waits for the live scheduler.", {},
         "dynsyslab.sweep-cli/v1 {sweep_id, state, points, scheduler}", "schedulerServe (CliQueue.hpp)"},
        {"sweep", "cancel", "sweep cancel <sweep-id|status.json> --archive-root ROOT",
         "campaign cancel for a sweep, with the refreshed sweep state.", {}, "dynsyslab.sweep-cli/v1",
         "campaignControl (QueueControl.hpp)"},
        {"sweep", "pause", "sweep pause <sweep-id|status.json> --archive-root ROOT",
         "campaign pause for a sweep.", {}, "dynsyslab.sweep-cli/v1", "campaignControl (QueueControl.hpp)"},
        {"sweep", "resume", "sweep resume <sweep-id|status.json> --archive-root ROOT",
         "campaign resume for a sweep.", {}, "dynsyslab.sweep-cli/v1", "campaignControl (QueueControl.hpp)"},
        {"sweep", "workers", "sweep workers <sweep-id|status.json> local|all|HOST... --archive-root ROOT",
         "campaign workers for a sweep: move a waiting or stopped sweep to another computer, then resume it.", {},
         "dynsyslab.sweep-cli/v1", "campaignWorkers (QueueControl.hpp)"},
        {"sweep", "priority", "sweep priority <sweep-id|status.json> <N> --archive-root ROOT",
         "campaign priority for a sweep.", {}, "dynsyslab.sweep-cli/v1", "campaignPriority (QueueControl.hpp)"},
        {"sweep", "queue", "sweep queue [--format text] --archive-root ROOT",
         "queue top (the job board).", {}, "dynsyslab.queue-top/v1", "queueTop (QueueControl.hpp)"},
    };
    return table;
}

}  // namespace

bool schedulerHelp(const Arguments& args) {
    if (!args.help || args.positional.size() < 2) return false;
    const auto group = core::narrow(args.positional[0]);
    const auto operation = core::narrow(args.positional[1]);
    for (const auto& item : helpTable()) {
        if (group != item.group || operation != item.operation) continue;
        json::Value::Array options;
        for (const auto& [name, meaning] : item.options)
            options.emplace_back(json::Value::Object{{"name", name}, {"meaning", meaning}});
        std::cout << json::dump(json::Value::Object{{"schema", "dynsyslab.cli-help/v1"},
            {"command", group + " " + operation}, {"usage", std::string("dynsyslab-cli ") + item.usage},
            {"summary", item.summary}, {"options", json::Value(std::move(options))}, {"output", item.output},
            {"api", item.api}, {"runbook", "docs/architecture/SCHEDULER.md"}}) << '\n';
        return true;
    }
    return false;
}

}  // namespace dynsyslab::cli
