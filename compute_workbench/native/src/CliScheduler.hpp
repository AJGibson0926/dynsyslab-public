#pragma once
// The archive root's single scheduler from the sweep command line (docs/architecture/JOB_QUEUE.md,
// "Scheduler"; docs/PARAMETER_SWEEPS.md):
//   sweep cancel|pause|resume <ID|status.json>     every job of the sweep (campaign control)
//   sweep priority <ID|status.json> N              queue priority of the sweep's jobs
//   sweep queue [--format text]                    queue top: per campaign running, waiting, failed, ETA
// detachScheduler starts `queue serve` as a detached background process unless a scheduler already
// serves the root (job_manager/scheduler.json); its output goes to job_manager/scheduler.log.
#include "CliArguments.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <map>
#include <string>

namespace dynsyslab::cli {

// `<group> <operation> --help` of a scheduler command: prints dynsyslab.cli-help/v1 (usage, options,
// output schema, C++ API) and returns true (CliSchedulerHelp.cpp).
bool schedulerHelp(const Arguments& args);
[[nodiscard]] bool isSweepSchedulingOperation(const Arguments& args);
int sweepSchedulingCommand(const Arguments& args);
// {started, process_id, log, scheduler}: options --workers, --max-threads, --max-memory-mib,
// --poll-seconds, --pool-threads, --max-running and --idle-exit (default 900 s) pass through.
[[nodiscard]] dynsyslab::core::json::Value detachScheduler(const std::filesystem::path& archiveRoot,
                                                           const std::map<std::string, std::string>& options);

}  // namespace dynsyslab::cli
