#pragma once
// dynsyslab-cli sweep (docs/architecture/PARAMETER_SWEEPS.md, docs/PARAMETER_SWEEPS.md):
//   sweep submit <spec.json> [--detach] [--workers N] [--max-threads N] [--max-memory-mib M]
//   sweep serve <ID|status.json> [--workers N] [--max-threads N] [--max-memory-mib M] [--poll-seconds S]
//   sweep run <spec.json> [--workers N] ...      submit, then serve in the foreground until settled
//   sweep status <ID|status.json>                refresh and print dynsyslab.sweep-status/v1
//   sweep list
//   sweep cancel|pause|resume|priority|queue ...  (CliScheduler.hpp)
// `submit` only enqueues; `--detach` starts the archive root's single scheduler (`queue serve`, log
// job_manager/scheduler.log) unless one is alive, and returns at once with the sweep id and status file.
// `serve`/`run` serve the root as its scheduler until the sweep settles, or wait for the live scheduler.
#include "CliArguments.hpp"

namespace dynsyslab::cli {

int sweepCommand(const Arguments& args);

}  // namespace dynsyslab::cli
