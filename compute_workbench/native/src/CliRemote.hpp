#pragma once
// dynsyslab-cli remote workers (docs/architecture/REMOTE_WORKERS.md); every command prints JSON.
//   queue coordinator [start] --listen ADDRESS:PORT --token-file FILE [--bin-dir DIR]
//                     [--lease-seconds S] [--heartbeat-seconds S]          (--archive-root ROOT)
//   queue coordinator status | stop                                         (--archive-root ROOT)
//   queue worker [start] --coordinator HOST:PORT --token-file FILE --scratch DIR [--workers N]
//                [--host-name NAME] [--max-threads N] [--max-memory-mib M] [--max-jobs N]
//                [--idle-exit S] [--poll-seconds S]
//   queue worker status --scratch DIR | queue worker stop --scratch DIR [--now]
//   queue token new FILE [--force]
//   queue bundle create --output ZIP [--bin-dir DIR] | queue bundle verify ZIP|DIR [--sha256 HEX]
//   queue bundle script --coordinator HOST:PORT --token-file FILE [--workers N] [--scratch DIR]
//   queue worker ... [--repo DIR] [--cli FILE]   (generic remote jobs; see REMOTE_JOBS.md)
//   queue rjob submit|status|fetch|cancel|capacity|ops                       (CliRemoteJobs.cpp)
//   queue hosts | queue host drain|revoke|allow HOST                        (--archive-root ROOT)
// `queue serve` and `sweep serve` also take --coordinator-listen ADDRESS:PORT --token-file FILE.
#include "CliArguments.hpp"

#include <filesystem>
#include <memory>
#include <string>

namespace dynsyslab::workflow { class RemoteCoordinator; }

namespace dynsyslab::cli {

[[nodiscard]] bool isRemoteCommand(const Arguments& args);
int remoteCommand(const Arguments& args);
// `queue rjob submit|status|fetch|cancel|capacity|ops` (CliRemoteJobs.cpp, docs/architecture/REMOTE_JOBS.md).
int remoteJobCommand(const Arguments& args);
// A coordinator serving next to `queue serve` / `sweep serve`; null when listen is empty.
[[nodiscard]] std::shared_ptr<dynsyslab::workflow::RemoteCoordinator> startEmbeddedCoordinator(
    const std::filesystem::path& archiveRoot, const std::string& listen, const std::string& tokenFile);

}  // namespace dynsyslab::cli
