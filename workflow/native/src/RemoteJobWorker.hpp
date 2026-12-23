#pragma once
// Worker side of generic remote jobs (RemoteJobs.hpp, docs/architecture/REMOTE_JOBS.md): leases one job from the
// coordinator, installs its inputs by hash, runs the allowlisted command at BelowNormal in a private work folder,
// heartbeats, uploads the outputs and reports the exit code. A finished-but-undelivered job is kept in the scratch
// folder (result.json) so a restarted worker delivers it instead of recomputing.

#include "RemoteHttp.hpp"

#include <dynsyslab/workflow/RemoteJobs.hpp>

#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::remote {

struct GenericWorkerContext {
    HttpEndpoint endpoint;
    std::string token, host, buildDigest;
    json::Value machine;
    std::filesystem::path scratch;       // <scratch>/gjobs/<id>/ holds work/, stdout.txt, stderr.txt, result.json
    std::filesystem::path cli;           // dynsyslab-cli: the program every allowlisted operation runs
    std::filesystem::path toolRepo;      // checkout holding tools/jobs/*.json ("remote_ok": true); empty: no tools
    double heartbeatSeconds{20.0};
    std::function<bool()> stopping;      // the worker is stopping now: give the lease back
    std::function<void(const std::string& state, const std::string& id, const std::string& message)> slot;
    std::function<void(const std::string& error)> lost;   // the link broke
};

// The command line of a spec: [cli, op, args...] for an operation; the worker's tool spec for "tool:NAME".
// Throws std::runtime_error when the worker does not allow it (unknown tool, tool not marked remote_ok, bad program).
[[nodiscard]] std::vector<std::string> resolveRemoteJobCommand(const RemoteJobSpec& spec, const std::filesystem::path& cli,
                                                               const std::filesystem::path& toolRepo);

// dynsyslab-cli(.exe) in the folder of the running executable.
[[nodiscard]] std::filesystem::path defaultRemoteJobCli();

// Leases and runs at most one generic job; true when one was leased (whatever its outcome).
bool runGenericJob(const GenericWorkerContext& context, std::size_t slot);

}  // namespace dynsyslab::workflow::remote
