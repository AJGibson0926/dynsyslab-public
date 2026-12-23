#pragma once
// Remote workers: a coordinator on the machine that owns the archive root leases queue jobs (sweep
// chunks) over HTTP to workers on other machines, which compute them with the same workflow code in a
// scratch archive root and upload the result; the coordinator verifies it and publishes it through the
// local publication path, so status files, the point store and the Viewer see no difference.
// Runbook and protocol: docs/architecture/REMOTE_WORKERS.md. Library: dynsyslab_remote.

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {

inline constexpr int kRemoteProtocolVersion = 1;
inline constexpr std::uint16_t kRemoteDefaultPort = 8765;
inline constexpr double kRemoteLeaseSeconds = 120.0;      // a silent remote lease is requeued after this
inline constexpr const char* kRemoteTokenHeader = "X-DynSysLab-Token";

// ---- Token (a shared secret in a file on each machine; never logged, printed or put in a URL) ----
// Writes 32 random bytes as 64 hex characters, readable by the current user only. Refuses to replace
// an existing file unless overwrite. Returns {path, created, permissions}; never the token.
[[nodiscard]] json::Value newRemoteToken(const std::filesystem::path& file, bool overwrite = false);
// The token in the file (whitespace trimmed); throws when missing or shorter than 32 characters.
[[nodiscard]] std::string readRemoteToken(const std::filesystem::path& file);
// Constant-time comparison.
[[nodiscard]] bool remoteTokenMatches(const std::string& expected, const std::string& offered);

// ---- Build identity: both ends must run the same build ----
struct RemoteBuild {
    std::string version, commit, platform;
    bool modified{};
    std::string digest;  // SHA-256 over the (path, SHA-256) list of the bin folder's .exe and .dll files
    [[nodiscard]] json::Value toJson() const;
    [[nodiscard]] static RemoteBuild fromJson(const json::Value& value);
};
// The folder of the running executable.
[[nodiscard]] std::filesystem::path executableDirectory();
// This build; digest over binDir (default: the executable's folder).
[[nodiscard]] RemoteBuild localRemoteBuild(const std::filesystem::path& binDir = {});
// Empty when the two builds are the same; otherwise what differs.
[[nodiscard]] std::string remoteBuildMismatch(const RemoteBuild& coordinator, const RemoteBuild& worker);
// Processor name and logical cores, for provenance.
[[nodiscard]] json::Value remoteMachineDescription();

// ---- Bundle: the coordinator's bin folder as a zip, for a one-time bootstrap of a worker machine ----
// Zips binDir (no .pdb/.ilk/.lib/.exp, no test executables) with bundle-manifest.json
// (dynsyslab.remote-bundle/v1: build, files with SHA-256). Returns {path, sha256, size, build, files}.
[[nodiscard]] json::Value createRemoteBundle(const std::filesystem::path& binDir, const std::filesystem::path& output);
// Checks a bundle zip (its SHA-256 when expectedSha256 is given, and every entry against its manifest)
// or an unpacked folder (every manifest file present with its digest). Returns {ok, problems[], build}.
[[nodiscard]] json::Value verifyRemoteBundle(const std::filesystem::path& zipOrFolder,
                                             const std::string& expectedSha256 = {});
// ---- Tool checkout carried by the bundle (docs/architecture/REMOTE_JOBS.md) ----
// Copies into binDir/tool-repo the tools/jobs/*.json specs marked "remote_ok" and the Python files they run
// (their folder's *.py, plus tools/hr for tools/two_koopman), and writes tool-repo-manifest.json (repo HEAD commit,
// tool names, files). Replaces any earlier tool-repo. Returns {path, commit, tools[], files}.
[[nodiscard]] json::Value stageRemoteToolRepo(const std::filesystem::path& repoRoot, const std::filesystem::path& binDir);
// The tool checkout a worker uses when --repo is not given: $DYNSYSLAB_TOOL_REPO, then <binDir>/tool-repo, else empty.
[[nodiscard]] std::filesystem::path defaultRemoteToolRepo(const std::filesystem::path& binDir = {});

// The PowerShell bootstrap a user runs once on the worker machine (REMOTE_WORKERS.md).
[[nodiscard]] std::string remoteBootstrapScript(const std::string& coordinator, const std::string& tokenFile,
                                                std::size_t workers, const std::string& scratch);

// ---- Coordinator ----
struct RemoteCoordinatorOptions {
    std::filesystem::path archiveRoot;
    std::string listen;                    // "address:port"; the address must be one of this machine's
    std::filesystem::path tokenFile;
    std::filesystem::path binDir;          // served as the bundle; default: the executable's folder
    double leaseSeconds{kRemoteLeaseSeconds};
    double heartbeatSeconds{20.0};         // asked of workers
    double stewardSeconds{5.0};            // stale-lease requeue and stop-file check; <= 0: none
    bool statusFile{true};                 // job_manager/remote/coordinator.json
    std::size_t genericJobSlots{4};        // slots one worker host may hold for generic jobs (REMOTE_JOBS.md)
    // Called on every steward pass: a standalone coordinator holds the root's scheduler lease
    // (QueueControl.hpp SchedulerLease) and heartbeats it here.
    std::function<void()> stewardHook;
};

class RemoteCoordinator {
public:
    // Binds and starts serving at once; throws when the address cannot be bound or the token is unusable.
    explicit RemoteCoordinator(RemoteCoordinatorOptions options);
    ~RemoteCoordinator();
    RemoteCoordinator(const RemoteCoordinator&) = delete;
    RemoteCoordinator& operator=(const RemoteCoordinator&) = delete;
    [[nodiscard]] std::uint16_t port() const;
    // One steward pass: requeue remote leases silent for leaseSeconds, refresh the status file.
    std::size_t steward();
    // dynsyslab.remote-coordinator/v1: listen, build, hosts seen, leases, counters.
    [[nodiscard]] json::Value status() const;
    void stop();
    [[nodiscard]] bool stopRequested() const;  // job_manager/remote/coordinator.stop exists

    struct Implementation;
private:
    std::unique_ptr<Implementation> implementation_;
};

// Serves until `stop` returns true or `coordinator stop` is requested; returns the final status.
[[nodiscard]] json::Value runRemoteCoordinator(const RemoteCoordinatorOptions& options,
                                               dynsyslab::core::CancellationProbe stop = {});
// The status file with `running` (its process alive on this machine) and the current leases.
[[nodiscard]] json::Value remoteCoordinatorStatus(const std::filesystem::path& archiveRoot);
// Asks a running coordinator to stop (it exits within its steward interval).
[[nodiscard]] json::Value requestRemoteCoordinatorStop(const std::filesystem::path& archiveRoot);
// Hosts seen by the coordinator, their policy and their running leases (dynsyslab.remote-hosts/v1).
[[nodiscard]] json::Value remoteHosts(const std::filesystem::path& archiveRoot);
// policy: "active", "drain" (no new leases; running ones finish) or "revoked" (no requests accepted;
// its running leases are requeued now). Returns the host entry.
[[nodiscard]] json::Value setRemoteHostPolicy(const std::filesystem::path& archiveRoot, const std::string& host,
                                              const std::string& policy);

// ---- Worker ----
struct RemoteWorkerOptions {
    std::string coordinator;               // "host:port"
    std::filesystem::path tokenFile;
    std::size_t workers{1};                // concurrent leases
    std::filesystem::path scratch;         // per-lease scratch archive roots and the input cache
    std::string hostName;                  // default: this computer's name
    dynsyslab::core::ExecutionLimits limits;
    std::filesystem::path binDir;          // build digest; default: the executable's folder
    double pollSeconds{5.0};               // wait after an empty lease
    double maxBackoffSeconds{60.0};        // reconnect backoff cap
    std::size_t maxJobs{};                 // 0: unlimited
    double idleExitSeconds{-1.0};          // < 0: never exit when idle
    bool genericJobs{true};                // also lease generic jobs (REMOTE_JOBS.md) when no sweep chunk is queued
    std::filesystem::path cliPath;         // dynsyslab-cli that runs them; default: dynsyslab-cli next to this executable
    std::filesystem::path toolRepo;        // checkout whose tools/jobs/*.json marked "remote_ok" may be run; empty: none
};

// Leases, runs and uploads jobs until stopped (`stop`, `worker stop`, maxJobs or idle exit). Throws
// RemoteRefused when the coordinator refuses this worker (build mismatch, token, revoked host).
[[nodiscard]] json::Value runRemoteWorker(const RemoteWorkerOptions& options,
                                          dynsyslab::core::CancellationProbe stop = {});
class RemoteRefused : public std::runtime_error {
public:
    RemoteRefused(const std::string& reason, json::Value detail)
        : std::runtime_error(reason), detail_(std::move(detail)) {}
    [[nodiscard]] const json::Value& detail() const { return detail_; }
private:
    json::Value detail_;
};
// <scratch>/worker-status.json with `running` (its process alive).
[[nodiscard]] json::Value remoteWorkerStatus(const std::filesystem::path& scratch);
// drain (now = false): finish the running leases, then exit. now: give the leases back and exit.
[[nodiscard]] json::Value requestRemoteWorkerStop(const std::filesystem::path& scratch, bool now);

}  // namespace dynsyslab::workflow
