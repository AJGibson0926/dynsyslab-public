#pragma once
// Generic remote jobs: any allowlisted operation of dynsyslab-cli (or a tools/jobs/TOOL.json spec the worker
// machine marks "remote_ok") runs on a worker PC under the coordinator's lease protocol (Remote.hpp). Inputs
// travel by content hash, outputs come back hashed and verified, and the job id is a hash of the work itself, so
// a repeated submission is the same job. Protocol and runbook: docs/architecture/REMOTE_JOBS.md.
// The sweep-chunk leases of REMOTE_WORKERS.md are untouched; these are separate /v1/gjob/ endpoints.

#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow {

inline constexpr double kRemoteJobMaxInputBytes = 64.0 * 1024 * 1024;   // per input file; larger archives are never copied
inline constexpr double kRemoteJobMaxTimeoutSeconds = 7.0 * 24 * 3600;
inline constexpr std::size_t kRemoteJobMaxFiles = 64;

struct RemoteJobFile {
    std::string path;      // relative to the job's work folder on both machines
    std::string sha256;
    double size{};
};

struct RemoteJobSpec {
    std::string op;                         // an allowlisted dynsyslab-cli verb, or "tool:NAME"
    std::vector<std::string> args;          // positional arguments; paths are relative to the work folder
    std::vector<RemoteJobFile> inputs;
    std::vector<std::string> outputs;       // files the job must produce
    std::string heartbeat;                  // optional relative path whose last line is a JSON heartbeat
    std::string cacheKey;                   // free text: change it to force a recomputation
    double timeoutSeconds{3600.0};
    std::size_t threads{1};                 // slots the job counts for on the worker
    [[nodiscard]] json::Value toJson() const;
    [[nodiscard]] static RemoteJobSpec fromJson(const json::Value& value);
    // 24 hex characters: SHA-256 of (op, args, input hashes, outputs, cache key, threads). Equal work, equal id.
    [[nodiscard]] std::string id() const;
};

// The dynsyslab-cli verbs a worker will run (query verbs that read a JSON/NPZ file and write to standard output).
[[nodiscard]] const std::vector<std::string>& remoteJobOperations();
// Empty when the spec is acceptable; otherwise why not. `secret` (the token) must not occur in the spec.
[[nodiscard]] std::string remoteJobProblem(const RemoteJobSpec& spec, const std::string& secret = {});
// A path that stays inside the work folder (relative, no "..", no drive or root).
[[nodiscard]] bool remoteJobSafePath(const std::string& path);
// Hashes the named files under baseDir into spec.inputs; throws when one exceeds maxBytes (never copies silently).
void remoteJobAddInputs(RemoteJobSpec& spec, const std::filesystem::path& baseDir,
                        const std::vector<std::string>& paths, double maxBytes = kRemoteJobMaxInputBytes);

// ---- Client (the submitting machine) ----
class RemoteJobClient {
public:
    RemoteJobClient(std::string coordinator, const std::filesystem::path& tokenFile);
    // Uploads the inputs the coordinator lacks (from baseDir) and queues the job. retry requeues a failed or
    // cancelled one. Returns {id, state, name, existing, uploaded_bytes, inputs:[{path,size}]}.
    [[nodiscard]] json::Value submit(const RemoteJobSpec& spec, const std::string& name,
                                     const std::filesystem::path& baseDir, bool retry = false,
                                     const std::string& targetHost = {}) const;   // targetHost: only that worker host may run it
    [[nodiscard]] json::Value status(const std::string& id) const;     // state, host, attempt, heartbeat, cpu, exit, outputs
    [[nodiscard]] json::Value list() const;
    [[nodiscard]] json::Value cancel(const std::string& id) const;
    [[nodiscard]] json::Value capacity() const;                          // {slots, used, free, hosts_polling, queued}
    // Downloads one output ("stdout.txt" and "stderr.txt" always exist) into `into`, verifying its SHA-256.
    [[nodiscard]] json::Value fetch(const std::string& id, const std::string& path, const std::filesystem::path& into) const;
private:
    std::string coordinator_, token_;
    [[nodiscard]] json::Value post(const std::string& target, const json::Value& body) const;
};

}  // namespace dynsyslab::workflow
