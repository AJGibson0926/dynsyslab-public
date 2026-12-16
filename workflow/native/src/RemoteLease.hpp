#pragma once
// What a remote lease carries and how its result is published (docs/architecture/REMOTE_WORKERS.md).
// A sweep chunk reads the point store: orbits already known are reused, and continuation starts from
// final states in other chunk archives. The coordinator therefore ships the point-store records the
// chunk can read and, for continuation, the chunk archives they name; the worker installs them in its
// scratch archive root, so the unchanged chunk code sees the same store it would see locally.

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <map>
#include <mutex>
#include <string>
#include <vector>

namespace dynsyslab::workflow::remote {

// A queued job a remote worker may lease: a sweep chunk (array "array-<id>" with sweeps/<id>/).
class SweepJobFilter {
public:
    explicit SweepJobFilter(std::filesystem::path archiveRoot) : root_(std::move(archiveRoot)) {}
    [[nodiscard]] bool operator()(const core::JobRecord& job);
private:
    std::filesystem::path root_;
    std::mutex lock_;
    std::map<std::string, bool> known_;
};

[[nodiscard]] json::Value pointRecordJson(const core::SweepPointRecord& record);
[[nodiscard]] core::SweepPointRecord pointRecordFromJson(const json::Value& value);

struct LeaseInputs {
    json::Value::Array records;          // point-store records the chunk may read
    json::Value::Array files;            // {path (relative to the root), sha256, size}
    bool fullyCovered{};                // complete from archived orbits on the coordinator
};
// Published chunk archives are immutable. Hashes can be calculated concurrently;
// only access to the digest map is serialized.
class LeaseDigests {
public:
    std::string get(const std::filesystem::path& root, const std::string& relative);
private:
    std::mutex mutex_;
    std::map<std::string, std::string> digests_;
};

// Inputs of a sweep chunk job (the stored manifest).
[[nodiscard]] LeaseInputs sweepLeaseInputs(const json::Value& job, const std::filesystem::path& archiveRoot,
                                           LeaseDigests& digests);

// sweeps/<campaign id>/chunks/points-AAAAAA-BBBBBB.npz of a chunk job, relative to the archive root.
[[nodiscard]] std::filesystem::path chunkRelativePath(const json::Value& job);
// sweeps/<campaign id>/running/AAAAAA-BBBBBB.json of a chunk job, relative to the archive root.
struct LeaseHeartbeat {
    std::string campaign;
    std::size_t first{}, count{};
};
// Writes the running-chunk heartbeat (dynsyslab.sweep-heartbeat/v1) of a remote lease.
void writeRemoteHeartbeat(const std::filesystem::path& archiveRoot, const LeaseHeartbeat& chunk, const std::string& host,
                          double pointsDone, double currentFraction);

struct PublishRequest {
    core::JobRecord job;
    bool hasArchive{};
    std::string archiveBytes;            // verified by the caller against its SHA-256
    std::string sha256;
    json::Value remote;                  // host, worker, machine, timing: recorded in the job result
};
// Places the chunk archive (if any) where a local run would, then runs the job's own publication path
// (the chunk code finds its archive and records it), and completes the job. Returns the job result.
// Throws std::invalid_argument when the upload does not fit the job (the caller fails the lease).
[[nodiscard]] json::Value publishRemoteChunk(const std::filesystem::path& archiveRoot, const PublishRequest& request);

}  // namespace dynsyslab::workflow::remote
