#pragma once
// Shared helpers of the remote-worker translation units (Remote.hpp).

#include <dynsyslab/workflow/Json.hpp>

#include <filesystem>
#include <string>
#include <vector>

namespace dynsyslab::workflow::remote {

[[nodiscard]] std::string readBytes(const std::filesystem::path& path);
// Writes path.partial-<token> and renames it over path.
void writeBytesAtomic(const std::filesystem::path& path, const std::string& bytes);
[[nodiscard]] json::Value readJsonFile(const std::filesystem::path& path);  // null when absent or unreadable
void writeJsonAtomic(const std::filesystem::path& path, const json::Value& value);
[[nodiscard]] std::string randomHex(std::size_t bytes);
[[nodiscard]] double unixSeconds();
[[nodiscard]] std::string utcNow();
[[nodiscard]] double secondsSinceUtc(const std::string& utc);  // < 0 when unparsable
// Files of a bin folder that belong in a bundle, sorted by relative path (generic, '/').
[[nodiscard]] std::vector<std::filesystem::path> bundleFiles(const std::filesystem::path& binDir);
[[nodiscard]] bool identityFile(const std::filesystem::path& relative);  // .exe or .dll: in the build digest

// job_manager/remote/... of an archive root.
[[nodiscard]] std::filesystem::path remoteFolder(const std::filesystem::path& archiveRoot);
[[nodiscard]] std::filesystem::path coordinatorStatusPath(const std::filesystem::path& archiveRoot);
[[nodiscard]] std::filesystem::path coordinatorStopPath(const std::filesystem::path& archiveRoot);
[[nodiscard]] std::filesystem::path hostsPath(const std::filesystem::path& archiveRoot);
[[nodiscard]] std::filesystem::path hostPolicyPath(const std::filesystem::path& archiveRoot);
[[nodiscard]] std::string hostPolicy(const std::filesystem::path& archiveRoot, const std::string& host);
[[nodiscard]] std::filesystem::path workerStatusPath(const std::filesystem::path& scratch);
[[nodiscard]] std::filesystem::path workerStopPath(const std::filesystem::path& scratch);

// Remote worker names are "remote:<host>/<slot>".
[[nodiscard]] std::string remoteWorkerName(const std::string& host, std::size_t slot);
[[nodiscard]] std::string remoteWorkerHost(const std::string& worker);

}  // namespace dynsyslab::workflow::remote
