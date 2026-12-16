#pragma once

#include <dynsyslab/core/SweepResults.hpp>

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core {

struct PackedSweepChunkInfo {
    std::string sha256;
    std::uint64_t bytes{};
};
std::optional<PackedSweepChunkInfo> packedSweepChunkInfo(const std::filesystem::path&);
bool sweepChunkAvailable(const std::filesystem::path&);
std::vector<std::filesystem::path> packedSweepChunkFiles(const std::filesystem::path& sweepFolder);
std::optional<std::vector<std::uint8_t>> readPackedSweepChunk(const std::filesystem::path&);
using PackedSweepMembers = std::vector<std::pair<std::string, std::vector<std::uint8_t>>>;
std::optional<PackedSweepMembers> readPackedSweepMembers(const std::filesystem::path&, const std::vector<std::string>&);
struct PackedSweepMetadata {
    std::filesystem::path path;
    SweepChunkRecord record;
    std::string sha256;
    std::uint64_t bytes{};
    std::int64_t modifiedUnixNanoseconds{};
};
std::vector<PackedSweepMetadata> readPackedSweepMetadata(
    const std::filesystem::path& status);
std::optional<std::vector<std::uint8_t>> readPackedSweepOverview(const std::filesystem::path& status,
    const std::string& view);

} // namespace dynsyslab::core
