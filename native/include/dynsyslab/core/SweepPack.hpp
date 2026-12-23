#pragma once

#include <dynsyslab/core/SweepResults.hpp>

#include <cstdint>
#include <filesystem>
#include <functional>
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

// The raw NPY entries `names` of an NPZ file in memory (Npz.cpp).
[[nodiscard]] PackedSweepMembers npzMembers(const std::vector<std::uint8_t>& npz, const std::vector<std::string>& names);

// Adds published chunk files to the combined store of their system, <root>/bifurcations/<system>.sqlite, from which every reader
// above takes them first. Opening thousands of small files is what a first load of a large diagram waits for
// (docs/architecture/PARAMETER_SWEEPS.md, "One file or many"). The files themselves stay as they are. Paths are relative to the
// root; those already stored are skipped. Stops, keeping what is stored, when `cancelled` says so or less than `spareBytes` of disk
// would remain.
struct SweepPackResult { std::size_t added{}, present{}, skipped{}; bool diskFull{}, cancelled{}; };
SweepPackResult appendSweepPack(const std::filesystem::path& root, const std::string& system, const std::vector<std::string>& paths,
                                const std::function<void(std::size_t done, std::size_t planned)>& progress = {},
                                const std::function<bool()>& cancelled = {}, std::uint64_t spareBytes = 8ull << 30);

} // namespace dynsyslab::core
