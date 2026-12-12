#pragma once
// Data contract of a parameter sweep (a bifurcation diagram computed by a queue campaign with a
// `campaign.sweep` block; docs/architecture/PARAMETER_SWEEPS.md). Under the archive root:
//
//   sweeps/<sweep id>/status.json                 dynsyslab.sweep-status/v1, rewritten atomically
//   sweeps/<sweep id>/chunks/points-AAAAAA-BBBBBB.npz   one immutable archive per finished chunk
//   sweeps/<sweep id>/running/AAAAAA-BBBBBB.json  heartbeat of a running chunk (points done)
//
// A chunk archive (dynsyslab.sweep-chunk/v2) holds the orbits a chunk computed (an orbit is one
// parameter point x one start): orbit_point, orbit_start, orbit_coordinates (O x axes), initial_state,
// final_state (O x dim), sample_count (O); and for every section sample: sample_orbit (the orbit
// row), sample_point, sample_start, coordinates (N x axes), sample_time (N), section_state (N x dim)
// and value (N, the computing sweep's plotted value). metadata_json records the sweep settings and
// per-orbit terminations. The index arrays (orbit_point, orbit_start, sample_count, sample_orbit, sample_point,
// sample_start) are int64; chunks written before 2026-12-10 store them as float64 and are read the same way.
// v1 archives (one orbit per point) are read as start 0. The sweep folder is
// not part of the archive index: a sweep is read through its status file and the point store
// (SweepPointIndex.hpp), never as loose archives.

#include <dynsyslab/core/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace dynsyslab::core {

inline constexpr const char* kSweepStatusSchema = "dynsyslab.sweep-status/v1";
inline constexpr const char* kSweepChunkSchema = "dynsyslab.sweep-chunk/v2";

[[nodiscard]] std::filesystem::path sweepDirectory(const std::filesystem::path& archiveRoot,
                                                   const std::string& sweepId);
[[nodiscard]] std::filesystem::path sweepStatusPath(const std::filesystem::path& archiveRoot,
                                                    const std::string& sweepId);
// "points-000010-000019.npz" for points 10..19.
[[nodiscard]] std::string sweepChunkFileName(std::size_t firstPoint, std::size_t lastPoint);
// [first, last] of a chunk file name; nullopt for any other name.
[[nodiscard]] std::optional<std::pair<std::size_t, std::size_t>> parseSweepChunkFileName(const std::string& name);
// Published chunk archives of a sweep folder, ordered by first point.
[[nodiscard]] std::vector<std::filesystem::path> sweepChunkFiles(const std::filesystem::path& sweepFolder);
// True for a path inside an archive root's sweeps/ folder (excluded from the archive index).
[[nodiscard]] bool isSweepPath(const std::filesystem::path& relativeToArchiveRoot);

// One chunk's computed orbits (an orbit = one parameter point x one start). Orbits a chunk reused
// from the point store are not repeated here; the store points at the archive that holds them.
struct SweepChunkRecord {
    std::string sweepId;
    std::size_t firstPoint{}, pointCount{}, axisCount{}, dimension{};
    // Orbits (O rows)
    std::vector<double> orbitPoints;        // O: global point index
    std::vector<double> orbitStarts;        // O: start index within the sweep
    std::vector<double> orbitCoordinates;   // O x axisCount
    std::vector<double> initialStates;      // O x dimension: the state each orbit was integrated from
    std::vector<double> finalStates;        // O x dimension
    std::vector<double> sampleCounts;       // O
    // Samples (N rows), orbit by orbit
    std::vector<double> sampleOrbits;       // N: orbit row
    std::vector<double> sampleTimes;        // N
    std::vector<double> sampleStates;       // N x dimension
    std::vector<double> values;             // N: the computing sweep's plotted value
    json::Value metadata;                   // settings, terminations, statistics

    [[nodiscard]] std::size_t orbitCount() const { return orbitPoints.size(); }
};

// Atomically creates the archive; fails if it already exists (chunks are immutable).
void writeSweepChunk(const std::filesystem::path& path, const SweepChunkRecord& record);
[[nodiscard]] SweepChunkRecord readSweepChunk(const std::filesystem::path& path);

}  // namespace dynsyslab::core
