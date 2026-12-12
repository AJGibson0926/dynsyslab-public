// Parameter-sweep folders and chunk archives (core/SweepResults.hpp).
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/SweepPack.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/Text.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <utility>
#include <variant>

namespace dynsyslab::core {
namespace {

std::string safeIdentifier(const std::string& id) {
    std::string out;
    for (const unsigned char c : id) out.push_back(std::isalnum(c) || c == '-' || c == '_' ? static_cast<char>(c) : '-');
    if (out.empty()) throw std::invalid_argument("sweep id is empty");
    return out;
}

NpyArray matrix(const std::vector<double>& values, std::size_t rows, std::size_t columns) {
    if (values.size() != rows * columns) throw std::invalid_argument("sweep chunk array has the wrong size");
    return NpyArray::fromDoubles({rows, columns}, values);
}

// Index arrays (points, starts, orbit rows, sample counts) are stored as int64. Chunks written before
// 2026-12-10 hold them as float64; readSweepChunk reads both, since NpyArray::doubles converts either.
NpyArray indices(const std::vector<double>& values) {
    std::vector<std::int64_t> out;
    out.reserve(values.size());
    for (const double value : values) {
        if (!(value >= 0.0) || value != std::floor(value) || value > 9.0e15)
            throw std::invalid_argument("sweep chunk index is not a nonnegative integer");
        out.push_back(static_cast<std::int64_t>(value));
    }
    return NpyArray::fromInt64s({values.size()}, out);
}

std::vector<double> numbers(const NpzRecord& record, const char* name) {
    return record.contains(name) ? record.at(name).doubles() : std::vector<double>{};
}

}  // namespace

std::filesystem::path sweepDirectory(const std::filesystem::path& archiveRoot, const std::string& sweepId) {
    return archiveRoot / L"sweeps" / wide(safeIdentifier(sweepId));
}

std::filesystem::path sweepStatusPath(const std::filesystem::path& archiveRoot, const std::string& sweepId) {
    return sweepDirectory(archiveRoot, sweepId) / L"status.json";
}

std::string sweepChunkFileName(std::size_t firstPoint, std::size_t lastPoint) {
    char name[64];
    std::snprintf(name, sizeof(name), "points-%06zu-%06zu.npz", firstPoint, lastPoint);
    return name;
}

std::optional<std::pair<std::size_t, std::size_t>> parseSweepChunkFileName(const std::string& name) {
    if (name.rfind("points-", 0) != 0) return std::nullopt;
    char* end = nullptr;
    const auto first = static_cast<std::size_t>(std::strtoull(name.c_str() + 7, &end, 10));
    if (*end != '-') return std::nullopt;
    const auto last = static_cast<std::size_t>(std::strtoull(end + 1, &end, 10));
    // The canonical name round-trips; anything else (signs, spaces, other extensions) is not a chunk.
    if (last < first || sweepChunkFileName(first, last) != name) return std::nullopt;
    return std::make_pair(first, last);
}

std::vector<std::filesystem::path> sweepChunkFiles(const std::filesystem::path& sweepFolder) {
    std::vector<std::pair<std::size_t, std::filesystem::path>> found;
    std::error_code error;
    const auto folder = sweepFolder / L"chunks";
    for (const auto& packed : packedSweepChunkFiles(sweepFolder))
        if (const auto range = parseSweepChunkFileName(packed.filename().u8string()))
            found.emplace_back(range->first, packed);
    for (const auto& entry : std::filesystem::directory_iterator(folder, error)) {
        if (!entry.is_regular_file(error)) continue;
        if (const auto range = parseSweepChunkFileName(entry.path().filename().u8string()))
            found.emplace_back(range->first, entry.path());
    }
    std::sort(found.begin(), found.end());
    found.erase(std::unique(found.begin(), found.end()), found.end());
    std::vector<std::filesystem::path> result;
    for (auto& item : found) result.push_back(std::move(item.second));
    return result;
}

bool isSweepPath(const std::filesystem::path& relative) {
    const auto first = relative.begin();
    return first != relative.end() && first->u8string() == "sweeps";
}

void writeSweepChunk(const std::filesystem::path& path, const SweepChunkRecord& r) {
    const std::size_t orbits = r.orbitCount(), samples = r.values.size();
    if (r.sampleOrbits.size() != samples || r.sampleTimes.size() != samples || r.orbitStarts.size() != orbits
        || r.sampleCounts.size() != orbits)
        throw std::invalid_argument("sweep chunk arrays differ in length");
    NpzRecord out;
    std::vector<double> coordinates, points, starts;
    coordinates.reserve(samples * r.axisCount);
    for (const double orbit : r.sampleOrbits) {
        const auto row = static_cast<std::size_t>(orbit);
        if (row >= orbits) throw std::invalid_argument("sweep chunk sample names an unknown orbit");
        coordinates.insert(coordinates.end(), r.orbitCoordinates.begin() + static_cast<std::ptrdiff_t>(row * r.axisCount),
                           r.orbitCoordinates.begin() + static_cast<std::ptrdiff_t>((row + 1) * r.axisCount));
        points.push_back(r.orbitPoints[row]);
        starts.push_back(r.orbitStarts[row]);
    }
    out.arrays["orbit_point"] = indices(r.orbitPoints);
    out.arrays["orbit_start"] = indices(r.orbitStarts);
    out.arrays["orbit_coordinates"] = matrix(r.orbitCoordinates, orbits, r.axisCount);
    out.arrays["initial_state"] = matrix(r.initialStates, orbits, r.dimension);
    out.arrays["final_state"] = matrix(r.finalStates, orbits, r.dimension);
    out.arrays["sample_count"] = indices(r.sampleCounts);
    out.arrays["sample_orbit"] = indices(r.sampleOrbits);
    out.arrays["sample_point"] = indices(points);
    out.arrays["sample_start"] = indices(starts);
    out.arrays["coordinates"] = matrix(coordinates, samples, r.axisCount);
    out.arrays["sample_time"] = NpyArray::fromDoubles({samples}, r.sampleTimes);
    out.arrays["section_state"] = matrix(r.sampleStates, samples, r.dimension);
    out.arrays["value"] = NpyArray::fromDoubles({samples}, r.values);
    json::Value metadata = std::holds_alternative<json::Value::Object>(r.metadata.storage())
        ? r.metadata : json::Value(json::Value::Object{});
    metadata.at("schema") = kSweepChunkSchema;
    metadata.at("sweep_id") = r.sweepId;
    metadata.at("first_point") = static_cast<double>(r.firstPoint);
    metadata.at("point_count") = static_cast<double>(r.pointCount);
    metadata.at("orbit_count") = static_cast<double>(orbits);
    metadata.at("sample_count") = static_cast<double>(samples);
    out.arrays["metadata_json"] = NpyArray::fromString(json::dump(metadata));
    if (packedSweepChunkInfo(path)) throw std::runtime_error("Sweep chunk already published: " + path.u8string());
    std::filesystem::create_directories(path.parent_path());
    writeNpzAtomicNew(path, out);
}

SweepChunkRecord readSweepChunk(const std::filesystem::path& path) {
    const auto record = readNpz(path);
    SweepChunkRecord r;
    r.metadata = record.metadataJson().empty() ? json::Value{} : json::parse(record.metadataJson());
    const auto& metadata = std::as_const(r.metadata);
    const auto schema = metadata.at("schema").string();
    const bool legacy = schema == "dynsyslab.sweep-chunk/v1";
    if (schema != kSweepChunkSchema && !legacy)
        throw std::runtime_error("not a sweep chunk archive: " + path.u8string());
    r.sweepId = metadata.at("sweep_id").string();
    r.firstPoint = static_cast<std::size_t>(metadata.at("first_point").number());
    r.pointCount = static_cast<std::size_t>(metadata.at("point_count").number());
    const auto& coordinates = record.at(legacy ? "point_coordinates" : "orbit_coordinates");
    r.axisCount = coordinates.shape.size() == 2 ? coordinates.shape[1] : 1;
    const auto& states = record.at("final_state");
    r.dimension = states.shape.size() == 2 ? states.shape[1] : 1;
    r.orbitCoordinates = coordinates.doubles();
    r.initialStates = numbers(record, "initial_state");
    r.finalStates = states.doubles();
    r.sampleCounts = numbers(record, "sample_count");
    r.sampleTimes = numbers(record, "sample_time");
    r.sampleStates = numbers(record, "section_state");
    r.values = numbers(record, "value");
    if (legacy) {  // v1: one orbit (start 0) per point of the chunk
        r.orbitPoints = numbers(record, "point_index");
        r.orbitStarts.assign(r.orbitPoints.size(), 0.0);
        for (const double point : numbers(record, "sample_point"))
            r.sampleOrbits.push_back(point - static_cast<double>(r.firstPoint));
    } else {
        r.orbitPoints = numbers(record, "orbit_point");
        r.orbitStarts = numbers(record, "orbit_start");
        r.sampleOrbits = numbers(record, "sample_orbit");
    }
    if (r.sampleOrbits.size() != r.values.size() || r.orbitStarts.size() != r.orbitPoints.size())
        throw std::runtime_error("sweep chunk is inconsistent: " + path.u8string());
    return r;
}

}  // namespace dynsyslab::core
