#include <dynsyslab/core/SweepPack.hpp>

#ifdef DYNSYSLAB_SWEEP_PACK
#include <sqlite3.h>
#include <algorithm>
#include <chrono>
#include <cstring>
#include <map>
#include <memory>

namespace dynsyslab::core {
namespace {
namespace fs = std::filesystem;
using Connection = std::unique_ptr<sqlite3, decltype(&sqlite3_close)>;
using Statement = std::unique_ptr<sqlite3_stmt, decltype(&sqlite3_finalize)>;

sqlite3* database(const fs::path& path) {
    struct Cached {
        Connection connection{nullptr, sqlite3_close};
        std::chrono::steady_clock::time_point nextOpen{};
    };
    static thread_local std::map<fs::path, Cached> connections;
    if (connections.size() > 32 && !connections.count(path)) connections.clear();
    auto& cached = connections[path];
    if (cached.connection) return cached.connection.get();
    const auto now = std::chrono::steady_clock::now();
    if (now < cached.nextOpen) return nullptr;
    sqlite3* handle = nullptr;
    const auto rc = sqlite3_open_v2(path.u8string().c_str(), &handle, SQLITE_OPEN_READONLY | SQLITE_OPEN_NOMUTEX, nullptr);
    Connection connection(handle, sqlite3_close);
    if (rc != SQLITE_OK) {
        cached.nextOpen = now + std::chrono::seconds(2);
        return nullptr;
    }
    sqlite3_busy_timeout(handle, 300);
    sqlite3_exec(handle, "PRAGMA mmap_size=8589934592; PRAGMA cache_size=-8192;", nullptr, nullptr, nullptr);
    cached.connection = std::move(connection);
    return handle;
}

Statement query(sqlite3* db, const char* sql, const std::string& key) {
    sqlite3_stmt* raw = nullptr;
    if (db && sqlite3_prepare_v2(db, sql, -1, &raw, nullptr) == SQLITE_OK) {
        sqlite3_bind_text(raw, 1, key.c_str(), -1, SQLITE_TRANSIENT);
    } else if (raw) {
        sqlite3_finalize(raw);
        raw = nullptr;
    }
    return {raw, sqlite3_finalize};
}

bool next(sqlite3_stmt* statement) {
    return statement && sqlite3_step(statement) == SQLITE_ROW;
}

std::string text(sqlite3_stmt* statement, int column) {
    const auto* data = reinterpret_cast<const char*>(sqlite3_column_text(statement, column));
    return data ? std::string(data, sqlite3_column_bytes(statement, column)) : std::string{};
}

std::vector<std::uint8_t> blob(sqlite3_stmt* statement, int column) {
    const auto* data = static_cast<const std::uint8_t*>(sqlite3_column_blob(statement, column));
    return data ? std::vector<std::uint8_t>(data, data + sqlite3_column_bytes(statement, column))
                : std::vector<std::uint8_t>{};
}

struct Location { sqlite3* db{}; std::string key; };
Location locate(const fs::path& path) {
    if (path.extension() != L".npz" || path.parent_path().filename() != L"chunks") return {};
    const auto sweeps = path.parent_path().parent_path().parent_path();
    if (sweeps.filename() != L"sweeps") return {};
    const auto root = sweeps.parent_path();
    const auto key = path.lexically_relative(root.empty() ? fs::path(".") : root).generic_u8string();
    auto file = query(database(root / "bifurcations" / "catalog.sqlite"),
                      "SELECT file FROM chunk_locations WHERE path=?", key);
    if (next(file.get())) {
        const auto name = fs::u8path(text(file.get(), 0));
        if (name.has_parent_path() || name.extension() != L".sqlite") return {};
        return {database(root / "bifurcations" / name), key};
    }
    return {database(root / "sweep-chunks.sqlite"), key};
}

struct OverviewLocation {
    fs::path file;
    std::string key;
};
std::optional<OverviewLocation> locateOverview(const fs::path& status, const std::string& view) {
    const auto sweeps = status.parent_path().parent_path();
    if (status.filename() != L"status.json" || sweeps.filename() != L"sweeps") return std::nullopt;
    const auto root = sweeps.parent_path();
    const auto prefix = std::string("sweeps/") + status.parent_path().filename().u8string() + "/chunks/";
    auto row = query(database(root / "bifurcations" / "catalog.sqlite"),
        "SELECT file FROM chunk_locations WHERE path>=?1 AND path<?2 ORDER BY path LIMIT 1", prefix);
    if (!row) return std::nullopt;
    auto end = prefix;
    ++end.back();
    sqlite3_bind_text(row.get(), 2, end.c_str(), -1, SQLITE_TRANSIENT);
    if (!next(row.get())) return std::nullopt;
    const auto name = fs::u8path(text(row.get(), 0));
    if (name.has_parent_path() || name.extension() != L".sqlite") return std::nullopt;
    return OverviewLocation{root / "bifurcations" / name, status.parent_path().filename().u8string() + "|" + view};
}
} // namespace

std::optional<PackedSweepChunkInfo> packedSweepChunkInfo(const fs::path& path) {
    const auto [db, key] = locate(path);
    auto entry = query(db, "SELECT lower(hex(sha256)),byte_count FROM chunks WHERE path=?", key);
    if (!next(entry.get())) return std::nullopt;
    return PackedSweepChunkInfo{text(entry.get(), 0), static_cast<std::uint64_t>(sqlite3_column_int64(entry.get(), 1))};
}

std::optional<std::vector<std::uint8_t>> readPackedSweepChunk(const fs::path& path) {
    const auto [db, key] = locate(path);
    auto entry = query(db, "SELECT npz FROM chunks WHERE path=?", key);
    if (!next(entry.get())) return std::nullopt;
    return blob(entry.get(), 0);
}

std::optional<PackedSweepMembers> readPackedSweepMembers(const fs::path& path, const std::vector<std::string>& names) {
    static const std::vector<std::string> hot{"metadata_json", "value", "orbit_coordinates", "point_coordinates",
        "orbit_point", "orbit_start", "point_index", "sample_count", "final_state"};
    if (names.empty() || std::any_of(names.begin(), names.end(), [&](const auto& name) {
        return std::find(hot.begin(), hot.end(), name) == hot.end();
    })) return std::nullopt;
    const auto [db, key] = locate(path);
    auto entry = query(db, "SELECT npy FROM members WHERE path=? AND name=?", key);
    if (!entry) return std::nullopt;
    PackedSweepMembers result;
    for (const auto& name : names) {
        sqlite3_reset(entry.get());
        sqlite3_bind_text(entry.get(), 2, name.c_str(), -1, SQLITE_TRANSIENT);
        const int status = sqlite3_step(entry.get());
        if (status == SQLITE_ROW) result.emplace_back(name, blob(entry.get(), 0));
        else if (status != SQLITE_DONE) return std::nullopt;
    }
    if (result.empty()) return std::nullopt;
    return result;
}

std::vector<fs::path> packedSweepChunkFiles(const fs::path& sweepFolder) {
    const auto sweeps = sweepFolder.parent_path();
    if (sweeps.filename() != L"sweeps") return {};
    const auto root = sweeps.parent_path();
    const auto prefix = std::string("sweeps/") + sweepFolder.filename().u8string() + "/chunks/";
    std::vector<fs::path> result;
    for (const auto& [path, table] : std::initializer_list<std::pair<fs::path, const char*>>{
             {root / "bifurcations" / "catalog.sqlite", "chunk_locations"}, {root / "sweep-chunks.sqlite", "chunks"}}) {
        const std::string sql = "SELECT path FROM " + std::string(table) + " WHERE path>=?1 AND path<?2 ORDER BY path";
        auto rows = query(database(path), sql.c_str(), prefix);
        if (!rows) continue;
        auto end = prefix;
        ++end.back();
        sqlite3_bind_text(rows.get(), 2, end.c_str(), -1, SQLITE_TRANSIENT);
        while (next(rows.get())) result.push_back(root / fs::u8path(text(rows.get(), 0)));
    }
    return result;
}

std::vector<PackedSweepMetadata> readPackedSweepMetadata(const fs::path& status) {
    std::vector<PackedSweepMetadata> result;
    const auto location = locateOverview(status, {});
    if (!location) return result;
    const auto root = status.parent_path().parent_path().parent_path();
    auto rows = query(database(location->file),
        "SELECT h.path,h.sweep_id,h.points,h.axes,h.dimension,h.component,h.wrap,h.orbits,h.rows,"
        " lower(hex(c.sha256)),c.byte_count,c.mtime_ns"
        " FROM chunk_headers h JOIN chunks c ON c.path=h.path WHERE h.path>=? ORDER BY h.path", "sweeps/");
    while (next(rows.get())) {
        auto* row = rows.get();
        const auto axes = sqlite3_column_int64(row, 3), dimension = sqlite3_column_int64(row, 4);
        const auto orbits = sqlite3_column_int64(row, 7), points = sqlite3_column_int64(row, 2);
        const auto* bytes = static_cast<const char*>(sqlite3_column_blob(row, 8));
        if (!bytes || axes <= 0 || axes > 64 || dimension <= 0 || orbits <= 0 || orbits > 1000000 || points < 0
            || sqlite3_column_bytes(row, 8) != static_cast<int>((axes + 3) * orbits * sizeof(double))) continue;
        SweepChunkRecord record;
        record.sweepId = text(row, 1);
        record.pointCount = static_cast<std::size_t>(points);
        record.axisCount = static_cast<std::size_t>(axes);
        record.dimension = static_cast<std::size_t>(dimension);
        if (sqlite3_column_type(row, 5) != SQLITE_NULL && sqlite3_column_type(row, 6) != SQLITE_NULL)
            record.metadata = json::Value::Object{{"value_component", sqlite3_column_double(row, 5)},
                                                   {"wrap_period", sqlite3_column_double(row, 6)}};
        const auto read = [&](std::vector<double>& values, std::size_t size) {
            values.resize(size);
            std::memcpy(values.data(), bytes, size * sizeof(double));
            bytes += size * sizeof(double);
        };
        read(record.orbitCoordinates, orbits * axes);
        read(record.orbitPoints, orbits);
        read(record.orbitStarts, orbits);
        read(record.sampleCounts, orbits);
        result.push_back({(root / fs::u8path(text(row, 0))).lexically_normal(), std::move(record), text(row, 9),
            static_cast<std::uint64_t>(sqlite3_column_int64(row, 10)), sqlite3_column_int64(row, 11)});
    }
    return result;
}

std::optional<std::vector<std::uint8_t>> readPackedSweepOverview(const fs::path& status, const std::string& view) {
    const auto location = locateOverview(status, view);
    if (!location) return std::nullopt;
    auto row = query(database(location->file), "SELECT payload FROM viewer_overviews WHERE key=? AND length(payload)<=50331648", location->key);
    if (!next(row.get())) return std::nullopt;
    return blob(row.get(), 0);
}

} // namespace dynsyslab::core

#else
namespace dynsyslab::core {
std::optional<PackedSweepChunkInfo> packedSweepChunkInfo(const std::filesystem::path&) { return {}; }
std::vector<std::filesystem::path> packedSweepChunkFiles(const std::filesystem::path&) { return {}; }
std::optional<std::vector<std::uint8_t>> readPackedSweepChunk(const std::filesystem::path&) { return {}; }
std::optional<PackedSweepMembers> readPackedSweepMembers(const std::filesystem::path&, const std::vector<std::string>&) { return {}; }
std::vector<PackedSweepMetadata> readPackedSweepMetadata(
    const std::filesystem::path&) { return {}; }
std::optional<std::vector<std::uint8_t>> readPackedSweepOverview(const std::filesystem::path&, const std::string&) { return {}; }
} // namespace dynsyslab::core
#endif

namespace dynsyslab::core {
bool sweepChunkAvailable(const std::filesystem::path& path) {
    std::error_code error;
    return std::filesystem::is_regular_file(path, error) || packedSweepChunkInfo(path).has_value();
}
} // namespace dynsyslab::core
