// The writing side of SweepPack.hpp, in the layout of tools/pack_sweep_chunks.py (which also verifies stores and keeps their
// diagram and overview tables; it adds those rows for chunks stored here the next time it runs).
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/SweepPack.hpp>

#include "JobStoreInternal.hpp"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <memory>

namespace dynsyslab::core {
namespace {

namespace fs = std::filesystem;
using namespace jobstore;
using Connection = std::unique_ptr<sqlite3, decltype(&sqlite3_close)>;

const std::vector<std::string> kHot{"metadata_json", "value", "orbit_coordinates", "point_coordinates", "orbit_point", "orbit_start",
                                    "point_index", "sample_count", "final_state"};

Connection open(const fs::path& path, const char* schema) {
    sqlite3* handle = nullptr;
    const int status = sqlite3_open_v2(path.u8string().c_str(), &handle, SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_FULLMUTEX, nullptr);
    Connection connection(handle, sqlite3_close);
    check(status, handle, "open the combined sweep store");
    sqlite3_busy_timeout(handle, 30000);
    std::error_code error;
    if (fs::file_size(path, error) == 0) execute(handle, "PRAGMA page_size=16384;");
    execute(handle, "PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL;");
    execute(handle, schema);
    return connection;
}

// As system_filename of the Python tool: the system's name when it is a plain identifier, else a hash of it.
std::string storeName(const std::string& system) {
    const auto plain = [](char c) { return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '_' || c == '-'; };
    if (!system.empty() && system[0] != '_' && system[0] != '-' && system != "catalog" && std::all_of(system.begin(), system.end(), plain))
        return system + ".sqlite";
    return "system-" + sha256Text(system).substr(0, 20) + ".sqlite";
}

void bindBlob(Statement& statement, int parameter, const void* data, std::size_t size) {
    if (sqlite3_bind_blob64(statement.get(), parameter, data, size, SQLITE_TRANSIENT) != SQLITE_OK)
        throw std::runtime_error("cannot bind a chunk of the combined sweep store");
}

std::vector<std::uint8_t> digestBytes(const std::string& hex) {
    std::vector<std::uint8_t> bytes;
    for (std::size_t i = 0; i + 1 < hex.size(); i += 2) bytes.push_back(static_cast<std::uint8_t>(std::stoi(hex.substr(i, 2), nullptr, 16)));
    return bytes;
}

// The header row a diagram is laid out from without opening the samples (readPackedSweepMetadata).
void insertHeader(sqlite3* store, const std::string& key, const SweepChunkRecord& record) {
    std::vector<double> rows = record.orbitCoordinates;
    for (const auto* part : {&record.orbitPoints, &record.orbitStarts, &record.sampleCounts}) rows.insert(rows.end(), part->begin(), part->end());
    if (rows.size() != (record.axisCount + 3) * record.orbitCount()) return;   // an older layout: read from the chunk itself
    const auto& settings = record.metadata.at("sweep");
    Statement insert(store, "INSERT OR IGNORE INTO chunk_headers(path,sweep_id,points,axes,dimension,component,wrap,orbits,rows)"
        " VALUES(?,?,?,?,?,?,?,?,?)", "store a chunk header");
    insert.text(key).text(record.sweepId).integer((long long)record.pointCount).integer((long long)record.axisCount).integer((long long)record.dimension);
    for (const char* name : {"value_component", "wrap_period"})
        if (settings.at(name).isNull()) insert.null(); else insert.real(settings.at(name).number());
    insert.integer((long long)record.orbitCount());
    bindBlob(insert, 9, rows.data(), rows.size() * sizeof(double));
    insert.run();
}

}  // namespace

SweepPackResult appendSweepPack(const fs::path& root, const std::string& system, const std::vector<std::string>& paths,
                                const std::function<void(std::size_t, std::size_t)>& progress, const std::function<bool()>& cancelled,
                                std::uint64_t spareBytes) {
    SweepPackResult result;
    const auto folder = root / "bifurcations";
    fs::create_directories(folder);
    const auto catalog = open(folder / "catalog.sqlite",
        "CREATE TABLE IF NOT EXISTS chunk_locations(path TEXT PRIMARY KEY, file TEXT NOT NULL);"
        "CREATE TABLE IF NOT EXISTS systems(system TEXT PRIMARY KEY, file TEXT NOT NULL UNIQUE); PRAGMA user_version=1;");
    std::vector<std::string> missing;
    for (const auto& path : paths) {
        Statement known(catalog.get(), "SELECT 1 FROM chunk_locations WHERE path=?", "find a stored chunk");
        known.text(path);
        if (known.row()) ++result.present; else missing.push_back(path);
    }
    if (missing.empty()) return result;
    const auto name = storeName(system);
    const auto store = open(folder / name,
        "CREATE TABLE IF NOT EXISTS chunks(path TEXT PRIMARY KEY, byte_count INTEGER NOT NULL, mtime_ns INTEGER NOT NULL,"
        " sha256 BLOB NOT NULL CHECK(length(sha256)=32), npz BLOB NOT NULL CHECK(length(npz)=byte_count));"
        "CREATE TABLE IF NOT EXISTS members(path TEXT NOT NULL REFERENCES chunks(path), name TEXT NOT NULL, npy BLOB NOT NULL,"
        " PRIMARY KEY(path,name)) WITHOUT ROWID;"
        "CREATE TABLE IF NOT EXISTS chunk_headers(path TEXT PRIMARY KEY REFERENCES chunks(path), sweep_id TEXT NOT NULL,"
        " points INTEGER NOT NULL, axes INTEGER NOT NULL, dimension INTEGER NOT NULL, component REAL, wrap REAL, orbits INTEGER NOT NULL,"
        " rows BLOB NOT NULL);"
        "CREATE TABLE IF NOT EXISTS diagrams(id TEXT PRIMARY KEY, definition_json TEXT NOT NULL);"
        "CREATE TABLE IF NOT EXISTS diagram_chunks(diagram_id TEXT NOT NULL REFERENCES diagrams(id), path TEXT NOT NULL REFERENCES chunks(path),"
        " PRIMARY KEY(diagram_id,path)) WITHOUT ROWID; PRAGMA user_version=1;");
    Statement(catalog.get(), "INSERT OR IGNORE INTO systems(system,file) VALUES(?,?)", "register a combined store").text(system).text(name).run();
    std::vector<std::string> stored;   // in the open transaction
    const auto publish = [&] {         // the catalog names a chunk only after the store holds it
        execute(store.get(), "COMMIT;");
        execute(catalog.get(), "BEGIN IMMEDIATE;");
        for (const auto& path : stored)
            Statement(catalog.get(), "INSERT OR IGNORE INTO chunk_locations(path,file) VALUES(?,?)", "publish a stored chunk").text(path).text(name).run();
        execute(catalog.get(), "COMMIT;");
        result.added += stored.size();
        stored.clear();
    };
    execute(store.get(), "BEGIN IMMEDIATE;");
    try {
        for (std::size_t i = 0; i < missing.size(); ++i) {
            if (progress) progress(i, missing.size());
            if (cancelled && cancelled()) { result.cancelled = true; break; }
            std::error_code error;
            if (i % 24 == 0) {
                if (const auto space = fs::space(folder, error); !error && space.available < spareBytes) { result.diskFull = true; break; }
                if (!stored.empty()) { publish(); execute(store.get(), "BEGIN IMMEDIATE;"); }
            }
            const auto& key = missing[i];
            const auto file = root / fs::u8path(key);
            const auto written = fs::last_write_time(file, error);
            std::ifstream input(file, std::ios::binary);
            if (error || !input) { ++result.skipped; continue; }
            const std::vector<std::uint8_t> bytes((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
            try {
                const auto members = npzMembers(bytes, kHot);
                const auto record = readSweepChunk(file);
                Sha256Stream digest;
                digest.update(bytes.data(), bytes.size());
                const auto sha = digestBytes(digest.finish());
                // The file clock of the C++ library counts 100 ns from 1601 on Windows; the store keeps Unix nanoseconds.
                const long long unixNs = (static_cast<long long>(written.time_since_epoch().count()) - 116444736000000000ll) * 100;
                Statement chunk(store.get(), "INSERT OR IGNORE INTO chunks(path,byte_count,mtime_ns,sha256,npz) VALUES(?,?,?,?,?)", "store a chunk");
                chunk.text(key).integer((long long)bytes.size()).integer(unixNs);
                bindBlob(chunk, 4, sha.data(), sha.size());
                bindBlob(chunk, 5, bytes.data(), bytes.size());
                chunk.run();
                for (const auto& [member, npy] : members) {
                    Statement insert(store.get(), "INSERT OR IGNORE INTO members(path,name,npy) VALUES(?,?,?)", "store a chunk member");
                    insert.text(key).text(member);
                    bindBlob(insert, 3, npy.data(), npy.size());
                    insert.run();
                }
                insertHeader(store.get(), key, record);
                stored.push_back(key);
            } catch (const std::runtime_error&) { ++result.skipped; }   // unreadable: the diagram reports it as before
        }
        publish();
    } catch (...) {
        if (!sqlite3_get_autocommit(store.get())) execute(store.get(), "ROLLBACK;");
        throw;
    }
    if (progress) progress(result.added, missing.size());
    return result;
}

}  // namespace dynsyslab::core
