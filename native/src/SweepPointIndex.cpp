#include <dynsyslab/core/SweepPointIndex.hpp>

#include "JobStoreInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <set>
#include <tuple>

namespace dynsyslab::core {

using namespace jobstore;

struct SweepPointIndex::Implementation {
    sqlite3* database{};
    explicit Implementation(const std::filesystem::path& path) {
        std::filesystem::create_directories(path.parent_path());
        check(sqlite3_open_v2(path.u8string().c_str(), &database,
            SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_FULLMUTEX, nullptr),
            database, "open sweep point index");
        sqlite3_busy_timeout(database, jobstore::kBusyTimeoutMs);  // writers wait their turn (JobStoreInternal.hpp)
        // Orbit keys are hashes, so every insert lands on a random page: with SQLite's 2 MB cache a store of a gigabyte read the
        // disk for each one, and a diagram of 12,000 orbits held the write lock for minutes. The cache is taken only as it fills.
        execute(database, "PRAGMA journal_mode=WAL; PRAGMA synchronous=NORMAL; PRAGMA cache_size=-131072;");
        execute(database,
            "CREATE TABLE IF NOT EXISTS sweep_points(orbit_key TEXT PRIMARY KEY,settings_key TEXT NOT NULL,"
            "branch_key TEXT NOT NULL DEFAULT '',coordinates_json TEXT NOT NULL,coordinate REAL NOT NULL,"
            "start_index INTEGER NOT NULL,start_state_hash TEXT NOT NULL,origin REAL NOT NULL DEFAULT 0,"
            "chunk_path TEXT NOT NULL,orbit_row INTEGER NOT NULL,sweep_id TEXT NOT NULL,"
            "sample_count INTEGER NOT NULL,created_utc TEXT NOT NULL);"
            "CREATE INDEX IF NOT EXISTS sweep_points_settings ON sweep_points(settings_key);"
            // A picked point asks for its nearest orbits: 4 s over 336,000 orbits without this index, milliseconds with it.
            "CREATE INDEX IF NOT EXISTS sweep_points_nearest ON sweep_points(settings_key,coordinate);"
            "CREATE INDEX IF NOT EXISTS sweep_points_branch ON sweep_points(branch_key);"
            "CREATE TABLE IF NOT EXISTS sweep_members(sweep_id TEXT NOT NULL,point INTEGER NOT NULL,"
            "start_index INTEGER NOT NULL,orbit_key TEXT NOT NULL,PRIMARY KEY(sweep_id,point,start_index));"
            "CREATE INDEX IF NOT EXISTS sweep_members_orbit ON sweep_members(orbit_key);"
            "CREATE TABLE IF NOT EXISTS sweep_batches(sweep_id TEXT PRIMARY KEY,batch TEXT NOT NULL,label TEXT NOT NULL);"
            "CREATE TABLE IF NOT EXISTS sweep_cycles(orbit_key TEXT PRIMARY KEY,settings_key TEXT NOT NULL,coordinates_json TEXT NOT NULL,"
            "coordinate REAL NOT NULL,period INTEGER NOT NULL,states BLOB);"
            "CREATE INDEX IF NOT EXISTS sweep_cycles_nearest ON sweep_cycles(settings_key,coordinate);"
            "CREATE TABLE IF NOT EXISTS sweep_repeats(orbit_key TEXT PRIMARY KEY,same_as TEXT NOT NULL);"
            "CREATE TABLE IF NOT EXISTS sweep_settings(settings_key TEXT PRIMARY KEY,system TEXT NOT NULL,"
            "description_json TEXT NOT NULL,created_utc TEXT NOT NULL);");
        // Added later: stores created before it gain the column (NULL for their existing orbits).
        bool hasTransient = false;
        {
            Statement columns(database, "PRAGMA table_info(sweep_points)", "read sweep_points columns");
            while (columns.row()) hasTransient = hasTransient || column(columns.get(), 1) == "transient_cycles";
        }
        if (!hasTransient) {
            // Another process may add it between the check and here; its "duplicate column" is success.
            char* error = nullptr;
            if (sqlite3_exec(database, "ALTER TABLE sweep_points ADD COLUMN transient_cycles INTEGER",
                             nullptr, nullptr, &error) != SQLITE_OK) {
                const std::string message = error ? error : "";
                sqlite3_free(error);
                if (message.find("duplicate column") == std::string::npos)
                    throw std::runtime_error("add sweep_points.transient_cycles: " + message);
            }
        }
    }
    ~Implementation() { if (database) sqlite3_close(database); }
};

namespace {

constexpr const char* pointColumns =
    "orbit_key,settings_key,branch_key,coordinates_json,coordinate,start_index,start_state_hash,origin,"
    "chunk_path,orbit_row,sweep_id,sample_count,created_utc,transient_cycles";

SweepPointRecord pointRecord(sqlite3_stmt* statement, int offset = 0) {
    SweepPointRecord result;
    result.orbitKey = column(statement, offset + 0);
    result.settingsKey = column(statement, offset + 1);
    result.branchKey = column(statement, offset + 2);
    result.coordinatesJson = column(statement, offset + 3);
    result.coordinate = sqlite3_column_double(statement, offset + 4);
    result.startIndex = static_cast<std::size_t>(sqlite3_column_int64(statement, offset + 5));
    result.startStateHash = column(statement, offset + 6);
    result.origin = sqlite3_column_double(statement, offset + 7);
    result.chunkPath = column(statement, offset + 8);
    result.orbitRow = static_cast<std::size_t>(sqlite3_column_int64(statement, offset + 9));
    result.sweepId = column(statement, offset + 10);
    result.sampleCount = static_cast<std::size_t>(sqlite3_column_int64(statement, offset + 11));
    result.createdUtc = column(statement, offset + 12);
    if (sqlite3_column_type(statement, offset + 13) != SQLITE_NULL)
        result.transientCycles = sqlite3_column_int64(statement, offset + 13);
    return result;
}

// BEGIN IMMEDIATE ... COMMIT, rolled back when the body throws.
template <typename Body>
void transaction(sqlite3* database, Body&& body) {
    execute(database, "BEGIN IMMEDIATE");
    try { body(); } catch (...) { sqlite3_exec(database, "ROLLBACK", nullptr, nullptr, nullptr); throw; }
    execute(database, "COMMIT");
}

}  // namespace

SweepPointIndex::SweepPointIndex(const std::filesystem::path& database)
    : implementation_(std::make_unique<Implementation>(database)) {}
SweepPointIndex::~SweepPointIndex() = default;

void SweepPointIndex::record(const std::vector<SweepPointRecord>& orbits) {
    auto* database = implementation_->database;
    transaction(database, [&] {
        Statement insert(database, std::string("INSERT OR IGNORE INTO sweep_points(") + pointColumns
            + ") VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?,?)", "record sweep orbit");  // prepared once
        for (const auto& orbit : orbits) {
            insert.reset();
            insert.text(orbit.orbitKey).text(orbit.settingsKey).text(orbit.branchKey).text(orbit.coordinatesJson)
                .real(orbit.coordinate).integer(static_cast<long long>(orbit.startIndex)).text(orbit.startStateHash)
                .real(orbit.origin).text(orbit.chunkPath).integer(static_cast<long long>(orbit.orbitRow))
                .text(orbit.sweepId).integer(static_cast<long long>(orbit.sampleCount))
                .text(orbit.createdUtc.empty() ? timestamp() : orbit.createdUtc);
            if (orbit.transientCycles >= 0) insert.integer(orbit.transientCycles); else insert.null();
            insert.run();
        }
    });
}

std::map<std::string, SweepPointRecord> SweepPointIndex::find(const std::vector<std::string>& orbitKeys) const {
    // One reading transaction (a savepoint: the caller may be in one): between separate statements another program's write empties the cache.
    auto* database = implementation_->database;
    struct Reading {
        sqlite3* database;
        explicit Reading(sqlite3* d) : database(d) { execute(database, "SAVEPOINT find_orbits"); }
        ~Reading() { sqlite3_exec(database, "RELEASE find_orbits", nullptr, nullptr, nullptr); }
    } reading(database);
    std::map<std::string, SweepPointRecord> result;
    std::vector<std::string> sorted(orbitKeys);   // neighbouring keys share pages
    std::sort(sorted.begin(), sorted.end());
    sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());
    Statement query(database, std::string("SELECT ") + pointColumns + " FROM sweep_points WHERE orbit_key=?", "find sweep orbit");
    for (const auto& key : sorted) {
        query.reset();
        query.text(key);
        if (query.row()) result.emplace_hint(result.end(), key, pointRecord(query.get()));
    }
    query.reset();
    return result;
}

std::vector<SweepPointRecord> SweepPointIndex::bySettings(const std::string& settingsKey) const {
    Statement query(implementation_->database, std::string("SELECT ") + pointColumns
        + " FROM sweep_points WHERE settings_key=? ORDER BY coordinate,start_index", "list sweep orbits");
    query.text(settingsKey);
    std::vector<SweepPointRecord> result;
    while (query.row()) result.push_back(pointRecord(query.get()));
    return result;
}

std::vector<SweepDisplayReference> SweepPointIndex::displayReferences(const std::string& settingsKey) const {
    // The Viewer groups references by chunk and does not need a coordinate sort
    // or integration metadata for every orbit.
    Statement query(implementation_->database,
        "SELECT chunk_path,sweep_id,created_utc,CASE WHEN branch_key='solution_archive' THEN orbit_key ELSE '' END,"
        " orbit_row,sample_count,coordinate FROM sweep_points WHERE settings_key=?"
        " AND orbit_key NOT IN (SELECT orbit_key FROM sweep_repeats)",
        "find sweep display references");
    query.text(settingsKey);
    std::vector<SweepDisplayReference> result;
    while (query.row()) {
        auto* row = query.get();
        result.push_back({column(row, 0), column(row, 1), column(row, 2), column(row, 3),
            static_cast<std::size_t>(sqlite3_column_int64(row, 4)),
            static_cast<std::size_t>(sqlite3_column_int64(row, 5)), sqlite3_column_double(row, 6)});
    }
    return result;
}

std::vector<SweepPointRecord> SweepPointIndex::nearCoordinate(const std::string& settingsKey,
    double coordinate, std::size_t perSide) const {
    std::vector<SweepPointRecord> result;
    for (const auto* ordering : {"coordinate>=? ORDER BY coordinate", "coordinate<? ORDER BY coordinate DESC"}) {
        Statement query(implementation_->database, std::string("SELECT ") + pointColumns
            + " FROM sweep_points WHERE settings_key=? AND " + ordering + " LIMIT ?", "find nearby sweep orbits");
        query.text(settingsKey).real(coordinate).integer(static_cast<long long>(perSide));
        while (query.row()) result.push_back(pointRecord(query.get()));
    }
    return result;
}

std::vector<SweepPointRecord> SweepPointIndex::nearLines(const std::string& settingsKey, double coordinate, double within,
    const std::function<bool(const SweepPointRecord&)>& accept) const {
    constexpr std::size_t patience = 4096;
    std::vector<SweepPointRecord> result;
    for (const auto* side : {"coordinate>=? AND coordinate<=? ORDER BY coordinate", "coordinate<? AND coordinate>=? ORDER BY coordinate DESC"}) {
        const bool above = side[10] == '>';
        Statement query(implementation_->database, std::string("SELECT ") + pointColumns
            + " FROM sweep_points WHERE settings_key=? AND orbit_key NOT IN (SELECT orbit_key FROM sweep_repeats) AND " + side, "find the diagram's lines near a parameter");
        query.text(settingsKey).real(coordinate).real(above ? coordinate + within : coordinate - within);
        std::set<std::tuple<std::string, std::string, std::size_t>> seen;
        for (std::size_t idle = 0; idle < patience && query.row(); ++idle) {
            auto record = pointRecord(query.get());
            if ((accept && !accept(record)) || !seen.emplace(record.sweepId, record.branchKey, record.startIndex).second) continue;
            idle = 0;
            result.push_back(std::move(record));
        }
    }
    return result;
}

std::vector<SweepCycle> SweepPointIndex::cyclesAt(const std::vector<std::string>& settingsKeys, double coordinate) const {
    std::vector<SweepCycle> result;
    const double slack = 1e-12 * std::abs(coordinate);   // equal to 12 digits, as the store's keys round
    Statement query(implementation_->database, "SELECT orbit_key,coordinates_json,period,states FROM sweep_cycles"
        " WHERE settings_key=? AND coordinate BETWEEN ? AND ? AND period>0", "find the cycles at a parameter");
    for (const auto& key : settingsKeys) {
        query.reset();
        query.text(key).real(coordinate - slack).real(coordinate + slack);
        while (query.row()) {
            SweepCycle cycle{column(query.get(), 0), key, column(query.get(), 1), coordinate, static_cast<std::size_t>(sqlite3_column_int64(query.get(), 2)), {}};
            const auto* bytes = static_cast<const unsigned char*>(sqlite3_column_blob(query.get(), 3));
            cycle.states.resize(static_cast<std::size_t>(sqlite3_column_bytes(query.get(), 3)) / sizeof(double));
            if (bytes) std::memcpy(cycle.states.data(), bytes, cycle.states.size() * sizeof(double));
            result.push_back(std::move(cycle));
        }
    }
    return result;
}

void SweepPointIndex::recordCycles(const std::vector<SweepCycle>& cycles, const std::vector<std::pair<std::string, std::string>>& repeats) {
    if (cycles.empty() && repeats.empty()) return;
    auto* database = implementation_->database;
    transaction(database, [&] {
        Statement cycle(database, "INSERT OR REPLACE INTO sweep_cycles(orbit_key,settings_key,coordinates_json,coordinate,period,states)"
                                  " VALUES(?,?,?,?,?,?)", "record sweep cycle");
        for (const auto& item : cycles) {
            cycle.reset();
            cycle.text(item.orbitKey).text(item.settingsKey).text(item.coordinatesJson).real(item.coordinate).integer(static_cast<long long>(item.period));
            check(sqlite3_bind_blob(cycle.get(), 6, item.states.data(), static_cast<int>(item.states.size() * sizeof(double)), SQLITE_TRANSIENT),
                  database, "record sweep cycle");
            cycle.run();
        }
        Statement repeat(database, "INSERT OR REPLACE INTO sweep_repeats(orbit_key,same_as) VALUES(?,?)", "record sweep repeat");
        for (const auto& [orbit, other] : repeats) {
            repeat.reset();
            repeat.text(orbit).text(other);
            repeat.run();
        }
    });
}

std::vector<SweepPointRecord> SweepPointIndex::unexamined(const std::string& settingsKey) const {
    Statement query(implementation_->database, std::string("SELECT ") + pointColumns + " FROM sweep_points WHERE settings_key=?"
        " AND branch_key<>'solution_archive' AND orbit_key NOT IN (SELECT orbit_key FROM sweep_repeats)"
        " AND orbit_key NOT IN (SELECT orbit_key FROM sweep_cycles) ORDER BY chunk_path,orbit_row", "list orbits to examine");
    query.text(settingsKey);
    std::vector<SweepPointRecord> result;
    while (query.row()) result.push_back(pointRecord(query.get()));
    return result;
}

void SweepPointIndex::forgetCycles(const std::string& settingsKey) {
    transaction(implementation_->database, [&] {
        Statement(implementation_->database, "DELETE FROM sweep_repeats WHERE orbit_key IN (SELECT orbit_key FROM sweep_points WHERE settings_key=?)",
                  "forget sweep repeats").text(settingsKey).run();
        Statement(implementation_->database, "DELETE FROM sweep_cycles WHERE settings_key=?", "forget sweep cycles").text(settingsKey).run();
    });
}

std::vector<SweepSettingsGroup> SweepPointIndex::settingsDescriptions() const {
    Statement query(implementation_->database, "SELECT settings_key,system,description_json FROM sweep_settings", "list sweep settings");
    std::vector<SweepSettingsGroup> result;
    while (query.row()) result.push_back({column(query.get(), 0), column(query.get(), 1), column(query.get(), 2), 0});
    return result;
}

std::vector<std::string> SweepPointIndex::sweepsOf(const std::string& settingsKey) const {
    Statement query(implementation_->database, "SELECT DISTINCT sweep_id FROM sweep_points WHERE settings_key=?", "list a group's sweeps");
    query.text(settingsKey);
    std::vector<std::string> result;
    while (query.row()) result.push_back(column(query.get(), 0));
    return result;
}

std::vector<std::pair<double, std::string>> SweepPointIndex::coordinatesIn(const std::string& settingsKey, double first, double last) const {
    Statement query(implementation_->database, "SELECT DISTINCT coordinate,coordinates_json FROM sweep_points"
        " WHERE settings_key=? AND coordinate BETWEEN ? AND ? ORDER BY coordinate", "list a range's parameter values");
    query.text(settingsKey).real(first).real(last);
    std::vector<std::pair<double, std::string>> result;
    while (query.row()) result.push_back({sqlite3_column_double(query.get(), 0), column(query.get(), 1)});
    return result;
}

void SweepPointIndex::setBatch(const std::vector<std::string>& sweepIds, const std::string& batch, const std::string& label) {
    execute(implementation_->database, "BEGIN IMMEDIATE;");
    try {
        for (const auto& id : sweepIds)
            if (batch.empty()) Statement(implementation_->database, "DELETE FROM sweep_batches WHERE sweep_id=?", "separate sweeps").text(id).run();
            else Statement(implementation_->database, "INSERT OR REPLACE INTO sweep_batches(sweep_id,batch,label) VALUES(?,?,?)",
                           "consolidate sweeps").text(id).text(batch).text(label).run();
        execute(implementation_->database, "COMMIT;");
    } catch (...) { execute(implementation_->database, "ROLLBACK;"); throw; }
}

std::vector<SweepPointRecord> SweepPointIndex::byBranch(const std::string& branchKey) const {
    Statement query(implementation_->database, std::string("SELECT ") + pointColumns
        + " FROM sweep_points WHERE branch_key=? ORDER BY coordinate", "list branch orbits");
    query.text(branchKey);
    std::vector<SweepPointRecord> result;
    while (query.row()) result.push_back(pointRecord(query.get()));
    return result;
}

void SweepPointIndex::recordSettings(const std::string& settingsKey, const std::string& system,
                                     const std::string& descriptionJson) {
    Statement(implementation_->database, "INSERT OR IGNORE INTO sweep_settings(settings_key,system,description_json,"
              "created_utc) VALUES(?,?,?,?)", "record sweep settings")
        .text(settingsKey).text(system).text(descriptionJson).text(timestamp()).run();
}

std::vector<SweepSettingsGroup> SweepPointIndex::settingsGroups(const std::string& system) const {
    Statement query(implementation_->database,
        "SELECT s.settings_key,s.system,s.description_json,(SELECT COUNT(*) FROM sweep_points p"
        " WHERE p.settings_key=s.settings_key) FROM sweep_settings s WHERE ?='' OR s.system=?"
        " ORDER BY s.created_utc", "list sweep settings");
    query.text(system).text(system);
    std::vector<SweepSettingsGroup> result;
    while (query.row())
        result.push_back({column(query.get(), 0), column(query.get(), 1), column(query.get(), 2),
                          static_cast<std::size_t>(sqlite3_column_int64(query.get(), 3))});
    return result;
}

void SweepPointIndex::setMembers(const std::string& sweepId, const std::vector<SweepMember>& members) {
    auto* database = implementation_->database;
    transaction(database, [&] {
        Statement(database, "DELETE FROM sweep_members WHERE sweep_id=?", "clear sweep members").text(sweepId).run();
        Statement insert(database, "INSERT INTO sweep_members(sweep_id,point,start_index,orbit_key) VALUES(?,?,?,?)",
                         "record sweep member");  // prepared once
        for (const auto& member : members) {
            insert.reset();
            insert.text(sweepId).integer(static_cast<long long>(member.point))
                .integer(static_cast<long long>(member.startIndex)).text(member.orbitKey).run();
        }
    });
}

std::vector<std::pair<std::string, std::size_t>> SweepPointIndex::memberCounts() const {
    Statement query(implementation_->database, "SELECT sweep_id,COUNT(*) FROM sweep_members GROUP BY sweep_id",
                    "count sweep members");
    std::vector<std::pair<std::string, std::size_t>> result;
    while (query.row())
        result.emplace_back(column(query.get(), 0), static_cast<std::size_t>(sqlite3_column_int64(query.get(), 1)));
    return result;
}

std::size_t SweepPointIndex::removeMembers(const std::string& sweepId) {
    Statement(implementation_->database, "DELETE FROM sweep_members WHERE sweep_id=?", "remove sweep members")
        .text(sweepId).run();
    return static_cast<std::size_t>(sqlite3_changes(implementation_->database));
}

std::vector<std::pair<SweepMember, std::optional<SweepPointRecord>>> SweepPointIndex::members(
    const std::string& sweepId) const {
    std::string columnsOfPoint;
    for (const char* name : {"orbit_key", "settings_key", "branch_key", "coordinates_json", "coordinate",
                             "start_index", "start_state_hash", "origin", "chunk_path", "orbit_row", "sweep_id",
                             "sample_count", "created_utc", "transient_cycles"})
        columnsOfPoint += std::string(columnsOfPoint.empty() ? "" : ",") + "p." + name;
    Statement query(implementation_->database,
        "SELECT m.point,m.start_index,m.orbit_key," + columnsOfPoint
            + " FROM sweep_members m LEFT JOIN sweep_points p ON p.orbit_key=m.orbit_key"
              " WHERE m.sweep_id=? ORDER BY m.point,m.start_index", "list sweep members");
    query.text(sweepId);
    std::vector<std::pair<SweepMember, std::optional<SweepPointRecord>>> result;
    while (query.row()) {
        SweepMember member{sweepId, static_cast<std::size_t>(sqlite3_column_int64(query.get(), 0)),
                           static_cast<std::size_t>(sqlite3_column_int64(query.get(), 1)), column(query.get(), 2)};
        std::optional<SweepPointRecord> point;
        if (sqlite3_column_type(query.get(), 3) != SQLITE_NULL) point = pointRecord(query.get(), 3);
        result.emplace_back(std::move(member), std::move(point));
    }
    return result;
}

}  // namespace dynsyslab::core
