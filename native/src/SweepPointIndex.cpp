#include <dynsyslab/core/SweepPointIndex.hpp>

#include "JobStoreInternal.hpp"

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
        execute(database, "PRAGMA journal_mode=WAL;");
        execute(database,
            "CREATE TABLE IF NOT EXISTS sweep_points(orbit_key TEXT PRIMARY KEY,settings_key TEXT NOT NULL,"
            "branch_key TEXT NOT NULL DEFAULT '',coordinates_json TEXT NOT NULL,coordinate REAL NOT NULL,"
            "start_index INTEGER NOT NULL,start_state_hash TEXT NOT NULL,origin REAL NOT NULL DEFAULT 0,"
            "chunk_path TEXT NOT NULL,orbit_row INTEGER NOT NULL,sweep_id TEXT NOT NULL,"
            "sample_count INTEGER NOT NULL,created_utc TEXT NOT NULL);"
            "CREATE INDEX IF NOT EXISTS sweep_points_settings ON sweep_points(settings_key);"
            "CREATE INDEX IF NOT EXISTS sweep_points_branch ON sweep_points(branch_key);"
            "CREATE TABLE IF NOT EXISTS sweep_members(sweep_id TEXT NOT NULL,point INTEGER NOT NULL,"
            "start_index INTEGER NOT NULL,orbit_key TEXT NOT NULL,PRIMARY KEY(sweep_id,point,start_index));"
            "CREATE INDEX IF NOT EXISTS sweep_members_orbit ON sweep_members(orbit_key);"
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
    std::map<std::string, SweepPointRecord> result;
    for (const auto& key : orbitKeys) {
        if (result.count(key)) continue;
        Statement query(implementation_->database,
            std::string("SELECT ") + pointColumns + " FROM sweep_points WHERE orbit_key=?", "find sweep orbit");
        query.text(key);
        if (query.row()) result.emplace(key, pointRecord(query.get()));
    }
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
        " orbit_row,sample_count,coordinate FROM sweep_points WHERE settings_key=?",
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
