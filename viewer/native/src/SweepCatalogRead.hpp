#pragma once

#include <sqlite3.h>
#include <filesystem>
#include <memory>
#include <string>

namespace dsl {

using CatalogConnection = std::unique_ptr<sqlite3, decltype(&sqlite3_close)>;
using CatalogStatement = std::unique_ptr<sqlite3_stmt, decltype(&sqlite3_finalize)>;

inline CatalogConnection openSweepCatalog(const std::filesystem::path& root) {
    if (root.empty()) return {nullptr, sqlite3_close};
    const auto path = root / "job_manager" / "state.sqlite";
    sqlite3* handle = nullptr;
    const auto result = sqlite3_open_v2(path.u8string().c_str(), &handle, SQLITE_OPEN_READONLY | SQLITE_OPEN_NOMUTEX, nullptr);
    CatalogConnection connection(handle, sqlite3_close);
    if (result != SQLITE_OK) return {nullptr, sqlite3_close};
    // Browsing the archive must not wait behind a writer or try to migrate the scheduler.
    sqlite3_busy_timeout(handle, 300);
    return connection;
}

inline CatalogStatement sweepCatalogQuery(sqlite3* connection, const char* sql) {
    sqlite3_stmt* statement = nullptr;
    if (connection && sqlite3_prepare_v2(connection, sql, -1, &statement, nullptr) != SQLITE_OK) {
        sqlite3_finalize(statement);
        statement = nullptr;
    }
    return {statement, sqlite3_finalize};
}

inline std::string catalogText(sqlite3_stmt* statement, int column) {
    const auto* value = reinterpret_cast<const char*>(sqlite3_column_text(statement, column));
    return value ? std::string(value, sqlite3_column_bytes(statement, column)) : std::string{};
}

}  // namespace dsl
