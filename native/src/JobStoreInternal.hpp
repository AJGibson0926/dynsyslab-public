#pragma once
// Shared SQLite helpers for the JobStore translation units.

#include <dynsyslab/core/JobStore.hpp>

#include <sqlite3.h>

#include <string>
#include <vector>

namespace dynsyslab::core {

struct JobStore::Implementation {
    sqlite3* database{};
    explicit Implementation(const std::filesystem::path& path);
    ~Implementation();
};

namespace jobstore {

void check(int status, sqlite3* database, const char* operation);
void execute(sqlite3* database, const char* sql);
std::string timestamp();
std::string column(sqlite3_stmt* statement, int index);

// One prepared statement, finalized on scope exit; text bindings are copied.
// How long a connection waits for SQLite's single writer lock before reporting "database is locked".
// Every write in the job store and the sweep point index is short and additive, so waiting is always safe.
inline constexpr int kBusyTimeoutMs = 10 * 60 * 1000;

class Statement {
public:
    Statement(sqlite3* database, const std::string& sql, const char* operation);
    ~Statement();
    Statement(const Statement&) = delete;
    Statement& operator=(const Statement&) = delete;
    Statement& text(const std::string& value);
    Statement& integer(long long value);
    Statement& real(double value);
    Statement& null();
    bool row();   // sqlite3_step; true while a row is available
    void run();   // step to completion
    void reset(); // rebind from the first parameter (reuse one prepared statement in a loop)
    sqlite3_stmt* get() const { return statement_; }

private:
    sqlite3* database_{};
    sqlite3_stmt* statement_{};
    const char* operation_{};
    int parameter_{1};
};

extern const char* const columns;
JobRecord record(sqlite3_stmt* statement);
std::string encodeDependencies(const std::vector<JobDependency>& dependencies);
std::vector<JobDependency> decodeDependencies(const std::string& text);
// Sets status, message and progress unconditionally (terminal and administrative moves).
void setStatus(sqlite3* database, const std::string& id, JobStatus status,
               const std::string& message, double progress);
std::vector<JobRecord> select(sqlite3* database, const std::string& where,
                              const std::vector<std::string>& texts = {});
// As select, but leaves manifest_json empty: scheduling never reads manifests, which can be
// large (a sweep chunk's manifest carries its plan), so a scan of every job stays cheap.
std::vector<JobRecord> selectWithoutManifests(sqlite3* database, const std::string& where,
                                              const std::vector<std::string>& texts = {});

}  // namespace jobstore
}  // namespace dynsyslab::core
