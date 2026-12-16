#include <dynsyslab/core/CampaignRegistry.hpp>

#include "JobReadiness.hpp"

namespace dynsyslab::core {

using namespace jobstore;

struct CampaignRegistry::Implementation {
    sqlite3* database{};
    std::filesystem::path path;
    explicit Implementation(const std::filesystem::path& file) : path(file) {
        std::filesystem::create_directories(path.parent_path());
        check(sqlite3_open_v2(path.u8string().c_str(), &database,
            SQLITE_OPEN_READWRITE | SQLITE_OPEN_CREATE | SQLITE_OPEN_FULLMUTEX, nullptr),
            database, "open campaign registry");
        sqlite3_busy_timeout(database, jobstore::kBusyTimeoutMs);  // writers wait their turn (JobStoreInternal.hpp)
        execute(database, "PRAGMA journal_mode=WAL;");
        execute(database,
            "CREATE TABLE IF NOT EXISTS campaign_plans(id TEXT PRIMARY KEY,label TEXT NOT NULL,"
            "kind TEXT NOT NULL,point_count INTEGER NOT NULL,plan_json TEXT NOT NULL,"
            "created_utc TEXT NOT NULL);"
            "CREATE TABLE IF NOT EXISTS campaign_chunks(campaign_id TEXT NOT NULL,"
            "first_point INTEGER NOT NULL,point_count INTEGER NOT NULL,job_id TEXT NOT NULL DEFAULT '',"
            "manifest_path TEXT NOT NULL DEFAULT '',updated_utc TEXT NOT NULL,"
            "PRIMARY KEY(campaign_id,first_point));"
            "CREATE INDEX IF NOT EXISTS campaign_chunks_job ON campaign_chunks(job_id);"
            "CREATE TABLE IF NOT EXISTS campaign_specs(spec_hash TEXT PRIMARY KEY,campaign_id TEXT NOT NULL,"
            "created_utc TEXT NOT NULL);"
            "CREATE TABLE IF NOT EXISTS campaign_duplicates(campaign_id TEXT PRIMARY KEY,kept_id TEXT NOT NULL,"
            "reason TEXT NOT NULL DEFAULT '',recorded_utc TEXT NOT NULL);");
    }
    ~Implementation() { if (database) sqlite3_close(database); }
};

CampaignRegistry::CampaignRegistry(const std::filesystem::path& database)
    : implementation_(std::make_unique<Implementation>(database)) {}
CampaignRegistry::~CampaignRegistry() = default;

void CampaignRegistry::registerPlan(const CampaignPlanRecord& plan) {
    Statement(implementation_->database,
        "INSERT OR IGNORE INTO campaign_plans(id,label,kind,point_count,plan_json,created_utc)"
        " VALUES(?,?,?,?,?,?)", "register campaign plan")
        .text(plan.id).text(plan.label).text(plan.kind)
        .integer(static_cast<long long>(plan.pointCount)).text(plan.planJson)
        .text(plan.createdUtc.empty() ? timestamp() : plan.createdUtc).run();
}

void CampaignRegistry::recordChunk(const CampaignChunkRecord& chunk) {
    Statement(implementation_->database,
        "INSERT INTO campaign_chunks(campaign_id,first_point,point_count,job_id,manifest_path,"
        "updated_utc) VALUES(?,?,?,?,?,?) ON CONFLICT(campaign_id,first_point) DO UPDATE SET "
        "point_count=excluded.point_count,"
        "job_id=CASE WHEN excluded.job_id='' THEN job_id ELSE excluded.job_id END,"
        "manifest_path=CASE WHEN excluded.manifest_path='' THEN manifest_path"
        " ELSE excluded.manifest_path END,updated_utc=excluded.updated_utc", "record campaign chunk")
        .text(chunk.campaignId).integer(static_cast<long long>(chunk.firstPoint))
        .integer(static_cast<long long>(chunk.pointCount)).text(chunk.jobId)
        .text(chunk.manifestPath).text(timestamp()).run();
}

namespace {
CampaignPlanRecord planRecord(sqlite3_stmt* statement) {
    return {column(statement, 0), column(statement, 1), column(statement, 2),
            static_cast<std::size_t>(sqlite3_column_int64(statement, 3)), column(statement, 4),
            column(statement, 5)};
}
constexpr const char* planColumns = "id,label,kind,point_count,plan_json,created_utc";
}  // namespace

std::optional<CampaignPlanRecord> CampaignRegistry::plan(const std::string& id) const {
    Statement query(implementation_->database,
        std::string("SELECT ") + planColumns + " FROM campaign_plans WHERE id=?", "find campaign");
    query.text(id);
    if (!query.row()) return std::nullopt;
    return planRecord(query.get());
}

std::vector<CampaignPlanRecord> CampaignRegistry::plans(std::size_t limit) const {
    Statement query(implementation_->database,
        std::string("SELECT ") + planColumns
            + " FROM campaign_plans ORDER BY created_utc DESC,rowid DESC LIMIT ?", "list campaigns");
    query.integer(static_cast<long long>(limit));
    std::vector<CampaignPlanRecord> result;
    while (query.row()) result.push_back(planRecord(query.get()));
    return result;
}

std::vector<std::string> CampaignRegistry::chunkManifestPaths(const std::string& kind) const {
    Statement query(implementation_->database,
        "SELECT c.manifest_path FROM campaign_plans p JOIN campaign_chunks c ON c.campaign_id=p.id"
        " WHERE p.kind=? AND c.manifest_path<>''", "list campaign chunk manifests");
    query.text(kind);
    std::vector<std::string> paths;
    while (query.row()) paths.push_back(column(query.get(), 0));
    return paths;
}

bool CampaignRegistry::registerCampaign(const CampaignRegistration& registration) {
    { JobStore schema(implementation_->path); }  // the jobs table and its indexes exist
    auto* database = implementation_->database;
    bool registered = false;
    immediateTransaction(database, [&] {
        {
            Statement exists(database, "SELECT 1 FROM campaign_plans WHERE id=?", "find campaign");
            exists.text(registration.plan.id);
            if (exists.row()) return;
        }
        const auto now = timestamp();
        const auto& plan = registration.plan;
        Statement(database, "INSERT INTO campaign_plans(id,label,kind,point_count,plan_json,created_utc)"
            " VALUES(?,?,?,?,?,?)", "register campaign plan")
            .text(plan.id).text(plan.label).text(plan.kind).integer(static_cast<long long>(plan.pointCount))
            .text(plan.planJson).text(plan.createdUtc.empty() ? now : plan.createdUtc).run();
        if (!registration.specHash.empty())
            Statement(database, "INSERT OR REPLACE INTO campaign_specs(spec_hash,campaign_id,created_utc) VALUES(?,?,?)",
                      "bind campaign spec").text(registration.specHash).text(plan.id).text(now).run();
        Statement chunk(database, "INSERT OR REPLACE INTO campaign_chunks(campaign_id,first_point,point_count,job_id,"
            "manifest_path,updated_utc) VALUES(?,?,?,?,'',?)", "record campaign chunk");
        for (const auto& item : registration.chunks) {
            insertJob(database, item.jobId, item.job);
            chunk.reset();
            chunk.text(plan.id).integer(static_cast<long long>(item.firstPoint))
                .integer(static_cast<long long>(item.pointCount)).text(item.jobId).text(now).run();
        }
        registered = true;
    });
    return registered;
}

std::size_t CampaignRegistry::addMissingChunks(const std::string& campaignId,
                                              const std::vector<CampaignChunkJob>& chunks) {
    auto* database = implementation_->database;
    std::size_t added = 0;
    immediateTransaction(database, [&] {
        Statement exists(database, "SELECT 1 FROM campaign_chunks WHERE campaign_id=? AND first_point=?",
                         "find campaign chunk");
        Statement record(database, "INSERT INTO campaign_chunks(campaign_id,first_point,point_count,job_id,"
            "manifest_path,updated_utc) VALUES(?,?,?,?,'',?)", "record campaign chunk");
        const auto now = timestamp();
        for (const auto& item : chunks) {
            exists.reset();
            exists.text(campaignId).integer(static_cast<long long>(item.firstPoint));
            if (exists.row()) continue;
            insertJob(database, item.jobId, item.job);
            record.reset();
            record.text(campaignId).integer(static_cast<long long>(item.firstPoint))
                .integer(static_cast<long long>(item.pointCount)).text(item.jobId).text(now).run();
            ++added;
        }
    });
    return added;
}

std::optional<std::string> CampaignRegistry::campaignForSpec(const std::string& specHash) const {
    Statement query(implementation_->database, "SELECT campaign_id FROM campaign_specs WHERE spec_hash=?",
                    "find campaign by spec");
    query.text(specHash);
    if (!query.row()) return std::nullopt;
    return column(query.get(), 0);
}

void CampaignRegistry::bindSpec(const std::string& specHash, const std::string& campaignId) {
    Statement(implementation_->database,
        "INSERT OR REPLACE INTO campaign_specs(spec_hash,campaign_id,created_utc) VALUES(?,?,?)", "bind campaign spec")
        .text(specHash).text(campaignId).text(timestamp()).run();
}

void CampaignRegistry::markDuplicate(const CampaignDuplicate& duplicate) {
    Statement(implementation_->database,
        "INSERT OR REPLACE INTO campaign_duplicates(campaign_id,kept_id,reason,recorded_utc) VALUES(?,?,?,?)",
        "record duplicate campaign")
        .text(duplicate.campaignId).text(duplicate.keptId).text(duplicate.reason)
        .text(duplicate.recordedUtc.empty() ? timestamp() : duplicate.recordedUtc).run();
}

std::vector<CampaignDuplicate> CampaignRegistry::duplicates() const {
    Statement query(implementation_->database,
        "SELECT campaign_id,kept_id,reason,recorded_utc FROM campaign_duplicates ORDER BY recorded_utc,campaign_id",
        "list duplicate campaigns");
    std::vector<CampaignDuplicate> result;
    while (query.row())
        result.push_back({column(query.get(), 0), column(query.get(), 1), column(query.get(), 2), column(query.get(), 3)});
    return result;
}

std::vector<CampaignChunkRecord> CampaignRegistry::chunks(const std::string& id) const {
    Statement query(implementation_->database,
        "SELECT campaign_id,first_point,point_count,job_id,manifest_path,updated_utc"
        " FROM campaign_chunks WHERE campaign_id=? ORDER BY first_point", "list campaign chunks");
    query.text(id);
    std::vector<CampaignChunkRecord> result;
    while (query.row())
        result.push_back({column(query.get(), 0),
            static_cast<std::size_t>(sqlite3_column_int64(query.get(), 1)),
            static_cast<std::size_t>(sqlite3_column_int64(query.get(), 2)),
            column(query.get(), 3), column(query.get(), 4), column(query.get(), 5)});
    return result;
}

}  // namespace dynsyslab::core
