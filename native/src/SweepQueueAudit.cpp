#include <dynsyslab/core/SweepQueueAudit.hpp>

#include "JobStoreInternal.hpp"

#include <chrono>
#include <map>
#include <memory>
#include <set>

namespace dynsyslab::core {
namespace {

using jobstore::Statement;
using jobstore::column;
constexpr long long largePoints = 10000, longSeconds = 1800;
using Clock = std::chrono::steady_clock;

struct Counts {
    double queued{}, running{}, covered{}, reused{}, needed{}, waits{};
    json::Value toJson() const {
        return json::Value::Object{{"queued_chunks", queued}, {"running_chunks", running},
            {"fully_reusable_queued_chunks", covered}, {"reusable_queued_memberships", reused},
            {"unpublished_queued_memberships", needed}, {"queued_chunks_sharing_inflight_work", waits}};
    }
};

struct ReadBudget {
    const std::function<bool()>& stop;
    Clock::time_point deadline;
    static int interrupted(void* input) {
        const auto& budget = *static_cast<const ReadBudget*>(input);
        return (budget.stop && budget.stop()) || Clock::now() > budget.deadline;
    }
};

void readSnapshot(sqlite3* raw, bool automatic, ReadBudget& budget, json::Value& report) {
    jobstore::execute(raw, "BEGIN");
    {
        Statement schema(raw, "SELECT count(*) FROM sqlite_master WHERE type='table' AND name IN "
            "('campaign_plans','campaign_chunks','jobs','sweep_members','sweep_points')", "read sweep queue audit schema");
        if (!schema.row() || sqlite3_column_int(schema.get(), 0) != 5) return;
    }
    if (automatic) {
        Statement active(raw, "SELECT coalesce(sum(p.point_count),0),"
            "max(strftime('%s','now')-strftime('%s',p.created_utc)) FROM campaign_plans p "
            "WHERE p.kind='bifurcation_sweep' AND EXISTS (SELECT 1 FROM jobs j "
            "WHERE j.array_id='array-'||p.id AND j.status IN ('queued','running'))",
            "find large or long-running sweeps");
        if (!active.row() || (sqlite3_column_int64(active.get(), 0) < largePoints
            && sqlite3_column_int64(active.get(), 1) < longSeconds)) {
            report.at("state") = "ineligible";
            return;
        }
    }
    Statement chunks(raw, "SELECT c.campaign_id,c.first_point,c.point_count,j.status FROM campaign_chunks c "
        "CROSS JOIN jobs j ON j.id=c.job_id WHERE j.status IN ('queued','running') "
        "AND EXISTS (SELECT 1 FROM campaign_plans p WHERE p.id=c.campaign_id AND p.kind='bifurcation_sweep') "
        "ORDER BY j.status DESC", "read pending sweep chunks");
    Statement members(raw, "SELECT m.orbit_key,p.orbit_key IS NOT NULL,m.point FROM sweep_members m "
        "LEFT JOIN sweep_points p ON p.orbit_key=m.orbit_key "
        "WHERE m.sweep_id=? AND m.point>=? AND m.point<? ORDER BY m.point", "read chunk audit memberships");
    std::map<std::string, Counts> perSweep;
    std::map<std::string, unsigned> runningKeys;
    std::map<std::string, unsigned> pendingKeys;
    Counts totals;
    while (chunks.row()) {
        if (ReadBudget::interrupted(&budget)) {
            report.at("state") = "interrupted";
            return;
        }
        const auto id = column(chunks.get(), 0);
        const auto first = sqlite3_column_int64(chunks.get(), 1);
        const auto count = sqlite3_column_int64(chunks.get(), 2);
        const bool running = column(chunks.get(), 3) == "running";
        auto& sweep = perSweep[id];
        std::set<std::string> unpublished;
        double known = 0, missing = 0;
        long long points = 0, previousPoint = -1;
        members.reset();
        members.text(id).integer(first).integer(first + count);
        while (members.row()) {
            const auto point = sqlite3_column_int64(members.get(), 2);
            if (point != previousPoint) { ++points; previousPoint = point; }
            if (sqlite3_column_int(members.get(), 1)) ++known;
            else { ++missing; unpublished.insert(column(members.get(), 0)); }
        }
        if (running) {
            ++totals.running; ++sweep.running;
            for (const auto& key : unpublished) ++runningKeys[key];
        } else {
            ++totals.queued; ++sweep.queued;
            totals.reused += known; sweep.reused += known;
            totals.needed += missing; sweep.needed += missing;
            if (points == count && known && !missing) { ++totals.covered; ++sweep.covered; }
            bool waits = false;
            for (const auto& key : unpublished) {
                ++pendingKeys[key];
                waits = waits || runningKeys.count(key);
            }
            if (waits) { ++totals.waits; ++sweep.waits; }
        }
    }
    double shared = 0, concurrent = 0;
    for (const auto& [key, count] : pendingKeys) if (count > 1 || runningKeys.count(key)) ++shared;
    for (const auto& [key, count] : runningKeys) if (count > 1) ++concurrent;
    json::Value::Object campaigns;
    for (const auto& [id, counts] : perSweep) campaigns[id] = counts.toJson();
    report.at("available") = true;
    report.at("state") = "completed";
    report.at("totals") = totals.toJson();
    report.at("campaigns") = std::move(campaigns);
    report.at("unpublished_orbit_keys_shared_with_queued_chunks") = shared;
    report.at("unpublished_orbit_keys_in_multiple_running_chunks") = concurrent;
    report.at("overlap_actions") = json::Value::Object{
        {"published", "reuse"}, {"in_flight", "hold_overlapping_chunk"}, {"distinct", "compute"}};
}

}  // namespace

json::Value auditSweepQueue(const std::filesystem::path& database, bool automatic,
                           const std::function<bool()>& stop) {
    json::Value report = json::Value::Object{
        {"schema", "dynsyslab.sweep-queue-overlap/v1"}, {"generated_utc", jobstore::timestamp()},
        {"scope", "scheduler_index"}, {"automatic", automatic}, {"available", false}, {"state", "unavailable"}};
    if (!std::filesystem::is_regular_file(database)) return report;
    sqlite3* raw{};
    ReadBudget budget{stop, automatic ? Clock::now() + std::chrono::seconds(75) : Clock::time_point::max()};
    const int opened = sqlite3_open_v2(database.u8string().c_str(), &raw, SQLITE_OPEN_READONLY | SQLITE_OPEN_NOMUTEX, nullptr);
    const std::unique_ptr<sqlite3, decltype(&sqlite3_close)> db(raw, sqlite3_close);
    jobstore::check(opened, raw, "open sweep queue audit");
    sqlite3_busy_timeout(raw, 250);
    sqlite3_progress_handler(raw, 4096, ReadBudget::interrupted, &budget);
    if (ReadBudget::interrupted(&budget)) {
        report.at("state") = "interrupted";
        return report;
    }
    try {
        readSnapshot(raw, automatic, budget, report);
    } catch (const std::exception& error) {
        switch (sqlite3_errcode(raw)) {
        case SQLITE_INTERRUPT: report.at("state") = "interrupted"; break;
        case SQLITE_BUSY:
        case SQLITE_LOCKED: report.at("state") = "busy"; break;
        default: throw;
        }
        report.at("detail") = error.what();
    }
    return report;
}

}  // namespace dynsyslab::core
