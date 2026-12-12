// Remote leases in the job store (docs/architecture/REMOTE_WORKERS.md). A remote worker's job is
// claimed through JobStore::claimNext with process id 0 (so recoverOrphans never probes a process of
// another machine), then marked with the remote host. Its liveness is its heartbeat (updated_utc).
#include "JobStoreInternal.hpp"

#include <algorithm>

namespace dynsyslab::core {

using namespace jobstore;

namespace {
constexpr const char* kRemoteRunning =
    "WHERE status='running' AND process_id=0 AND worker LIKE 'remote:%'";
}

void JobStore::markRemoteLease(const std::string& id, const std::string& host) {
    Statement(implementation_->database,
        "UPDATE jobs SET host=?,updated_utc=? WHERE id=? AND status='running' AND process_id=0",
        "mark remote lease").text(host).text(timestamp()).text(id).run();
}

std::size_t JobStore::recoverRemoteLeases(double ageSeconds, std::size_t extraAttempts, const std::string& arrayId) {
    auto* database = implementation_->database;
    struct StaleLease {
        std::string id, worker, updatedUtc;
        long long attempts, retryLimit;
    };
    std::vector<StaleLease> stale;
    {
        Statement query(database, std::string("SELECT id,worker,updated_utc,attempts,retry_limit FROM jobs ") + kRemoteRunning
            + " AND (julianday('now')-julianday(updated_utc))*86400.0>?"
            + (arrayId.empty() ? "" : " AND array_id=?"), "query stale remote leases");
        query.real(std::max(0.0, ageSeconds));
        if (!arrayId.empty()) query.text(arrayId);
        while (query.row()) {
            auto* row = query.get();
            stale.push_back({column(row, 0), column(row, 1), column(row, 2),
                             sqlite3_column_int64(row, 3), sqlite3_column_int64(row, 4)});
        }
    }
    std::size_t recovered = 0;
    for (const auto& job : stale) {
        // The link or the remote machine went away: not the job's fault, so requeue it, but a job
        // whose remote workers keep vanishing fails after retry_limit + extraAttempts attempts.
        if (std::max(0LL, job.attempts - job.retryLimit) <= extraAttempts) {
            Statement(database,
                "UPDATE jobs SET status='queued',worker='',host='',process_id=0,progress=0,pause_requested=0,"
                "message=?,updated_utc=? WHERE id=? AND status='running' AND worker=? AND attempts=? AND updated_utc=?",
                "requeue stale remote lease")
                .text("requeued: remote worker " + job.worker + " silent for over "
                      + std::to_string(static_cast<long long>(ageSeconds)) + " s")
                .text(timestamp()).text(job.id).text(job.worker).integer(job.attempts).text(job.updatedUtc).run();
        } else {
            Statement(database,
                "UPDATE jobs SET status='failed',progress=0,message=?,updated_utc=?,pause_requested=0"
                " WHERE id=? AND status='running' AND worker=? AND attempts=? AND updated_utc=?",
                "fail stale remote lease")
                .text("remote worker lost on each of " + std::to_string(job.attempts) + " attempts")
                .text(timestamp()).text(job.id).text(job.worker).integer(job.attempts).text(job.updatedUtc).run();
        }
        recovered += sqlite3_changes(database) > 0 ? 1 : 0;
    }
    return recovered;
}

bool JobStore::releaseRemoteLease(const std::string& id, const std::string& worker,
                                  const std::string& message) {
    auto* database = implementation_->database;
    Statement(database,
        "UPDATE jobs SET status='queued',worker='',host='',process_id=0,progress=0,pause_requested=0,"
        "attempts=CASE WHEN attempts>0 THEN attempts-1 ELSE 0 END,message=?,updated_utc=?"
        " WHERE id=? AND status='running' AND worker=?", "release remote lease")
        .text(message).text(timestamp()).text(id).text(worker).run();
    return sqlite3_changes(database) > 0;
}

std::vector<JobRecord> JobStore::remoteLeases(const std::string& host) const {
    if (host.empty()) return select(implementation_->database, std::string(kRemoteRunning) + " ORDER BY rowid");
    return select(implementation_->database, std::string(kRemoteRunning) + " AND host=? ORDER BY rowid", {host});
}

}  // namespace dynsyslab::core
