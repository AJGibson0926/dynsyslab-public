// Remote-worker control without a network round trip: coordinator and worker status files, stop
// requests, the hosts seen and their policy (Remote.hpp). These read and write files under the
// archive root (job_manager/remote/) or the worker's scratch folder, so they work whether or not the
// coordinator or the worker is running.
#include <dynsyslab/workflow/Remote.hpp>

#include "RemoteSupport.hpp"

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Text.hpp>

#include <stdexcept>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;

namespace {

fs::path database(const fs::path& root) { return root / L"job_manager" / L"state.sqlite"; }

// A status file's process is running: on this machine, alive; written within `freshSeconds`.
bool processRunning(const json::Value& status, double freshSeconds) {
    if (status.isNull() || status.at("state").string() != "running") return false;
    if (status.at("host").string() == core::currentHost())
        return core::processAlive(static_cast<std::uint64_t>(status.at("process_id").number()));
    const double age = secondsSinceUtc(status.at("updated_utc").string());
    return age >= 0 && age <= freshSeconds;
}

json::Value leaseJson(const core::JobRecord& job) {
    return json::Value::Object{{"job_id", job.id}, {"label", job.label}, {"host", job.host}, {"worker", job.worker},
        {"progress", job.progress}, {"message", job.message}, {"attempt", static_cast<double>(job.attempts)},
        {"heartbeat_utc", job.updatedUtc}, {"heartbeat_age_seconds", secondsSinceUtc(job.updatedUtc)},
        {"alive", secondsSinceUtc(job.updatedUtc) <= kRemoteLeaseSeconds}};
}

json::Value::Array leases(const fs::path& root, const std::string& host = {}) {
    json::Value::Array result;
    if (!fs::exists(database(root))) return result;
    core::JobStore store(database(root));
    for (const auto& job : store.remoteLeases(host)) result.push_back(leaseJson(job));
    return result;
}

}  // namespace

json::Value remoteCoordinatorStatus(const fs::path& archiveRoot) {
    auto status = readJsonFile(coordinatorStatusPath(archiveRoot));
    if (status.isNull())
        status = json::Value::Object{{"schema", "dynsyslab.remote-coordinator/v1"}, {"state", "never_started"}};
    const bool running = processRunning(status, 30.0);
    status.at("running") = running;
    if (!running && status.at("state").string() == "running") status.at("state") = "exited";
    status.at("leases") = json::Value(leases(archiveRoot));
    status.at("stop_requested") = fs::exists(coordinatorStopPath(archiveRoot));
    return status;
}

json::Value requestRemoteCoordinatorStop(const fs::path& archiveRoot) {
    const auto status = remoteCoordinatorStatus(archiveRoot);
    if (status.at("running").boolean())
        writeJsonAtomic(coordinatorStopPath(archiveRoot), json::Value::Object{{"requested_utc", utcNow()}});
    return json::Value::Object{{"schema", "dynsyslab.remote-coordinator-stop/v1"},
        {"was_running", status.at("running")}, {"stop_requested", status.at("running")},
        {"process_id", status.at("process_id")},
        {"note", status.at("running").boolean() ? "the coordinator exits within a few seconds; remote leases it held are"
                                                  " requeued after 120 s without heartbeats, or sooner by its next start"
                                                : "no coordinator is running for this archive root"}};
}

json::Value remoteHosts(const fs::path& archiveRoot) {
    const auto seen = readJsonFile(hostsPath(archiveRoot)).at("hosts");
    const auto policy = readJsonFile(hostPolicyPath(archiveRoot)).at("hosts");
    json::Value::Object hosts;
    for (const auto& [name, entry] : seen.object()) hosts[name] = entry;
    for (const auto& [name, entry] : policy.object()) hosts[name].at("policy") = entry.at("policy");
    for (const auto& lease : leases(archiveRoot)) hosts[lease.at("host").string()].at("leases").array().push_back(lease);
    for (auto& [name, entry] : hosts) {
        if (entry.at("policy").isNull()) entry.at("policy") = "active";
        if (entry.at("leases").isNull()) entry.at("leases") = json::Value::Array{};
        const double age = entry.at("last_seen_age_seconds").number(-1);
        const double seenAge = secondsSinceUtc(entry.at("last_seen_utc").string());
        entry.at("last_seen_age_seconds") = seenAge >= 0 ? seenAge : age;
        entry.at("connected") = seenAge >= 0 && seenAge <= kRemoteLeaseSeconds;
    }
    return json::Value::Object{{"schema", "dynsyslab.remote-hosts/v1"}, {"archive_root", archiveRoot.generic_u8string()},
        {"coordinator_running", remoteCoordinatorStatus(archiveRoot).at("running")}, {"hosts", json::Value(std::move(hosts))}};
}

json::Value setRemoteHostPolicy(const fs::path& archiveRoot, const std::string& host, const std::string& policy) {
    if (host.empty()) throw std::invalid_argument("name a host");
    if (policy != "active" && policy != "drain" && policy != "revoked")
        throw std::invalid_argument("host policy must be active, drain or revoked");
    auto file = readJsonFile(hostPolicyPath(archiveRoot));
    file.at("schema") = "dynsyslab.remote-host-policy/v1";
    file.at("hosts").at(host) = json::Value::Object{{"policy", policy}, {"updated_utc", utcNow()}};
    writeJsonAtomic(hostPolicyPath(archiveRoot), file);
    double released = 0;
    if (policy == "revoked" && fs::exists(database(archiveRoot))) {
        core::JobStore store(database(archiveRoot));
        for (const auto& job : store.remoteLeases(host))
            released += store.releaseRemoteLease(job.id, job.worker, "host " + host + " revoked") ? 1 : 0;
    }
    return json::Value::Object{{"schema", "dynsyslab.remote-host-policy/v1"}, {"host", host}, {"policy", policy},
        {"requeued_leases", released},
        {"meaning", policy == "drain" ? "no new leases; running leases finish and publish"
                  : policy == "revoked" ? "every request from the host is refused; its leases were requeued"
                                        : "the host may lease jobs"}};
}

json::Value remoteWorkerStatus(const fs::path& scratch) {
    auto status = readJsonFile(workerStatusPath(scratch));
    if (status.isNull())
        status = json::Value::Object{{"schema", "dynsyslab.remote-worker/v1"}, {"state", "never_started"}};
    const bool running = processRunning(status, 60.0);
    status.at("running") = running;
    if (!running && status.at("state").string() == "running") status.at("state") = "exited";
    status.at("stop_requested") = readJsonFile(workerStopPath(scratch)).at("mode");
    return status;
}

json::Value requestRemoteWorkerStop(const fs::path& scratch, bool now) {
    const auto status = remoteWorkerStatus(scratch);
    if (status.at("running").boolean())
        writeJsonAtomic(workerStopPath(scratch), json::Value::Object{{"mode", now ? "now" : "drain"}, {"requested_utc", utcNow()}});
    return json::Value::Object{{"schema", "dynsyslab.remote-worker-stop/v1"}, {"was_running", status.at("running")},
        {"mode", now ? "now" : "drain"},
        {"note", !status.at("running").boolean() ? "no worker is running with this scratch folder"
                 : now ? "running leases are given back to the queue and the worker exits"
                       : "the worker takes no new leases and exits when its running leases are published"}};
}

}  // namespace dynsyslab::workflow
