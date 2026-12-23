// Remote-worker coordinator (Remote.hpp, docs/architecture/REMOTE_WORKERS.md): an HTTP endpoint on the
// machine that owns the archive root. Leases go through JobStore::claimNext (the local claim rules);
// results go through the local publication path (RemoteLease.hpp). Every request carries the token.
#include <dynsyslab/workflow/Remote.hpp>

#include "CampaignDesign.hpp"
#include "QueuePlanRef.hpp"
#include "RemoteHttp.hpp"
#include "RemoteJobStore.hpp"
#include "RemoteLease.hpp"
#include "RemoteSupport.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepQueueAudit.hpp>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <map>
#include <mutex>
#include <optional>
#include <cstdlib>
#include <set>
#include <thread>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;
using core::JobStatus;

namespace {

HttpResponse reply(int status, json::Value body) {
    if (body.at("schema").isNull()) body.at("schema") = "dynsyslab.remote/v1";
    return {status, {}, json::dump(body), {}};
}

HttpResponse refuse(int status, const std::string& error, const std::string& remedy = {}) {
    json::Value::Object body{{"error", error}};
    if (!remedy.empty()) body["remedy"] = remedy;
    return reply(status, json::Value(std::move(body)));
}

struct Lease {
    std::string host, worker;
    std::size_t attempt{};
    std::set<std::string> files;
    std::string leasedUtc;
    LeaseHeartbeat heartbeat;
};

struct HostEntry {
    json::Value build, machine;
    std::string address, firstSeenUtc, lastSeenUtc;
    double workers{}, leased{}, completed{}, failed{};
};

}  // namespace

struct RemoteCoordinator::Implementation {
    RemoteCoordinatorOptions options;
    std::string token;
    RemoteBuild build;
    fs::path database;
    std::string startedUtc{utcNow()};
    std::unique_ptr<HttpServer> server;
    SweepJobFilter filter;
    RemoteJobService jobs;                 // generic jobs: /v1/gjob/ (RemoteJobStore.hpp)
    std::mutex lock;                       // leases and hosts
    std::mutex bundleLock;
    std::mutex publishLock;                // one publication at a time
    std::mutex admissionLock;              // prevent concurrent idle polling from crowding heartbeat writes
    std::map<std::string, Lease> leases;   // by job id
    std::map<std::string, HostEntry> hosts;
    LeaseDigests digests;
    json::Value bundle;                    // {path, sha256, size, build} once built
    double published{}, publishedBytes{}, reusedPublished{}, refused{};
    std::thread steward, summaries;
    std::unique_ptr<SweepQueueAuditMonitor> overlapAudit;
    std::mutex stewardLock;
    std::condition_variable stewardWake;
    bool stopping{};

    explicit Implementation(RemoteCoordinatorOptions value)
        : options(std::move(value)), token(readRemoteToken(options.tokenFile)),
          build(localRemoteBuild(options.binDir)), database(options.archiveRoot / L"job_manager" / L"state.sqlite"),
          filter(options.archiveRoot),
          jobs({remoteFolder(options.archiveRoot), token, build.digest, options.genericJobSlots, options.leaseSeconds, 3,
                [root = options.archiveRoot](const std::string& host) { return hostPolicy(root, host); }}) {}

    void seen(const std::string& host, const HttpRequest& request, const json::Value& body = {}) {
        std::lock_guard<std::mutex> guard(lock);
        auto& entry = hosts[host];
        if (entry.firstSeenUtc.empty()) entry.firstSeenUtc = utcNow();
        entry.lastSeenUtc = utcNow();
        entry.address = request.peer;
        if (!body.at("machine").isNull()) entry.machine = body.at("machine");
        if (!body.at("build").isNull()) entry.build = body.at("build");
        if (!body.at("workers").isNull()) entry.workers = body.at("workers").number();
    }

    // The job when it is still leased to this worker at this attempt.
    std::optional<core::JobRecord> activeLease(core::JobStore& store, const std::string& id,
                                               const std::string& worker, std::size_t attempt) {
        auto job = store.find(id);
        if (!job || job->status != JobStatus::running || job->worker != worker || job->attempts != attempt)
            return std::nullopt;
        return job;
    }

    HttpResponse hello(const HttpRequest& request, const json::Value& body) {
        const auto host = body.at("host").string();
        if (host.empty()) return refuse(400, "hello names no host");
        seen(host, request, body);
        if (static_cast<int>(body.at("protocol").number(-1)) != kRemoteProtocolVersion)
            return refuse(409, "protocol " + std::to_string(static_cast<int>(body.at("protocol").number(-1)))
                + " is not the coordinator's " + std::to_string(kRemoteProtocolVersion), "rerun the bootstrap on the worker machine");
        if (const auto mismatch = remoteBuildMismatch(build, RemoteBuild::fromJson(body.at("build"))); !mismatch.empty()) {
            auto response = refuse(409, "build mismatch: " + mismatch,
                "rerun the bootstrap on the worker machine to install the coordinator's build");
            return response;
        }
        return reply(200, json::Value::Object{{"protocol", static_cast<double>(kRemoteProtocolVersion)},
            {"coordinator", json::Value::Object{{"host", core::currentHost()}, {"build", build.toJson()}}},
            {"heartbeat_seconds", options.heartbeatSeconds}, {"lease_seconds", options.leaseSeconds},
            {"policy", hostPolicy(options.archiveRoot, host)}});
    }

    HttpResponse lease(const HttpRequest& request, const json::Value& body) {
        const auto host = body.at("host").string();
        const auto slot = static_cast<std::size_t>(body.at("slot").number(0));
        seen(host, request);
        if (body.at("build_digest").string() != build.digest)
            return refuse(409, "build mismatch", "rerun the bootstrap on the worker machine");
        if (hostPolicy(options.archiveRoot, host) != "active")
            return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "host is drained"}});
        const auto worker = remoteWorkerName(host, slot);
        std::unique_lock<std::mutex> admitting(admissionLock, std::try_to_lock);
        if (!admitting.owns_lock())
            return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "another slot is requesting work"}});
        core::JobStore store(database);
        core::AdmissionPolicy policy;
        policy.accept = [this](const core::JobRecord& job) { return filter(job); };
        auto claimed = store.claimNext(worker, policy, 0);
        if (!claimed) return reply(200, json::Value::Object{{"job", json::Value()}});
        store.markRemoteLease(claimed->id, host);
        admitting.unlock();
        LeaseInputs inputs;
        json::Value manifest;
        try {
            claimed->manifestJson = detail::expandedManifest(database, claimed->manifestJson);  // the full job
            manifest = json::parse(claimed->manifestJson);
            // Index queries and hashing must never hold the lock needed by heartbeats.
            inputs = sweepLeaseInputs(manifest, options.archiveRoot, digests);
        } catch (const std::exception& error) {
            (void)store.fail(claimed->id, std::string("remote lease inputs: ") + error.what());
            return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "lease inputs failed"}});
        }
        if (inputs.fullyCovered) {
            std::lock_guard<std::mutex> publishing(publishLock);
            const auto current = activeLease(store, claimed->id, worker, claimed->attempts);
            if (!current) return reply(200, json::Value::Object{{"job", json::Value()}});
            if (current->pauseRequested) {
                store.acknowledgePause(claimed->id, "paused before publishing archived sweep orbits");
                return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "paused"}});
            }
            try {
                const PublishRequest reuse{*claimed, false, {}, {},
                    json::Value::Object{{"schema", "dynsyslab.remote-result/v1"}, {"source", "coordinator_reuse"},
                        {"coordinator", core::currentHost()}, {"received_utc", utcNow()}}};
                (void)publishRemoteChunk(options.archiveRoot, reuse);
                std::lock_guard<std::mutex> guard(lock);
                ++published;
                ++reusedPublished;
                return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "reused archived orbits"}});
            } catch (const std::exception& error) {
                (void)store.fail(claimed->id, std::string("publishing reused sweep orbits: ") + error.what());
                return reply(200, json::Value::Object{{"job", json::Value()}, {"reason", "reused publication failed"}});
            }
        }
        // Heartbeats only need the chunk coordinates, never the full campaign design.
        const auto [first, count] = detail::campaignPointRange(manifest);
        const LeaseHeartbeat pulse{manifest.at("campaign").at("id").string(), first, count};
        Lease entry{host, worker, claimed->attempts, {}, utcNow(), pulse};
        for (const auto& file : inputs.files) entry.files.insert(file.at("path").string());
        {
            std::lock_guard<std::mutex> guard(lock);
            leases[claimed->id] = std::move(entry);
            hosts[host].leased += 1;
        }
        writeRemoteHeartbeat(options.archiveRoot, pulse, host, 0.0, 0.0);
        // The periodic summary writer handles status independently of the lease reply.
        if (options.stewardSeconds <= 0.0) {
            try { (void)refreshSweepStatus(options.archiveRoot, manifest.at("campaign").at("id").string(), true); }
            catch (const std::exception&) {}
        }
        return reply(200, json::Value::Object{{"job", json::Value::Object{{"id", claimed->id},
                {"attempt", static_cast<double>(claimed->attempts)}, {"worker", worker}, {"label", claimed->label},
                {"manifest", claimed->manifestJson}}},
            {"records", json::Value(std::move(inputs.records))}, {"files", json::Value(std::move(inputs.files))},
            {"heartbeat_seconds", options.heartbeatSeconds}});
    }

    HttpResponse file(const json::Value& body) {
        const auto id = body.at("job_id").string(), path = body.at("path").string();
        {
            std::lock_guard<std::mutex> guard(lock);
            const auto found = leases.find(id);
            if (found == leases.end() || found->second.worker != body.at("worker").string()
                || !found->second.files.count(path))
                return refuse(403, "file is not an input of this lease");
        }
        const auto asset = options.archiveRoot / fs::u8path(path);
        std::error_code error;
        if (!fs::is_regular_file(asset, error)) {
            if (auto packed = core::readPackedSweepChunk(asset)) {
                std::string bytes(packed->begin(), packed->end());
                return {200, {{"content-type", "application/octet-stream"},
                    {"x-dynsyslab-sha256", core::sha256Text(bytes)}}, std::move(bytes), {}};
            }
            return refuse(404, "lease input is unavailable");
        }
        HttpResponse response{200, {{"content-type", "application/octet-stream"}}, {}, asset};
        response.headers["x-dynsyslab-sha256"] = digests.get(options.archiveRoot, path);
        return response;
    }

    HttpResponse heartbeat(const HttpRequest& request, const json::Value& body) {
        const auto id = body.at("job_id").string(), worker = body.at("worker").string();
        const auto host = remoteWorkerHost(worker);
        seen(host, request);
        core::JobStore store(database);
        const auto job = activeLease(store, id, worker, static_cast<std::size_t>(body.at("attempt").number()));
        if (!job) return reply(200, json::Value::Object{{"continue", false}, {"reason", "the lease is no longer this worker's"}});
        if (job->pauseRequested) {
            store.acknowledgePause(id, "paused at a safe boundary (remote worker " + worker + ")");
            return reply(200, json::Value::Object{{"continue", false}, {"reason", "paused"}});
        }
        store.updateProgress(id, body.at("fraction").number(), body.at("message").string("remote worker " + worker));
        try {
            LeaseHeartbeat pulse;
            {
                std::lock_guard<std::mutex> guard(lock);
                const auto found = leases.find(id);
                if (found != leases.end() && found->second.attempt == job->attempts)
                    pulse = found->second.heartbeat;
            }
            if (pulse.campaign.empty()) return reply(200, json::Value::Object{{"continue", true}});
            writeRemoteHeartbeat(options.archiveRoot, pulse, host, body.at("points_done").number(),
                                 body.at("current_fraction").number());
            // The steward refreshes the full sweep status. A heartbeat must not wait on
            // archive enumeration or contend with other refreshes before acknowledging the lease.
            if (options.stewardSeconds <= 0)
                (void)refreshSweepStatus(options.archiveRoot, pulse.campaign);
        } catch (const std::exception&) { /* status refresh is best effort */ }
        return reply(200, json::Value::Object{{"continue", true}});
    }

    HttpResponse result(const HttpRequest& request) {
        const auto id = request.header("x-dynsyslab-job"), worker = request.header("x-dynsyslab-worker");
        const auto host = remoteWorkerHost(worker);
        seen(host, request);
        const bool hasArchive = request.header("x-dynsyslab-archive") == "1";
        const auto sha = request.header("x-dynsyslab-sha256");
        if (hasArchive && core::sha256Text(request.body) != sha)
            return refuse(422, "digest mismatch: the upload was damaged; send it again");
        std::lock_guard<std::mutex> publishing(publishLock);
        core::JobStore store(database);
        auto job = activeLease(store, id, worker, static_cast<std::size_t>(std::atoll(request.header("x-dynsyslab-attempt").c_str())));
        if (!job) return refuse(409, "the lease is no longer this worker's");
        job->manifestJson = detail::expandedManifest(database, job->manifestJson);
        store.updateProgress(id, 1.0, "publishing the remote result");
        json::Value machine;
        { std::lock_guard<std::mutex> guard(lock); machine = hosts[host].machine; }
        PublishRequest publish{*job, hasArchive, hasArchive ? request.body : std::string{}, sha,
            json::Value::Object{{"schema", "dynsyslab.remote-result/v1"}, {"host", host}, {"worker", worker},
                {"machine", machine}, {"address", request.peer}, {"archive_sha256", hasArchive ? sha : std::string{}},
                {"archive_bytes", static_cast<double>(request.body.size())},
                {"compute_seconds", std::atof(request.header("x-dynsyslab-seconds").c_str())},
                {"coordinator", core::currentHost()}, {"build", build.toJson()}, {"received_utc", utcNow()}}};
        try {
            auto summary = publishRemoteChunk(options.archiveRoot, publish);
            std::lock_guard<std::mutex> guard(lock);
            leases.erase(id);
            hosts[host].completed += 1;
            published += 1;
            publishedBytes += static_cast<double>(request.body.size());
            return reply(200, json::Value::Object{{"ok", true}, {"result", std::move(summary)}});
        } catch (const std::exception& error) {
            const bool requeued = store.fail(id, std::string("remote result from ") + host + ": " + error.what());
            std::lock_guard<std::mutex> guard(lock);
            leases.erase(id);
            hosts[host].failed += 1;
            return reply(422, json::Value::Object{{"error", error.what()}, {"requeued", requeued}});
        }
    }

    HttpResponse fail(const HttpRequest& request, const json::Value& body) {
        const auto id = body.at("job_id").string(), worker = body.at("worker").string();
        const auto host = remoteWorkerHost(worker);
        seen(host, request);
        core::JobStore store(database);
        if (!activeLease(store, id, worker, static_cast<std::size_t>(body.at("attempt").number())))
            return reply(200, json::Value::Object{{"ok", false}, {"reason", "the lease is no longer this worker's"}});
        bool requeued = true;
        if (body.at("release").boolean()) (void)store.releaseRemoteLease(id, worker, "given back by remote worker " + worker
                                                                     + ": " + body.at("error").string("stopped"));
        else requeued = store.fail(id, "remote worker " + worker + ": " + body.at("error").string("failed"));
        std::lock_guard<std::mutex> guard(lock);
        leases.erase(id);
        hosts[host].failed += body.at("release").boolean() ? 0 : 1;
        return reply(200, json::Value::Object{{"ok", true}, {"requeued", requeued}});
    }

    json::Value bundleInfo() {
        std::lock_guard<std::mutex> guard(bundleLock);
        const auto binDir = options.binDir.empty() ? executableDirectory() : options.binDir;
        const auto path = remoteFolder(options.archiveRoot) / L"bundle" / core::wide("dynsyslab-" + build.digest.substr(0, 16) + ".zip");
        if (bundle.isNull() || !fs::exists(path)) {
            if (!fs::exists(path)) (void)createRemoteBundle(binDir, path);
            bundle = json::Value::Object{{"path", path.generic_u8string()}, {"sha256", core::sha256File(path)},
                {"size", static_cast<double>(fs::file_size(path))}, {"build", build.toJson()}};
        }
        return bundle;
    }

    HttpResponse handle(const HttpRequest& request) {
        if (!remoteTokenMatches(token, request.header(kRemoteTokenHeader))) {
            { std::lock_guard<std::mutex> guard(lock); refused += 1; }
            return refuse(401, "token refused", "use the same token file on both machines");
        }
        const auto& target = request.target;
        if (target.rfind("/v1/gjob/", 0) == 0) return jobs.handle(request);
        if (request.method == "GET" && target == "/v1/bundle/info") return reply(200, bundleInfo());
        if (request.method == "GET" && target == "/v1/bundle") {
            const auto info = bundleInfo();
            return {200, {{"content-type", "application/zip"}, {"x-dynsyslab-sha256", info.at("sha256").string()}}, {},
                    fs::u8path(info.at("path").string())};
        }
        if (request.method == "GET" && target == "/v1/status") return reply(200, statusJson());
        if (request.method != "POST") return refuse(404, "no such endpoint");
        if (target == "/v1/result") {
            if (hostPolicy(options.archiveRoot, remoteWorkerHost(request.header("x-dynsyslab-worker"))) == "revoked")
                return refuse(403, "host revoked");
            return result(request);
        }
        json::Value body;
        try { body = json::parse(request.body); } catch (const std::exception&) { return refuse(400, "body is not JSON"); }
        const auto host = body.at("host").string(remoteWorkerHost(body.at("worker").string()));
        if (hostPolicy(options.archiveRoot, host) == "revoked")
            return refuse(403, "host " + host + " is revoked", "queue host allow " + host + " on the coordinator");
        if (target == "/v1/hello") return hello(request, body);
        if (target == "/v1/lease") return lease(request, body);
        if (target == "/v1/file") return file(body);
        if (target == "/v1/heartbeat") return heartbeat(request, body);
        if (target == "/v1/fail") return fail(request, body);
        return refuse(404, "no such endpoint");
    }

    json::Value statusJson() {
        json::Value::Array leaseList;
        try {
            core::JobStore store(database);
            for (const auto& job : store.remoteLeases())
                leaseList.emplace_back(json::Value::Object{{"job_id", job.id}, {"label", job.label}, {"host", job.host},
                    {"worker", job.worker}, {"progress", job.progress}, {"attempt", static_cast<double>(job.attempts)},
                    {"heartbeat_utc", job.updatedUtc}, {"heartbeat_age_seconds", secondsSinceUtc(job.updatedUtc)}});
        } catch (const std::exception&) {}
        std::lock_guard<std::mutex> guard(lock);
        json::Value::Object hostList;
        for (const auto& [name, entry] : hosts)
            hostList[name] = json::Value::Object{{"address", entry.address}, {"first_seen_utc", entry.firstSeenUtc},
                {"last_seen_utc", entry.lastSeenUtc}, {"last_seen_age_seconds", secondsSinceUtc(entry.lastSeenUtc)},
                {"machine", entry.machine}, {"build", entry.build}, {"workers", entry.workers},
                {"leased", entry.leased}, {"completed", entry.completed}, {"failed", entry.failed}};
        return json::Value::Object{{"schema", "dynsyslab.remote-coordinator/v1"}, {"state", "running"},
            {"process_id", static_cast<double>(core::currentProcessId())}, {"host", core::currentHost()},
            {"listen", options.listen}, {"port", static_cast<double>(server ? server->port() : 0)},
            {"archive_root", options.archiveRoot.generic_u8string()}, {"started_utc", startedUtc},
            {"updated_utc", utcNow()}, {"build", build.toJson()}, {"hosts", json::Value(std::move(hostList))},
            {"leases", json::Value(std::move(leaseList))}, {"generic_jobs", jobs.summary()},
            {"counters", json::Value::Object{{"published", published}, {"published_bytes", publishedBytes},
                                             {"reused_published", reusedPublished},
                                             {"refused_requests", refused}}}};
    }

    std::size_t stewardPass() {
        std::size_t recovered = 0;
        try {
            core::JobStore store(database);
            recovered = store.recoverRemoteLeases(options.leaseSeconds) + jobs.steward();
            if (options.stewardHook) options.stewardHook();
        } catch (const std::exception&) { /* the next pass retries */ }
        if (options.statusFile) {
            try {
                auto status = statusJson();
                writeJsonAtomic(hostsPath(options.archiveRoot), json::Value::Object{
                    {"schema", "dynsyslab.remote-hosts-seen/v1"}, {"updated_utc", utcNow()}, {"hosts", status.at("hosts")}});
                writeJsonAtomic(coordinatorStatusPath(options.archiveRoot), status);
            } catch (const std::exception&) {}
        }
        return recovered;
    }

    void refreshSummaries() {
        try { (void)refreshActiveSweeps(options.archiveRoot); }
        catch (const std::exception&) {} // An unreadable sweep must not stop lease recovery.
    }

    std::thread periodic(std::function<void()> run) {
        return std::thread([this, run = std::move(run)] {
            std::unique_lock<std::mutex> guard(stewardLock);
            while (!stewardWake.wait_for(guard, std::chrono::duration<double>(options.stewardSeconds),
                                         [&] { return stopping; })) {
                guard.unlock();
                run();
                guard.lock();
            }
        });
    }
};

RemoteCoordinator::RemoteCoordinator(RemoteCoordinatorOptions options)
    : implementation_(std::make_unique<Implementation>(std::move(options))) {
    auto& self = *implementation_;
    const auto previous = readJsonFile(coordinatorStatusPath(self.options.archiveRoot));
    if (previous.at("state").string() == "running" && previous.at("host").string() == core::currentHost()
        && core::processAlive(static_cast<std::uint64_t>(previous.at("process_id").number()))
        && static_cast<std::uint64_t>(previous.at("process_id").number()) != core::currentProcessId())
        throw std::runtime_error("a coordinator (process " + std::to_string(static_cast<long long>(
            previous.at("process_id").number())) + ") already serves this archive root");
    std::error_code ignored;
    fs::remove(coordinatorStopPath(self.options.archiveRoot), ignored);
    fs::create_directories(remoteFolder(self.options.archiveRoot));
    self.server = std::make_unique<HttpServer>(parseEndpoint(self.options.listen, kRemoteDefaultPort),
        [this](const HttpRequest& request) { return implementation_->handle(request); });
    (void)self.stewardPass();
    if (self.options.stewardSeconds > 0.0) {
        try {
            self.steward = self.periodic([&self] { (void)self.stewardPass(); });
            // A large sweep summary must not delay lease expiry or coordinator status.
            self.summaries = self.periodic([&self] { self.refreshSummaries(); });
            self.overlapAudit = std::make_unique<SweepQueueAuditMonitor>(self.options.archiveRoot);
        } catch (...) {
            stop();
            throw;
        }
    }
}

RemoteCoordinator::~RemoteCoordinator() { stop(); }

std::uint16_t RemoteCoordinator::port() const { return implementation_->server->port(); }
std::size_t RemoteCoordinator::steward() {
    const auto recovered = implementation_->stewardPass();
    if (implementation_->options.stewardSeconds <= 0.0) implementation_->refreshSummaries();
    return recovered;
}
json::Value RemoteCoordinator::status() const { return implementation_->statusJson(); }
bool RemoteCoordinator::stopRequested() const { return fs::exists(coordinatorStopPath(implementation_->options.archiveRoot)); }

void RemoteCoordinator::stop() {
    auto& self = *implementation_;
    {
        std::lock_guard<std::mutex> guard(self.stewardLock);
        if (self.stopping) return;
        self.stopping = true;
    }
    self.stewardWake.notify_all();
    if (self.overlapAudit) self.overlapAudit->stop();
    if (self.steward.joinable()) self.steward.join();
    if (self.summaries.joinable()) self.summaries.join();
    if (self.server) self.server->stop();
    if (self.options.statusFile) {
        try {
            auto status = self.statusJson();
            status.at("state") = "stopped";
            writeJsonAtomic(coordinatorStatusPath(self.options.archiveRoot), status);
        } catch (const std::exception&) {}
    }
    std::error_code ignored;
    fs::remove(coordinatorStopPath(self.options.archiveRoot), ignored);
}

json::Value runRemoteCoordinator(const RemoteCoordinatorOptions& options, core::CancellationProbe stop) {
    RemoteCoordinator coordinator(options);
    while (!(stop && stop()) && !coordinator.stopRequested())
        std::this_thread::sleep_for(std::chrono::milliseconds(500));
    auto status = coordinator.status();
    coordinator.stop();
    status.at("state") = "stopped";
    return status;
}

}  // namespace dynsyslab::workflow
