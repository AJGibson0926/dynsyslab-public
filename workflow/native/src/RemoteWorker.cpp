// Remote worker (Remote.hpp, docs/architecture/REMOTE_WORKERS.md): leases jobs from a coordinator, runs
// each in its own scratch archive root with the queue's own execution path, heartbeats, uploads the
// result and removes the scratch root. Reconnects with exponential backoff when the link drops.
#include <dynsyslab/workflow/Remote.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/ComputeGuard.hpp>

#include "CampaignDesign.hpp"
#include "QueueContinuation.hpp"
#include "RemoteHttp.hpp"
#include "RemoteJobWorker.hpp"
#include "RemoteLease.hpp"
#include "RemoteSupport.hpp"

#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Queue.hpp>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <map>
#include <mutex>
#include <thread>
#include <vector>

namespace dynsyslab::workflow {

namespace fs = std::filesystem;
using namespace remote;
using Clock = std::chrono::steady_clock;

namespace {

struct Reply { int status{}; json::Value body; };

struct SlotState { std::string state{"idle"}, jobId, label, message; double progress{}; };

struct Worker {
    RemoteWorkerOptions options;
    HttpEndpoint endpoint;
    std::string token, host;
    RemoteBuild build;
    json::Value machine;
    double heartbeatSeconds{20.0};
    std::atomic<bool> stopping{false}, draining{false}, stopNow{false};
    std::atomic<std::size_t> started{0};
    std::mutex lock;
    std::vector<SlotState> slots;
    std::string lastError, refusal, startedUtc{utcNow()};
    json::Value refusalDetail;
    bool connected{};
    double completed{}, failed{}, released{};
    Clock::time_point lastActivity{Clock::now()};

    HttpRequest request(const std::string& target, std::string body) const {
        HttpRequest result;
        result.target = target;
        result.headers["content-type"] = "application/json";
        result.headers[kRemoteTokenHeaderLower()] = token;
        result.body = std::move(body);
        return result;
    }
    static std::string kRemoteTokenHeaderLower() {
        std::string name = kRemoteTokenHeader;
        for (auto& item : name) item = static_cast<char>(std::tolower(static_cast<unsigned char>(item)));
        return name;
    }
    Reply post(const std::string& target, const json::Value& body) {
        const auto response = httpRequest(endpoint, request(target, json::dump(body)));
        Reply reply{response.status, {}};
        try { reply.body = json::parse(response.body); } catch (const std::exception&) {}
        { std::lock_guard<std::mutex> guard(lock); connected = true; }
        return reply;
    }
    void note(const std::string& error) {
        std::lock_guard<std::mutex> guard(lock);
        lastError = error;
    }
    void lost(const std::string& error) {
        std::lock_guard<std::mutex> guard(lock);
        connected = false;
        lastError = error;
    }
    // Waits up to seconds; false when the worker is stopping.
    bool pause(double seconds, bool stopOnDrain = true) {
        const auto until = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(seconds));
        while (Clock::now() < until) {
            if (stopping || (stopOnDrain && draining)) return false;
            std::this_thread::sleep_for(std::chrono::milliseconds(200));
        }
        return !stopping && !(stopOnDrain && draining);
    }
    void refuse(const Reply& reply) {
        std::lock_guard<std::mutex> guard(lock);
        refusal = reply.body.at("error").string("refused with HTTP " + std::to_string(reply.status));
        refusalDetail = reply.body;
        stopping = true;
    }
    bool refused(const Reply& reply) const { return reply.status == 401 || reply.status == 403 || reply.status == 409; }
    void setSlot(std::size_t slot, SlotState state) {
        std::lock_guard<std::mutex> guard(lock);
        slots[slot] = std::move(state);
        lastActivity = Clock::now();
    }

    json::Value statusJson(const std::string& state) {
        std::lock_guard<std::mutex> guard(lock);
        json::Value::Array slotList;
        for (std::size_t index = 0; index < slots.size(); ++index)
            slotList.emplace_back(json::Value::Object{{"slot", static_cast<double>(index)}, {"state", slots[index].state},
                {"job_id", slots[index].jobId}, {"label", slots[index].label}, {"progress", slots[index].progress},
                {"message", slots[index].message}});
        return json::Value::Object{{"schema", "dynsyslab.remote-worker/v1"}, {"state", state},
            {"process_id", static_cast<double>(core::currentProcessId())}, {"host", core::currentHost()},
            {"worker_host", host}, {"coordinator", options.coordinator}, {"scratch", options.scratch.generic_u8string()},
            {"started_utc", startedUtc}, {"updated_utc", utcNow()}, {"connected", connected}, {"last_error", lastError},
            {"refusal", refusal}, {"draining", draining.load()}, {"build", build.toJson()}, {"machine", machine},
            {"slots", json::Value(std::move(slotList))},
            {"counters", json::Value::Object{{"completed", completed}, {"failed", failed}, {"released", released},
                                             {"leased", static_cast<double>(started.load())}}}};
    }
    void writeStatus(const std::string& state) {
        try { writeJsonAtomic(workerStatusPath(options.scratch), statusJson(state)); } catch (const std::exception&) {}
    }

    bool hello() {
        double backoff = 2.0;
        while (!stopping) {
            try {
                const auto reply = post("/v1/hello", json::Value::Object{
                    {"protocol", static_cast<double>(kRemoteProtocolVersion)}, {"host", host}, {"build", build.toJson()},
                    {"machine", machine}, {"workers", static_cast<double>(options.workers)}});
                if (reply.status == 200) {
                    heartbeatSeconds = reply.body.at("heartbeat_seconds").number(jobDefault("remote-worker.heartbeat_seconds"));
                    return true;
                }
                if (refused(reply)) { refuse(reply); return false; }
                note("hello answered HTTP " + std::to_string(reply.status));
            } catch (const std::exception& error) { lost(error.what()); }
            writeStatus("connecting");
            if (!pause(backoff, false)) return false;
            backoff = std::min(backoff * 2.0, options.maxBackoffSeconds);
        }
        return false;
    }

    // Copies each input file (from the cache, or fetched and verified) into the lease's root.
    void installInputs(const fs::path& root, const json::Value& lease) {
        const auto& job = lease.at("job");
        for (const auto& file : lease.at("files").array()) {
            const auto relative = fs::u8path(file.at("path").string());
            if (relative.empty() || relative.is_absolute() || relative.has_root_name()
                || relative.lexically_normal().generic_u8string().rfind("..", 0) == 0)
                throw std::runtime_error("the coordinator named an unsafe input path");
            const auto sha = file.at("sha256").string();
            const auto cached = options.scratch / L"cache" / core::wide(sha + ".npz");
            if (!fs::exists(cached) || core::sha256File(cached) != sha) {
                auto request = this->request("/v1/file", json::dump(json::Value::Object{{"job_id", job.at("id")},
                    {"attempt", job.at("attempt")}, {"worker", job.at("worker")}, {"host", host}, {"path", file.at("path")}}));
                const auto response = httpRequest(endpoint, request);
                if (response.status != 200) throw std::runtime_error("input " + relative.generic_u8string() + " refused");
                if (core::sha256Text(response.body) != sha)
                    throw std::runtime_error("input " + relative.generic_u8string() + " arrived damaged");
                writeBytesAtomic(cached, response.body);
            }
            fs::create_directories((root / relative).parent_path());
            fs::copy_file(cached, root / relative, fs::copy_options::overwrite_existing);
        }
        std::vector<core::SweepPointRecord> records;
        for (const auto& record : lease.at("records").array()) records.push_back(pointRecordFromJson(record));
        fs::create_directories(root / L"job_manager");
        core::SweepPointIndex index(root / L"job_manager" / L"state.sqlite");
        if (!records.empty()) index.record(records);
    }

    // Uploads the result until the coordinator answers (or gives up after 30 minutes without a link).
    bool upload(const json::Value& job, const fs::path& archive, double seconds, std::string& error) {
        const bool hasArchive = fs::exists(archive);
        auto request = this->request("/v1/result", hasArchive ? readBytes(archive) : std::string{});
        request.headers["content-type"] = "application/octet-stream";
        request.headers["x-dynsyslab-job"] = job.at("id").string();
        request.headers["x-dynsyslab-attempt"] = std::to_string(static_cast<long long>(job.at("attempt").number()));
        request.headers["x-dynsyslab-worker"] = job.at("worker").string();
        request.headers["x-dynsyslab-archive"] = hasArchive ? "1" : "0";
        request.headers["x-dynsyslab-sha256"] = hasArchive ? core::sha256Text(request.body) : std::string{};
        request.headers["x-dynsyslab-seconds"] = std::to_string(seconds);
        const auto deadline = Clock::now() + std::chrono::minutes(30);
        double backoff = 2.0;
        for (int damaged = 0; Clock::now() < deadline && !stopNow;) {
            try {
                const auto response = httpRequest(endpoint, request);
                { std::lock_guard<std::mutex> guard(lock); connected = true; }
                if (response.status == 200) return true;
                const auto body = json::parse(response.body.empty() ? "{}" : response.body);
                error = body.at("error").string("HTTP " + std::to_string(response.status));
                if (response.status == 422 && error.rfind("digest mismatch", 0) == 0 && ++damaged < 3) continue;
                return false;
            } catch (const HttpConnectionError& lostLink) { lost(lostLink.what()); }
            catch (const std::exception& other) { error = other.what(); return false; }
            if (!pause(backoff, false)) break;
            backoff = std::min(backoff * 2.0, options.maxBackoffSeconds);
        }
        error = "the result could not be delivered";
        return false;
    }

    void runLease(std::size_t slot, const json::Value& lease) {
        const auto& job = lease.at("job");
        const auto id = job.at("id").string(), worker = job.at("worker").string(), label = job.at("label").string();
        const auto attempt = job.at("attempt");
        const auto root = options.scratch / L"leases" / core::wide(id + "-" + std::to_string(static_cast<long long>(attempt.number())));
        std::error_code ignored;
        fs::remove_all(root, ignored);
        setSlot(slot, {"running", id, label, "installing inputs", 0.0});
        std::mutex progressLock;
        core::ExecutionProgress latest{"sweep", "started", 0.0, 0, 0};
        std::atomic<bool> leaseLost{false}, finished{false};
        std::string lostReason;
        // Heartbeats on their own thread, so a long integration block never silences the lease.
        std::thread beats([&] {
            auto next = Clock::now();
            while (!finished) {
                if (Clock::now() >= next) {
                    core::ExecutionProgress snapshot;
                    { std::lock_guard<std::mutex> guard(progressLock); snapshot = latest; }
                    const double points = static_cast<double>(snapshot.completed);
                    const double current = snapshot.planned ? std::max(0.0, snapshot.fraction * static_cast<double>(snapshot.planned) - points) : 0.0;
                    try {
                        const auto reply = post("/v1/heartbeat", json::Value::Object{{"job_id", id}, {"attempt", attempt},
                            {"worker", worker}, {"host", host}, {"fraction", snapshot.fraction}, {"message", snapshot.message},
                            {"points_done", points}, {"current_fraction", std::min(1.0, current)}});
                        if (reply.status == 200 && !reply.body.at("continue").boolean(true)) {
                            lostReason = reply.body.at("reason").string("lease withdrawn");
                            leaseLost = true;
                        } else if (refused(reply)) { lostReason = reply.body.at("error").string(); leaseLost = true; }
                    } catch (const std::exception& error) { lost(error.what()); }
                    setSlot(slot, {"running", id, label, snapshot.message, snapshot.fraction});
                    next = Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(heartbeatSeconds));
                }
                std::this_thread::sleep_for(std::chrono::milliseconds(200));
            }
        });
        const auto begun = Clock::now();
        std::string error;
        bool ok = false, release = false, report = true;
        try {
            installInputs(root, lease);
            const auto manifest = json::parse(job.at("manifest").string());
            const double wallTime = manifest.at("queue").at("wall_time_seconds").number(0.0);
            core::ExecutionContext execution;
            execution.limits = combinedLimits(options.limits, jobExecutionLimits(manifest));
            execution.cancellation = [&] {
                return leaseLost.load() || stopNow.load() || stopping.load()
                    || (wallTime > 0 && std::chrono::duration<double>(Clock::now() - begun).count() > wallTime);
            };
            execution.progress = [&](const core::ExecutionProgress& event) {
                std::lock_guard<std::mutex> guard(progressLock);
                latest = event;
            };
            const core::ScopedRunProvenance provenance(json::dump(json::Value::Object{{"computed_by", json::Value::Object{
                {"schema", "dynsyslab.remote-provenance/v1"}, {"host", host}, {"machine", machine}, {"worker", worker},
                {"coordinator", options.coordinator}, {"job_id", id}, {"attempt", attempt}, {"build", build.toJson()},
                {"started_utc", utcNow()}}}}));
            const auto queued = detail::queuedJob(manifest, root, id, wallTime);
            const auto progress = root / L"job_manager" / L"progress" / core::wide(id + ".json");
            (void)detail::runCheckpointed(queued, root, id, progress, &execution);
            setSlot(slot, {"uploading", id, label, "uploading the result", 1.0});
            const double seconds = std::chrono::duration<double>(Clock::now() - begun).count();
            ok = upload(job, root / chunkRelativePath(detail::resolveJobDesign(manifest)), seconds, error);
            report = false;  // the coordinator already settled the lease (published or failed it)
        } catch (const core::ExecutionCancelled&) {
            if (leaseLost) { error = "lease withdrawn"; report = false; }
            else if (stopNow || stopping) { error = "worker stopped"; release = true; }
            else error = "wall time exceeded";
        } catch (const std::exception& failure) { error = failure.what(); }
        finished = true;
        beats.join();
        if (leaseLost && error == "lease withdrawn") error += ": " + lostReason;
        if (report && !leaseLost) {
            try {
                (void)post("/v1/fail", json::Value::Object{{"job_id", id}, {"attempt", attempt}, {"worker", worker},
                    {"host", host}, {"error", error}, {"release", release}});
            } catch (const std::exception& lostLink) { lost(lostLink.what()); }  // the lease then expires
        }
        fs::remove_all(root, ignored);
        {
            std::lock_guard<std::mutex> guard(lock);
            (ok ? completed : release ? released : failed) += 1;
            if (!ok) lastError = "job " + id + ": " + error;
        }
        setSlot(slot, {"idle", {}, {}, ok ? "published " + id : error, 0.0});
    }

    // What the generic-job leases of REMOTE_JOBS.md need from this worker.
    GenericWorkerContext genericContext(std::size_t slot) {
        GenericWorkerContext context;
        context.endpoint = endpoint; context.token = token; context.host = host; context.buildDigest = build.digest;
        context.machine = machine; context.scratch = options.scratch; context.toolRepo = options.toolRepo.empty() ? defaultRemoteToolRepo(options.binDir) : options.toolRepo;
        context.cli = options.cliPath.empty()
            ? defaultRemoteJobCli() : options.cliPath;
        context.heartbeatSeconds = heartbeatSeconds;
        context.stopping = [this] { return stopNow.load() || stopping.load(); };
        context.slot = [this, slot](const std::string& state, const std::string& id, const std::string& message) {
            setSlot(slot, {state, id, "generic job", message, 0.0});
        };
        context.lost = [this](const std::string& error) { lost(error); };
        return context;
    }

    void slotLoop(std::size_t slot) {
        double backoff = 2.0;
        while (!stopping && !draining) {
            if (options.maxJobs && started >= options.maxJobs) break;
            Reply reply;
            try {
                reply = post("/v1/lease", json::Value::Object{{"host", host}, {"slot", static_cast<double>(slot)},
                    {"build_digest", build.digest}});
            } catch (const std::exception& error) {
                lost(error.what());
                if (!pause(backoff)) break;
                backoff = std::min(backoff * 2.0, options.maxBackoffSeconds);
                continue;
            }
            backoff = 2.0;
            if (refused(reply)) { refuse(reply); break; }
            if (reply.status != 200 || reply.body.at("job").isNull()) {
                if (options.genericJobs && reply.status == 200 && runGenericJob(genericContext(slot), slot)) { ++started; continue; }
                if (!pause(options.pollSeconds)) break;
                continue;
            }
            ++started;
            runLease(slot, reply.body);
        }
    }
};

}  // namespace

json::Value runRemoteWorker(const RemoteWorkerOptions& options, core::CancellationProbe stop) {
    if (options.coordinator.empty()) throw std::invalid_argument("name the coordinator (--coordinator host:port)");
    if (options.scratch.empty()) throw std::invalid_argument("name a scratch folder (--scratch DIR)");
    if (!options.workers) throw std::invalid_argument("--workers must be at least 1");
    Worker worker;
    worker.options = options;
    worker.options.workers = clampComputeWorkers(options.workers);  // ComputeGuard.hpp: never above cores - 2
    worker.endpoint = parseEndpoint(options.coordinator, kRemoteDefaultPort);
    worker.token = readRemoteToken(options.tokenFile);
    worker.host = options.hostName.empty() ? core::currentHost() : options.hostName;
    worker.build = localRemoteBuild(options.binDir);
    worker.machine = remoteMachineDescription();
    worker.machine.at("host") = worker.host;
    worker.slots.resize(worker.options.workers);
    fs::create_directories(options.scratch);
    const auto previous = remoteWorkerStatus(options.scratch);
    if (previous.at("running").boolean()
        && static_cast<std::uint64_t>(previous.at("process_id").number()) != core::currentProcessId())
        throw std::runtime_error("a worker (process " + std::to_string(static_cast<long long>(previous.at("process_id").number()))
                                 + ") already uses this scratch folder");
    std::error_code ignored;
    fs::remove(workerStopPath(options.scratch), ignored);
    if (options.limits.maximumThreads) core::setProcessThreadLimit(options.limits.maximumThreads);
    worker.writeStatus("connecting");

    // Watches the stop request, the caller's probe and idleness, and keeps the status file current.
    std::atomic<bool> done{false};
    std::thread watcher([&] {
        auto lastWrite = Clock::now() - std::chrono::hours(1);
        while (!done) {
            const auto mode = readJsonFile(workerStopPath(options.scratch)).at("mode").string();
            if (mode == "now" || (stop && stop())) { worker.stopNow = true; worker.stopping = true; }
            if (mode == "drain") worker.draining = true;
            if (options.idleExitSeconds >= 0) {
                std::lock_guard<std::mutex> guard(worker.lock);
                const bool idle = std::all_of(worker.slots.begin(), worker.slots.end(),
                                              [](const SlotState& slot) { return slot.state == "idle"; });
                if (idle && std::chrono::duration<double>(Clock::now() - worker.lastActivity).count() > options.idleExitSeconds)
                    worker.draining = true;
            }
            if (Clock::now() - lastWrite > std::chrono::seconds(5)) {
                worker.writeStatus(worker.draining ? "draining" : "running");
                lastWrite = Clock::now();
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(250));
        }
    });
    if (worker.hello()) {
        worker.writeStatus("running");
        std::vector<std::thread> threads;
        for (std::size_t slot = 0; slot < worker.options.workers; ++slot) threads.emplace_back([&worker, slot] { worker.slotLoop(slot); });
        for (auto& thread : threads) thread.join();
    }
    done = true;
    watcher.join();
    fs::remove(workerStopPath(options.scratch), ignored);
    auto summary = worker.statusJson("stopped");
    worker.writeStatus("stopped");
    if (!worker.refusal.empty()) throw RemoteRefused(worker.refusal, worker.refusalDetail);
    return summary;
}

}  // namespace dynsyslab::workflow
