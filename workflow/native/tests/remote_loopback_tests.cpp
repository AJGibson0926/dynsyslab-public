// Loopback integration of remote workers (docs/architecture/REMOTE_WORKERS.md): a coordinator on
// 127.0.0.1 over a scratch archive root and a worker in this process. A lease shows in the sweep
// status as the remote host, alive; a released lease returns to the queue unspent; a silent lease is
// requeued by the steward; and the worker computes a continuation sweep and a plain sweep whose chunks
// publish exactly as local ones do (status, point store, campaign validation), with the remote host in
// each archive's provenance and in the job result.
#include "RemoteHttp.hpp"

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/Remote.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>

namespace {

namespace fs = std::filesystem;
namespace json = dynsyslab::workflow::json;
namespace remote = dynsyslab::workflow::remote;
using namespace dynsyslab::workflow;
using dynsyslab::core::JobStatus;

constexpr const char* kHost = "test-remote-pc";

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

// Taylor 2005, sec. 12.5 driven pendulum, short transient: a continuation sweep of three chained chunks.
json::Value pendulum() {
    return json::parse(R"({
      "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"remote-pendulum",
      "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,
                "damping_n_m_s":0.75},"driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_rad":0}},
      "time":{"start":0,"transient_cycles":8,"retained_cycles":4,"samples_per_cycle":16,"coordinate_system":"dimensional"},
      "initial_conditions":{"mode":"explicit","count":1,"values":[[-1.5707963267948966,0]]},
      "controller":{"kind":"none"},
      "queue":{"worker_targets":["test-remote-pc"]},
      "solver":{"method":"RK45","rtol":1e-9,"atol":1e-11,"max_internal_steps":100000000},
      "campaign":{"enabled":true,"kind":"bifurcation_sweep","systems_per_job":2,
        "axes":[{"path":"system.driver.amplitude","label":"gamma","scale":2.25,"values":[1.06,1.07,1.08,1.09,1.10,1.11]}],
        "sweep":{"sampling":"stroboscopic","value_component":0,"wrap_period":6.283185307179586,
                 "value_label":"theta","continuation":true}}
    })");
}

json::Value oscillator() {
    return json::parse(R"({
      "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"remote-oscillator",
      "system":{"name":"harmonic_oscillator","parameters":{"mass_kg":1,"stiffness_n_m":1,"damping_kg_s":0.5},
                "driver":{"amplitude":1,"frequency_hz":0.238732414637843,"phase_rad":0}},
      "time":{"start":0,"transient_cycles":20,"retained_cycles":3,"samples_per_cycle":32},
      "initial_conditions":{"mode":"explicit","count":1,"values":[[0,0]]},
      "controller":{"kind":"none"},
      "queue":{"worker_targets":["test-remote-pc"]},
      "solver":{"method":"dop853","rtol":1e-10,"atol":1e-12},
      "campaign":{"enabled":true,"kind":"bifurcation_sweep","systems_per_job":1,
        "axes":[{"path":"system.driver.amplitude","label":"A","values":[1,2,3]}],
        "sweep":{"sampling":"stroboscopic","value_component":0}}
    })");
}

struct Client {
    remote::HttpEndpoint endpoint;
    std::string token;
    json::Value post(const std::string& target, const json::Value& body, int expected = 200) const {
        remote::HttpRequest request;
        request.target = target;
        request.headers["x-dynsyslab-token"] = token;
        request.body = json::dump(body);
        const auto response = remote::httpRequest(endpoint, request);
        require(response.status == expected, target + " answered " + std::to_string(response.status) + ": " + response.body);
        return json::parse(response.body);
    }
};

}  // namespace

int main() {
    try {
        const auto folder = fs::temp_directory_path() / "dynsyslab-remote-loopback-tests";
        std::error_code ignored;
        fs::remove_all(folder, ignored);
        const auto root = folder / "root", scratch = folder / "scratch", bin = folder / "bin";
        fs::create_directories(root);
        fs::create_directories(bin);
        { std::ofstream(bin / "dynsyslab_fake.dll") << "build"; }
        (void)newRemoteToken(folder / "token.txt");

        RemoteCoordinatorOptions options;
        options.archiveRoot = root;
        options.listen = "127.0.0.1:0";
        options.tokenFile = folder / "token.txt";
        options.binDir = bin;
        options.heartbeatSeconds = 0.5;
        options.leaseSeconds = 4.0;

        // A delayed summary pass must not hold up a lease or update the full status inline.
        {
            auto periodic = options;
            periodic.archiveRoot = folder / "periodic";
            periodic.stewardSeconds = 3600.0;
            const auto id = submitSweep(periodic.archiveRoot, pendulum()).at("sweep_id").string();
            const auto file = dynsyslab::core::sweepStatusPath(periodic.archiveRoot, id);
            RemoteCoordinator service(periodic);
            const Client http{{"127.0.0.1", service.port()}, readRemoteToken(periodic.tokenFile)};
            const auto reply = http.post("/v1/lease", json::Value::Object{
                {"host", kHost}, {"slot", 0.0}, {"build_digest", localRemoteBuild(bin).digest}});
            require(!reply.at("job").isNull(), "lease granted with summary pass deferred");
            require(json::load(file.wstring()).at("state").string() == "queued",
                    "lease reply does not synchronously rebuild the sweep status");
            require(refreshSweepStatus(periodic.archiveRoot, id, true).at("state").string() == "running",
                    "the summary can immediately see the granted lease");
        }

        options.stewardSeconds = 0;  // passes run by hand below
        RemoteCoordinator coordinator(options);
        const Client client{{"127.0.0.1", coordinator.port()}, readRemoteToken(options.tokenFile)};
        const auto build = localRemoteBuild(bin);

        const auto pendulumSweep = submitSweep(root, pendulum()).at("sweep_id").string();
        dynsyslab::core::JobStore store(root / "job_manager" / "state.sqlite");
        require(!store.claimNext("local"), "a sweep targeted to a remote PC stays out of the local worker pool");
        require(!store.claimNext("remote:unselected-pc/0"), "only the selected remote can lease a routed sweep");

        // A lease by hand: the status shows the remote host, alive, with its progress.
        (void)client.post("/v1/hello", json::Value::Object{{"protocol", static_cast<double>(kRemoteProtocolVersion)},
            {"host", kHost}, {"build", build.toJson()}});
        auto lease = client.post("/v1/lease", json::Value::Object{{"host", kHost}, {"slot", 0.0}, {"build_digest", build.digest}});
        const auto job = lease.at("job");
        require(!job.isNull(), "a lease");
        (void)client.post("/v1/heartbeat", json::Value::Object{{"job_id", job.at("id")}, {"attempt", job.at("attempt")},
            {"worker", job.at("worker")}, {"fraction", 0.25}, {"message", "half a point"}, {"points_done", 0.0},
            {"current_fraction", 0.5}});
        auto status = refreshSweepStatus(root, pendulumSweep, true);
        const auto& workers = status.at("workers").array();
        require(workers.size() == 1 && workers[0].at("host").string() == kHost && workers[0].at("alive").boolean()
                && workers[0].at("current_point_fraction").number() == 0.5 && status.at("state").string() == "running",
                "status shows the remote host alive: " + json::dump(status.at("workers")));
        // Released by its worker: back in the queue without spending an attempt.
        (void)client.post("/v1/fail", json::Value::Object{{"job_id", job.at("id")}, {"attempt", job.at("attempt")},
            {"worker", job.at("worker")}, {"error", "stopped"}, {"release", true}});
        auto record = store.find(job.at("id").string());
        require(record->status == JobStatus::queued && record->attempts == 0, "released lease requeued unspent");

        // A silent lease is requeued by the steward after leaseSeconds.
        lease = client.post("/v1/lease", json::Value::Object{{"host", kHost}, {"slot", 0.0}, {"build_digest", build.digest}});
        require(lease.at("job").at("id").string() == job.at("id").string(), "the same chunk leased again");
        std::this_thread::sleep_for(std::chrono::milliseconds(5500));
        require(coordinator.steward() == 1, "steward requeues the silent lease");
        record = store.find(job.at("id").string());
        require(record->status == JobStatus::queued && record->host.empty(), "silent lease requeued");
        const auto hosts = remoteHosts(root);
        require(!hosts.at("hosts").at(kHost).isNull(), "hosts list names the remote host");
        require(client.post("/v1/heartbeat", json::Value::Object{{"job_id", job.at("id")}, {"attempt", lease.at("job").at("attempt")},
            {"worker", job.at("worker")}, {"fraction", 0.5}}).at("continue").boolean(true) == false,
            "a requeued lease's worker is told to stop");

        // The worker computes everything; the coordinator publishes through the local path.
        RemoteWorkerOptions worker;
        worker.coordinator = "127.0.0.1:" + std::to_string(coordinator.port());
        worker.tokenFile = options.tokenFile;
        worker.scratch = scratch;
        worker.workers = 1;
        worker.hostName = kHost;
        worker.binDir = bin;
        worker.pollSeconds = 0.3;
        worker.idleExitSeconds = 2.0;
        worker.maxJobs = 2;
        const auto firstRun = runRemoteWorker(worker);
        require(firstRun.at("counters").at("completed").number() == 2.0, "first two continuation chunks published");
        const auto narrow = client.post("/v1/lease", json::Value::Object{
            {"host", kHost}, {"slot", 0.0}, {"build_digest", build.digest}});
        require(narrow.at("records").array().size() == 1 && narrow.at("files").array().size() == 1,
            "the third chunk needs the previous point and its archive, not the history back to the branch origin");
        const auto& third = narrow.at("job");
        (void)client.post("/v1/fail", json::Value::Object{{"job_id", third.at("id")}, {"attempt", third.at("attempt")},
            {"worker", third.at("worker")}, {"error", "test release"}, {"release", true}});

        const auto oscillatorSweep = submitSweep(root, oscillator()).at("sweep_id").string();
        worker.maxJobs = 0;
        worker.workers = 2;
        const auto summary = runRemoteWorker(worker);
        require(summary.at("counters").at("completed").number() == 4.0, "remaining chunks computed remotely: " + json::dump(summary));
        for (const auto& id : {pendulumSweep, oscillatorSweep}) {
            status = refreshSweepStatus(root, id, true);
            require(status.at("state").string() == "completed" && status.at("points").at("done").number()
                    == status.at("points").at("total").number(), id + " completed: " + json::dump(status));
            require(campaignValidation(root, id).at("valid").boolean(), id + " validates");
            for (const auto& result : status.at("results").array()) {
                const auto chunk = dynsyslab::core::readSweepChunk(dynsyslab::core::sweepDirectory(root, id) / fs::u8path(result.string()));
                require(chunk.metadata.at("run_provenance").at("computed_by").at("host").string() == kHost,
                        "archive provenance names the remote host: " + json::dump(chunk.metadata.at("run_provenance")));
            }
        }
        for (const auto& item : store.list(100))
            require(item.status == JobStatus::completed && json::parse(item.message).at("remote").at("host").string() == kHost,
                    "job result records the remote host: " + item.message);
        require(!fs::exists(scratch / "leases") || fs::is_empty(scratch / "leases"), "scratch cleaned up");
        require(remoteWorkerStatus(scratch).at("state").string() == "stopped", "worker status file");
        // Continuation crossed the chunk boundary on the remote side: chunk 2 continued from chunk 1's archive.
        require(fs::exists(scratch / "cache") && !fs::is_empty(scratch / "cache"), "continuation input fetched and cached");
        coordinator.stop();

        auto reusable = options;
        reusable.archiveRoot = folder / "covered";
        auto first = oscillator();
        first.at("campaign").at("axes").array()[0].at("values") = json::Value::Array{1.0};
        first.at("queue").at("priority") = 1.0;
        const auto firstId = submitSweep(reusable.archiveRoot, first).at("sweep_id").string();
        auto second = oscillator();
        second.at("campaign").at("axes").array()[0].at("values") = (json::Value::Array{1.0, 2.0});
        const auto secondId = submitSweep(reusable.archiveRoot, second).at("sweep_id").string();
        RemoteCoordinator coveredCoordinator(reusable);
        worker.coordinator = "127.0.0.1:" + std::to_string(coveredCoordinator.port());
        worker.scratch = folder / "covered-worker";
        worker.maxJobs = 1;
        worker.workers = 1;
        require(runRemoteWorker(worker).at("counters").at("completed").number() == 1.0,
            "one worker publishes the shared orbit");
        require(refreshSweepStatus(reusable.archiveRoot, firstId, true).at("state").string() == "completed",
            "the first sweep computed the shared orbit");

        const Client coveredClient{{"127.0.0.1", coveredCoordinator.port()}, readRemoteToken(reusable.tokenFile)};
        const auto claim = json::Value::Object{{"host", kHost}, {"slot", 0.0}, {"build_digest", build.digest}};
        const auto reuse = coveredClient.post("/v1/lease", claim);
        require(reuse.at("job").isNull() && reuse.at("reason").string() == "reused archived orbits",
            "coordinator publishes a fully covered chunk without sending a lease to a worker");
        const auto coveredStatus = refreshSweepStatus(reusable.archiveRoot, secondId, true);
        require(coveredStatus.at("points").at("done").number() == 1.0
            && coveredStatus.at("orbits").at("reused").number() == 1.0,
            "the original result appears in the second sweep");
        require(coveredCoordinator.status().at("counters").at("reused_published").number() == 1.0,
            "the coordinator counts the zero-compute publication");
        require(!coveredClient.post("/v1/lease", claim).at("job").isNull(),
            "the distinct remaining point still receives a compute lease");
        coveredCoordinator.stop();
        fs::remove_all(folder, ignored);
        std::cout << "remote loopback tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
