// Generic remote jobs (docs/architecture/REMOTE_JOBS.md): the allowlist and the content-addressed id, then a loopback
// coordinator and worker on 127.0.0.1 running a real analytic query and a tools/jobs spec through the lease protocol:
// inputs by hash, outputs verified, idempotent resubmission, a silent lease requeued and finished by the next worker,
// refusals (operation, unmarked tool, secret, missing output), a timeout that kills the tree, BelowNormal priority.
// Usage: remote_job_tests PATH/TO/dynsyslab-cli
#include "RemoteHttp.hpp"
#include "RemoteJobProcess.hpp"
#include "RemoteJobWorker.hpp"

#include <dynsyslab/workflow/Remote.hpp>
#include <dynsyslab/workflow/RemoteJobs.hpp>

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <thread>

namespace {

namespace fs = std::filesystem;
namespace json = dynsyslab::workflow::json;
namespace remote = dynsyslab::workflow::remote;
using namespace dynsyslab::workflow;

constexpr const char* kHost = "test-remote-pc";

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}
void write(const fs::path& path, const std::string& text) {
    fs::create_directories(path.parent_path());
    std::ofstream(path, std::ios::binary) << text;
}
std::string read(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    std::stringstream text;
    text << in.rdbuf();
    return text.str();
}

json::Value waitFor(const RemoteJobClient& client, const std::string& id, double seconds = 120.0) {
    const auto until = std::chrono::steady_clock::now() + std::chrono::duration<double>(seconds);
    while (std::chrono::steady_clock::now() < until) {
        const auto state = client.status(id);
        const auto name = state.at("state").string();
        if (name == "done" || name == "failed" || name == "cancelled") return state;
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
    }
    throw std::runtime_error("job " + id + " did not finish");
}

RemoteJobSpec analytic(const fs::path& base, const std::string& key) {
    write(base / "query.json", R"({"schema":"dynsyslab.analytic-query/v1","operation":"horseshoe","map":{"kind":"henon","a":1.4,"b":0.3},
        "start":[0.1,0.1],"search":{"max_iterate":8,"samples":2000,"margin":0.14,"width_factor":1.2},"crossed_form":false})");
    RemoteJobSpec spec;
    spec.op = "analytic";
    spec.args = {"query.json"};
    spec.cacheKey = key;
    spec.timeoutSeconds = 120;
    remoteJobAddInputs(spec, base, {"query.json"});
    return spec;
}

void specRules() {
    RemoteJobSpec spec;
    spec.op = "analytic";
    spec.args = {"query.json"};
    require(remoteJobProblem(spec).empty(), "a plain analytic spec is acceptable");
    const auto id = spec.id();
    spec.timeoutSeconds = 5;
    require(spec.id() == id, "the timeout is not part of the work's identity");
    spec.cacheKey = "again";
    require(spec.id() != id, "the cache key is");
    for (const auto* bad : {"powershell", "cmd", "run", "tool:", "tool:a b", "tool:../x"}) {
        auto other = spec;
        other.op = bad;
        require(!remoteJobProblem(other).empty(), std::string("operation ") + bad + " is refused");
    }
    for (const auto* path : {"/etc/passwd", "C:\\Windows\\x", "..\\x", "a/../../x", "a/..", ""}) {
        auto other = spec;
        other.args = {path};
        const bool refused = !remoteJobProblem(other).empty();
        require(refused || std::string(path).empty() , std::string("argument ") + path + " is refused");
        require(!remoteJobSafePath(path), std::string("path ") + path + " is unsafe");
    }
    spec.args = {"--flag", "ok/relative.json", "a=b"};
    require(remoteJobProblem(spec).empty(), "flags and relative paths pass");
    spec.args = {"tokentokentokentokentokentokentoken0123"};
    require(remoteJobProblem(spec, "tokentokentokentokentokentokentoken0123").find("token") != std::string::npos, "the secret is refused");
    spec.args.clear();
    spec.inputs = {{"big.npz", std::string(64, 'a'), kRemoteJobMaxInputBytes + 1}};
    require(!remoteJobProblem(spec).empty(), "an input over 64 MiB is refused");
}

}  // namespace

int main(int argc, char** argv) {
    try {
        require(argc >= 2, "usage: remote_job_tests PATH/TO/dynsyslab-cli");
        specRules();
        const auto folder = fs::temp_directory_path() / "dynsyslab-remote-job-tests";
        std::error_code ignored;
        fs::remove_all(folder, ignored);
        const auto root = folder / "root", bin = folder / "bin", base = folder / "client", repo = folder / "repo";
        fs::create_directories(root);
        write(bin / "dynsyslab_fake.dll", "build");
        (void)newRemoteToken(folder / "token.txt");

#ifdef _WIN32
        {   // The runner starts every job at BelowNormal, whatever the worker's own priority.
            remote::ProcessRun run;
            run.argv = {"powershell", "-NoProfile", "-Command", "(Get-Process -Id $PID).PriorityClass"};
            run.cwd = folder; run.stdoutFile = folder / "priority.txt"; run.stderrFile = folder / "priority.err";
            require(remote::runBelowNormal(run).exitCode == 0, "priority probe ran");
            require(read(folder / "priority.txt").find("BelowNormal") == 0, "jobs run at BelowNormal: " + read(folder / "priority.txt"));
        }
#endif

        {   // The bundle carries the remote_ok tools; a worker finds them beside its executables with no --repo.
            const auto source = folder / "source", staged = folder / "staged-bin";
            write(source / "tools/jobs/ok.json", R"({"cmd":["py","-3.12","tools/hr/ok.py"],"remote_ok":true})");
            write(source / "tools/jobs/two.json", R"({"cmd":["py","-3.12","tools/two_koopman/two.py"],"remote_ok":true})");
            write(source / "tools/jobs/no.json", R"({"cmd":["py","-3.12","tools/hr/no.py"]})");
            write(source / "tools/hr/ok.py", "x=1"); write(source / "tools/hr/helper.py", "y=1");
            write(source / "tools/two_koopman/two.py", "z=1");
            write(staged / "dynsyslab_fake.dll", "build");
            const auto before = localRemoteBuild(staged).digest;
            const auto report = stageRemoteToolRepo(source, staged);
            require(report.at("tools").array().size() == 2, "only remote_ok specs are staged");
            require(fs::exists(staged / "tool-repo/tools/hr/helper.py") && !fs::exists(staged / "tool-repo/tools/jobs/no.json"), "siblings in, locked spec out");
            require(localRemoteBuild(staged).digest != before, "a tool checkout is part of the build digest");
            require(verifyRemoteBundle(createRemoteBundle(staged, folder / "staged.zip").at("path").string()).at("ok").boolean(), "bundle with tool-repo verifies");
            require(defaultRemoteToolRepo(staged) == staged / "tool-repo", "default tool checkout is beside the executables");
            const auto argv = remote::resolveRemoteJobCommand([] { RemoteJobSpec t; t.op = "tool:ok"; return t; }(), "cli", defaultRemoteToolRepo(staged));
            require(argv.size() >= 3 && argv[0] == "py" && argv[2].find("tool-repo") != std::string::npos, "tool command resolves inside tool-repo");
            std::cout << "tool-repo\n";
        }

        RemoteCoordinatorOptions options;
        options.archiveRoot = root; options.listen = "127.0.0.1:0"; options.tokenFile = folder / "token.txt";
        options.binDir = bin; options.heartbeatSeconds = 0.5; options.leaseSeconds = 2.0; options.stewardSeconds = 0;
        options.genericJobSlots = 2;
        RemoteCoordinator coordinator(options);
        const auto endpoint = "127.0.0.1:" + std::to_string(coordinator.port());
        const RemoteJobClient client(endpoint, options.tokenFile);
        const auto digest = localRemoteBuild(bin).digest;

        // The token guards every route.
        {
            remote::HttpRequest request;
            request.target = "/v1/gjob/capacity";
            const auto response = remote::httpRequest({"127.0.0.1", coordinator.port()}, request);
            require(response.status == 401, "no token, no service");
        }
        // A spec the coordinator must refuse even from a hand-written request.
        {
            remote::HttpRequest request;
            request.target = "/v1/gjob/submit";
            request.headers["x-dynsyslab-token"] = readRemoteToken(options.tokenFile);
            request.body = json::dump(json::Value::Object{{"spec", json::Value::Object{{"op", "powershell"}, {"args", json::Value::Array{}}}}});
            require(remote::httpRequest({"127.0.0.1", coordinator.port()}, request).status == 422, "the coordinator enforces the allowlist");
        }

        // A lease taken by a PC that then goes silent: the steward requeues it, the next worker finishes it.
        const auto silent = analytic(base, "silent-lease");
        const auto silentSubmit = client.submit(silent, "silent", base);
        require(silentSubmit.at("uploaded_bytes").number() > 0 && !silentSubmit.at("existing").boolean(), "inputs uploaded once");
        require(client.submit(silent, "silent", base).at("uploaded_bytes").number() == 0, "resubmission uploads nothing (content-addressed)");
        {
            remote::HttpRequest request;
            request.target = "/v1/gjob/lease";
            request.headers["x-dynsyslab-token"] = readRemoteToken(options.tokenFile);
            request.body = json::dump(json::Value::Object{{"host", "ghost-pc"}, {"slot", 0.0}, {"build_digest", digest}});
            const auto response = remote::httpRequest({"127.0.0.1", coordinator.port()}, request);
            require(response.status == 200 && !json::parse(response.body).at("job").isNull(), "the ghost leased the job");
        }
        require(client.status(silent.id()).at("state").string() == "leased", "leased to the ghost");
        std::this_thread::sleep_for(std::chrono::milliseconds(2500));
        require(coordinator.steward() >= 1 && client.status(silent.id()).at("state").string() == "queued", "a silent lease is requeued");

        // The worker, in this process, against the loopback coordinator.
        std::atomic<bool> stop{false};
        RemoteWorkerOptions worker;
        worker.coordinator = endpoint; worker.tokenFile = options.tokenFile; worker.workers = 2; worker.scratch = folder / "scratch";
        worker.hostName = kHost; worker.binDir = bin; worker.pollSeconds = 0.2; worker.cliPath = fs::absolute(fs::u8path(argv[1]));
        worker.toolRepo = repo;
        std::thread running([&] { (void)runRemoteWorker(worker, [&] { return stop.load(); }); });

        const auto first = waitFor(client, silent.id());
        require(first.at("state").string() == "done" && first.at("exit").number() == 0, "the requeued job finished: " + first.at("error").string());
        require(first.at("attempt").number() == 2 && first.at("host").string() == kHost, "second attempt, on the worker host");
        require(first.at("cpu").number() >= 0 && !first.at("remote").isNull(), "cpu and provenance are recorded");
        const auto fetched = client.fetch(silent.id(), "stdout.txt", folder / "got");
        const auto result = json::parse(read(folder / "got" / "stdout.txt"));
        require(result.at("cells").array().at(0).at("proved").boolean(), "the remote analytic result is the proof");
        require(fetched.at("sha256").string().size() == 64, "fetch reports the digest it verified");
        require(client.submit(silent, "again", base).at("state").string() == "done", "an identical submission is the finished job");

        // A tool spec: staged input by hash, a declared output, a heartbeat, a timeout that kills the tree.
        const bool python = std::system("py -3.12 -c pass > NUL 2>&1") == 0;
        if (python) {
            write(repo / "tools/jobs/shout.json", R"({"tool":"shout","cmd":["py","-3.12","tools/jobs/shout.py"],"remote_ok":true})");
            write(repo / "tools/jobs/locked.json", R"({"tool":"locked","cmd":["py","-3.12","tools/jobs/shout.py"]})");
            write(repo / "tools/jobs/shout.py", "import sys,time,json\n"
                "text=open(sys.argv[1]).read().upper()\n"
                "open('hb.jsonl','w').write(json.dumps({'step':1})+'\\n')\n"
                "time.sleep(float(sys.argv[3]) if len(sys.argv)>3 else 1.5)\n"
                "open(sys.argv[2],'w').write(text)\nprint('RESULT shouted')\n");
            write(base / "in.txt", "quiet words");
            RemoteJobSpec tool;
            tool.op = "tool:shout"; tool.args = {"in.txt", "out.txt"}; tool.outputs = {"out.txt"}; tool.heartbeat = "hb.jsonl"; tool.timeoutSeconds = 60;
            remoteJobAddInputs(tool, base, {"in.txt"});
            const auto id = client.submit(tool, "shout", base).at("id").string();
            const auto state = waitFor(client, id);
            require(state.at("state").string() == "done", "tool job: " + state.at("error").string());
            require(state.at("heartbeat").string().find("step") != std::string::npos, "the heartbeat line reached the coordinator");
            (void)client.fetch(id, "out.txt", folder / "got");
            require(read(folder / "got" / "out.txt") == "QUIET WORDS", "the declared output came back intact");

            auto locked = tool;
            locked.op = "tool:locked";
            const auto refused = waitFor(client, client.submit(locked, "locked", base).at("id").string());
            require(refused.at("state").string() == "failed" && refused.at("error").string().find("remote_ok") != std::string::npos,
                    "a tool not marked remote_ok is refused by the worker: " + refused.at("error").string());

            auto slow = tool;
            slow.args = {"in.txt", "out2.txt", "30"}; slow.outputs = {"out2.txt"}; slow.timeoutSeconds = 3;
            const auto timedOut = waitFor(client, client.submit(slow, "slow", base).at("id").string());
            require(timedOut.at("state").string() == "failed" && timedOut.at("exit").number() == 124, "a job over its budget exits 124");
        } else std::cout << "py -3.12 not found: tool-spec cases skipped\n";

        // A declared output that the operation never writes fails the job (the exit code alone is not enough).
        auto missing = analytic(base, "missing-output");
        missing.outputs = {"never.json"};
        const auto lacking = waitFor(client, client.submit(missing, "missing", base).at("id").string());
        require(lacking.at("state").string() == "failed" && lacking.at("error").string().find("missing output") != std::string::npos,
                "a missing output is a failure: " + lacking.at("error").string());

        // Capacity reflects the polling worker and the per-host slot cap.
        const auto capacity = client.capacity();
        require(capacity.at("hosts_polling").number() >= 1 && capacity.at("slots").number() == 2 * capacity.at("hosts_polling").number(),
                "capacity: two slots per polling host");

        // Cancelling a queued job (no worker polls for a build digest it lacks: use an unreachable input).
        stop = true;
        running.join();
        const auto parked = analytic(base, "parked");
        const auto parkedId = client.submit(parked, "parked", base).at("id").string();
        require(client.cancel(parkedId).at("state").string() == "cancelled", "a queued job can be cancelled");

        // Nothing secret reached a spec or a state file.
        const auto token = readRemoteToken(options.tokenFile);
        for (const auto& entry : fs::recursive_directory_iterator(root / "job_manager" / "remote" / "jobs"))
            if (entry.is_regular_file() && entry.path().extension() == ".json")
                require(read(entry.path()).find(token) == std::string::npos, "the token appears in " + entry.path().u8string());
        coordinator.stop();
        fs::remove_all(folder, ignored);
        std::cout << "remote job tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "remote job tests failed: " << error.what() << '\n';
        return 1;
    }
}
