// dynsyslab-cli remote-worker commands (CliRemote.hpp, docs/architecture/REMOTE_WORKERS.md).
#include "CliRemote.hpp"

#include <dynsyslab/core/OutputPath.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/Remote.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <csignal>
#endif

namespace dynsyslab::cli {
namespace {

namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;
using dynsyslab::core::narrow;
using namespace dynsyslab::workflow;

const std::set<std::string> kCommands{"coordinator", "worker", "token", "bundle", "hosts", "host", "rjob"};

std::atomic<bool> interrupted{false};
#ifdef _WIN32
BOOL WINAPI onConsoleSignal(DWORD) { interrupted = true; return TRUE; }
#else
void onSignal(int) { interrupted = true; }
#endif
void catchInterrupt() {
#ifdef _WIN32
    SetConsoleCtrlHandler(onConsoleSignal, TRUE);
#else
    std::signal(SIGINT, onSignal);
    std::signal(SIGTERM, onSignal);
#endif
}

struct Options {
    std::vector<std::string> operands;
    std::map<std::string, std::string> values;
    std::set<std::string> flags;
    Options(const Arguments& args, std::size_t first) {
        static const std::set<std::string> flagNames{"--force", "--now"};
        for (std::size_t index = first; index < args.positional.size(); ++index) {
            const auto token = narrow(args.positional[index]);
            if (token.rfind("--", 0) != 0) { operands.push_back(token); continue; }
            if (flagNames.count(token)) { flags.insert(token); continue; }
            if (index + 1 >= args.positional.size()) throw std::invalid_argument(token + " needs a value");
            values[token] = narrow(args.positional[++index]);
        }
    }
    std::string text(const std::string& name, const std::string& fallback = {}) const {
        const auto found = values.find(name);
        return found == values.end() ? fallback : found->second;
    }
    std::string required(const std::string& name) const {
        const auto value = text(name);
        if (value.empty()) throw std::invalid_argument("this command needs " + name);
        return value;
    }
    double number(const std::string& name, double fallback) const {
        return values.count(name) ? std::stod(text(name)) : fallback;
    }
    std::size_t count(const std::string& name, std::size_t fallback) const {
        const double value = number(name, static_cast<double>(fallback));
        if (value < 0.0) throw std::invalid_argument(name + " must be nonnegative");
        return static_cast<std::size_t>(value);
    }
};

void print(const json::Value& value) { std::cout << json::dump(value) << std::endl; }

const char* helpText(const std::string& command) {
    if (command == "coordinator") return
        "dynsyslab-cli queue coordinator [start] --listen ADDRESS:PORT --token-file FILE --archive-root ROOT\n"
        "      [--bin-dir DIR] [--lease-seconds 120] [--heartbeat-seconds 20] [--job-slots 4]\n"
        "  Serves queue jobs (sweep chunks) to remote workers until `coordinator stop` or Ctrl+C. Binds ADDRESS\n"
        "  only (use this machine's Tailscale address). Prints a JSON `ready` line, then the final status.\n"
        "  It is the archive root's scheduler (no local workers) and refuses to start (exit 3) when one runs:\n"
        "  then use `queue serve --coordinator-listen ADDRESS:PORT --token-file FILE` instead, which serves\n"
        "  local and remote workers from one scheduler.\n"
        "dynsyslab-cli queue coordinator status --archive-root ROOT   JSON: running, listen, hosts, leases\n"
        "dynsyslab-cli queue coordinator stop --archive-root ROOT     asks the running coordinator to exit\n";
    if (command == "worker") return
        "dynsyslab-cli queue worker [start] --coordinator HOST:PORT --token-file FILE --scratch DIR [--workers N]\n"
        "      [--host-name NAME] [--max-threads N] [--max-memory-mib M] [--max-jobs N] [--idle-exit S] [--poll-seconds S]\n"
        "      [--repo DIR] [--cli FILE] [--generic-jobs on|off]   (generic jobs: REMOTE_JOBS.md; --repo allows remote_ok tools)\n"
        "  Leases jobs, computes them under DIR, uploads results; reconnects with backoff. Exit code 5 when the\n"
        "  coordinator refuses this worker (build mismatch: rerun the bootstrap; token refused; host revoked).\n"
        "dynsyslab-cli queue worker status --scratch DIR              JSON: running, connected, slots, counters\n"
        "dynsyslab-cli queue worker stop --scratch DIR [--now]        drain (default) or give leases back now\n";
    if (command == "token") return
        "dynsyslab-cli queue token new FILE [--force]\n"
        "  Writes a random 64-character token readable by the current user only. Copy the same file to the\n"
        "  other machine. The token is never printed.\n";
    if (command == "bundle") return
        "dynsyslab-cli queue bundle create --output ZIP [--bin-dir DIR]   zip of this build (default: this bin)\n"
        "dynsyslab-cli queue bundle stage-tools --repo DIR [--bin-dir DIR]  copy the remote_ok tools into BIN/tool-repo\n"
        "dynsyslab-cli queue bundle verify ZIP|DIR [--sha256 HEX]         exit code 4 when not intact\n"
        "dynsyslab-cli queue bundle script --coordinator HOST:PORT --token-file FILE [--workers N] [--scratch DIR]\n"
        "      [--output FILE]   the PowerShell bootstrap for the worker machine\n";
    return
        "dynsyslab-cli queue hosts --archive-root ROOT                 hosts seen, policy, running leases\n"
        "dynsyslab-cli queue host drain|revoke|allow HOST --archive-root ROOT\n"
        "  drain: no new leases, running ones finish; revoke: refuse the host and requeue its leases now;\n"
        "  allow: lease to it again.\n";
}

int coordinator(const Arguments& args, const Options& options) {
    const auto action = options.operands.empty() ? std::string("start") : options.operands.front();
    if (action == "status") { print(remoteCoordinatorStatus(args.archiveRoot)); return 0; }
    if (action == "stop") { print(requestRemoteCoordinatorStop(args.archiveRoot)); return 0; }
    if (action != "start") throw std::invalid_argument("queue coordinator takes start, status or stop");
    (void)dynsyslab::core::prepareOutputDirectory(args.archiveRoot, "--archive-root");
    RemoteCoordinatorOptions settings;
    settings.archiveRoot = args.archiveRoot;
    settings.listen = options.required("--listen");
    settings.tokenFile = fs::u8path(options.required("--token-file"));
    settings.binDir = fs::u8path(options.text("--bin-dir"));
    settings.leaseSeconds = options.number("--lease-seconds", kRemoteLeaseSeconds);
    settings.heartbeatSeconds = options.number("--heartbeat-seconds", 20.0);
    settings.genericJobSlots = options.count("--job-slots", settings.genericJobSlots);
    // One scheduler per archive root: a remote lease is a claim of the root's scheduler. Standalone, the
    // coordinator is that scheduler (with no local workers); otherwise the running one must serve it.
    auto lease = SchedulerLease::acquire(args.archiveRoot);
    if (!lease) {
        print(json::Value::Object{{"schema", "dynsyslab.remote-cli/v1"}, {"operation", "coordinator"},
            {"started", false}, {"reason", "a scheduler already serves this archive root"},
            {"remedy", "serve remote workers from it: start it as `queue serve --coordinator-listen ADDRESS:PORT"
                       " --token-file FILE` (or stop it and run `queue coordinator` again)"},
            {"scheduler", schedulerInfo(args.archiveRoot)}});
        return 3;
    }
    lease->publish(0, {});
    const auto database = args.archiveRoot / L"job_manager" / L"state.sqlite";
    settings.stewardHook = [&lease, database] {
        lease->heartbeat();
        dynsyslab::core::JobStore store(database);
        (void)store.recoverOrphans();  // jobs of a crashed earlier scheduler on this machine
    };
    catchInterrupt();
    RemoteCoordinator server(settings);
    print(json::Value::Object{{"schema", "dynsyslab.remote-cli/v1"}, {"operation", "coordinator"}, {"state", "ready"},
        {"listen", settings.listen}, {"port", static_cast<double>(server.port())},
        {"archive_root", fs::absolute(args.archiveRoot).generic_u8string()},
        {"build", server.status().at("build")}});
    while (!interrupted && !server.stopRequested()) std::this_thread::sleep_for(std::chrono::milliseconds(500));
    auto status = server.status();
    server.stop();
    status.at("state") = "stopped";
    print(status);
    return 0;
}

int worker(const Options& options) {
    const auto action = options.operands.empty() ? std::string("start") : options.operands.front();
    const auto scratch = fs::u8path(options.required("--scratch"));
    if (action == "status") { print(remoteWorkerStatus(scratch)); return 0; }
    if (action == "stop") { print(requestRemoteWorkerStop(scratch, options.flags.count("--now") != 0)); return 0; }
    if (action != "start") throw std::invalid_argument("queue worker takes start, status or stop");
    RemoteWorkerOptions settings;
    settings.coordinator = options.required("--coordinator");
    settings.tokenFile = fs::u8path(options.required("--token-file"));
    settings.scratch = scratch;
    settings.workers = std::max<std::size_t>(1, options.count("--workers", 1));
    settings.hostName = options.text("--host-name");
    settings.limits = {options.count("--max-threads", 0),
                       static_cast<std::size_t>(options.number("--max-memory-mib", 0.0) * 1024.0 * 1024.0)};
    settings.maxJobs = options.count("--max-jobs", 0);
    settings.idleExitSeconds = options.number("--idle-exit", -1.0);
    settings.pollSeconds = options.number("--poll-seconds", 5.0);
    settings.toolRepo = fs::u8path(options.text("--repo"));
    settings.cliPath = fs::u8path(options.text("--cli"));
    settings.genericJobs = options.text("--generic-jobs", "on") != "off";
    catchInterrupt();
    print(json::Value::Object{{"schema", "dynsyslab.remote-cli/v1"}, {"operation", "worker"}, {"state", "starting"},
        {"coordinator", settings.coordinator}, {"workers", static_cast<double>(settings.workers)},
        {"scratch", fs::absolute(scratch).generic_u8string()}});
    try {
        print(runRemoteWorker(settings, [] { return interrupted.load(); }));
    } catch (const RemoteRefused& refused) {
        print(json::Value::Object{{"schema", "dynsyslab.remote-cli/v1"}, {"operation", "worker"}, {"state", "refused"},
            {"error", refused.what()}, {"remedy", refused.detail().at("remedy")}});
        return 5;
    }
    return 0;
}

int bundle(const Arguments& args, const Options& options) {
    const auto action = options.operands.empty() ? std::string() : options.operands.front();
    if (action == "create") {
        if (args.output.empty()) throw std::invalid_argument("queue bundle create needs --output ZIP");
        const auto bin = options.text("--bin-dir").empty() ? executableDirectory() : fs::u8path(options.text("--bin-dir"));
        print(createRemoteBundle(bin, args.output));
        return 0;
    }
    if (action == "stage-tools") {
        const auto bin = options.text("--bin-dir").empty() ? executableDirectory() : fs::u8path(options.text("--bin-dir"));
        if (options.text("--repo").empty()) throw std::invalid_argument("queue bundle stage-tools needs --repo DIR");
        print(stageRemoteToolRepo(fs::u8path(options.text("--repo")), bin));
        return 0;
    }
    if (action == "verify") {
        if (options.operands.size() < 2) throw std::invalid_argument("queue bundle verify needs a zip or a folder");
        const auto report = verifyRemoteBundle(fs::u8path(options.operands[1]), options.text("--sha256"));
        print(report);
        return report.at("ok").boolean() ? 0 : 4;
    }
    if (action == "script") {
        const auto script = remoteBootstrapScript(options.required("--coordinator"), options.required("--token-file"),
            std::max<std::size_t>(1, options.count("--workers", 1)),
            options.text("--scratch", "C:\\DynSysLabRemote\\scratch"));
        if (args.output.empty()) {
            print(json::Value::Object{{"schema", "dynsyslab.remote-bootstrap/v1"}, {"script", script}});
            return 0;
        }
        { std::ofstream out(args.output, std::ios::binary | std::ios::trunc); out << script; }
        print(json::Value::Object{{"schema", "dynsyslab.remote-bootstrap/v1"}, {"path", fs::absolute(args.output).generic_u8string()}});
        return 0;
    }
    throw std::invalid_argument("queue bundle takes create, stage-tools, verify or script");
}

}  // namespace

bool isRemoteCommand(const Arguments& args) {
    return args.positional.size() >= 2 && args.positional[0] == L"queue" && kCommands.count(narrow(args.positional[1]));
}

int remoteCommand(const Arguments& args) {
    const auto command = narrow(args.positional[1]);
    if (args.help) { std::cout << helpText(command); return 0; }
    if (command == "rjob") return remoteJobCommand(args);
    const Options options(args, 2);
    if (command == "coordinator") return coordinator(args, options);
    if (command == "worker") return worker(options);
    if (command == "bundle") return bundle(args, options);
    if (command == "token") {
        if (options.operands.size() != 2 || options.operands[0] != "new")
            throw std::invalid_argument("usage: queue token new FILE [--force]");
        print(newRemoteToken(fs::u8path(options.operands[1]), options.flags.count("--force") != 0));
        return 0;
    }
    if (command == "hosts") { print(remoteHosts(args.archiveRoot)); return 0; }
    if (options.operands.size() != 2) throw std::invalid_argument("usage: queue host drain|revoke|allow HOST");
    const auto& action = options.operands[0];
    const std::string policy = action == "drain" ? "drain" : action == "revoke" ? "revoked" : action == "allow" ? "active" : "";
    if (policy.empty()) throw std::invalid_argument("queue host takes drain, revoke or allow");
    print(setRemoteHostPolicy(args.archiveRoot, options.operands[1], policy));
    return 0;
}

std::shared_ptr<RemoteCoordinator> startEmbeddedCoordinator(const fs::path& archiveRoot, const std::string& listen,
                                                            const std::string& tokenFile) {
    if (listen.empty()) return nullptr;
    if (tokenFile.empty()) throw std::invalid_argument("--coordinator-listen needs --token-file");
    RemoteCoordinatorOptions settings;
    settings.archiveRoot = archiveRoot;
    settings.listen = listen;
    settings.tokenFile = fs::u8path(tokenFile);
    auto server = std::make_shared<RemoteCoordinator>(settings);
    std::cerr << "remote coordinator listening on " << listen << " (port " << server->port() << ")\n";
    return server;
}

}  // namespace dynsyslab::cli
