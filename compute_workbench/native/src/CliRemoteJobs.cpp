// dynsyslab-cli queue rjob ...: generic remote jobs (docs/architecture/REMOTE_JOBS.md); every command prints JSON.
#include "CliRemote.hpp"

#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/RemoteJobs.hpp>

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

namespace dynsyslab::cli {
namespace {

namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;
using namespace dynsyslab::workflow;
using dynsyslab::core::narrow;

struct Parsed {
    std::string action;
    std::vector<std::string> operands, command;                      // command: everything after "--"
    std::map<std::string, std::vector<std::string>> values;
    std::set<std::string> flags;
    std::string one(const std::string& name, const std::string& fallback = {}) const {
        const auto found = values.find(name);
        return found == values.end() ? fallback : found->second.back();
    }
};

Parsed parse(const Arguments& args) {
    static const std::set<std::string> flagNames{"--retry", "--all"};
    Parsed parsed;
    for (std::size_t index = 2; index < args.positional.size(); ++index) {
        const auto token = narrow(args.positional[index]);
        if (token == "--") {
            for (++index; index < args.positional.size(); ++index) parsed.command.push_back(narrow(args.positional[index]));
            break;
        }
        if (token.rfind("--", 0) != 0) { (parsed.action.empty() ? parsed.action : parsed.operands.emplace_back()) = token; continue; }
        if (flagNames.count(token)) { parsed.flags.insert(token); continue; }
        if (index + 1 >= args.positional.size()) throw std::invalid_argument(token + " needs a value");
        parsed.values[token].push_back(narrow(args.positional[++index]));
    }
    return parsed;
}

std::string environment(const char* name) {
    const char* value = std::getenv(name);
    return value ? value : "";
}

fs::path home() {
    const auto profile = environment("USERPROFILE");
    return fs::u8path(profile.empty() ? environment("HOME") : profile) / ".dynsyslab";
}

RemoteJobClient clientFor(const Parsed& parsed) {
    auto coordinator = parsed.one("--coordinator", environment("DYNSYSLAB_COORDINATOR"));
    if (coordinator.empty()) {
        std::ifstream file(home() / "remote-coordinator.txt");
        std::getline(file, coordinator);
        while (!coordinator.empty() && std::isspace(static_cast<unsigned char>(coordinator.back()))) coordinator.pop_back();
    }
    if (coordinator.empty()) throw std::invalid_argument("name the coordinator: --coordinator HOST:PORT, DYNSYSLAB_COORDINATOR or ~/.dynsyslab/remote-coordinator.txt");
    auto token = parsed.one("--token-file", environment("DYNSYSLAB_TOKEN_FILE"));
    return RemoteJobClient(coordinator, token.empty() ? home() / "remote-token.txt" : fs::u8path(token));
}

void print(const json::Value& value) { std::cout << json::dump(value) << std::endl; }

const char* help() {
    return
        "dynsyslab-cli queue rjob submit [--coordinator HOST:PORT] [--token-file FILE] [--name N] [--input PATH]... [--expect PATH]...\n"
        "      [--heartbeat PATH] [--timeout S] [--threads N] [--cache-key K] [--max-input-mib M] [--host NAME] [--retry] -- OPERATION ARGS...\n"
        "  Runs OPERATION on a worker PC. OPERATION is one of `queue rjob ops`, or tool:NAME for a tools/jobs spec the worker\n"
        "  allows. Paths are relative to the current folder: --input files are sent by content hash (64 MiB each at most),\n"
        "  --expect files must come back, standard output always does. Resubmitting the same work is the same job.\n"
        "dynsyslab-cli queue rjob status ID | --all     state, host, attempt, heartbeat, cpu, exit, outputs\n"
        "dynsyslab-cli queue rjob fetch ID [--into DIR] [--path P]   downloads every output (or P), verifying SHA-256\n"
        "dynsyslab-cli queue rjob cancel ID | capacity | ops\n"
        "The coordinator and token default to DYNSYSLAB_COORDINATOR / ~/.dynsyslab/remote-coordinator.txt and\n"
        "DYNSYSLAB_TOKEN_FILE / ~/.dynsyslab/remote-token.txt.\n";
}

int submit(const Parsed& parsed) {
    if (parsed.command.empty()) throw std::invalid_argument("queue rjob submit needs `-- OPERATION ARGS...`");
    RemoteJobSpec spec;
    spec.op = parsed.command.front();
    spec.args.assign(parsed.command.begin() + 1, parsed.command.end());
    if (parsed.values.count("--expect")) spec.outputs = parsed.values.at("--expect");
    spec.heartbeat = parsed.one("--heartbeat");
    spec.cacheKey = parsed.one("--cache-key");
    if (!parsed.one("--timeout").empty()) spec.timeoutSeconds = std::stod(parsed.one("--timeout"));
    if (!parsed.one("--threads").empty()) spec.threads = static_cast<std::size_t>(std::stoul(parsed.one("--threads")));
    const double limit = std::min(kRemoteJobMaxInputBytes, std::stod(parsed.one("--max-input-mib", "32")) * 1048576.0);
    const auto base = fs::current_path();
    if (parsed.values.count("--input")) remoteJobAddInputs(spec, base, parsed.values.at("--input"), limit);
    auto answer = clientFor(parsed).submit(spec, parsed.one("--name"), base, parsed.flags.count("--retry") != 0, parsed.one("--host"));
    print(answer);
    return 0;
}

int fetch(const Parsed& parsed) {
    if (parsed.operands.size() != 1) throw std::invalid_argument("usage: queue rjob fetch ID [--into DIR] [--path P]");
    const auto client = clientFor(parsed);
    const auto into = fs::u8path(parsed.one("--into", "."));
    json::Value::Array done;
    if (!parsed.one("--path").empty()) done.push_back(client.fetch(parsed.operands[0], parsed.one("--path"), into));
    else {
        const auto state = client.status(parsed.operands[0]);   // a named value: the loop must not read a destroyed temporary
        for (const auto& item : state.at("outputs").array())
            done.push_back(client.fetch(parsed.operands[0], item.at("path").string(), into));
    }
    print(json::Value::Object{{"schema", "dynsyslab.remote-job-fetch/v1"}, {"fetched", json::Value(std::move(done))}});
    return 0;
}

}  // namespace

int remoteJobCommand(const Arguments& args) {
    if (args.help) { std::cout << help(); return 0; }
    const auto parsed = parse(args);
    if (parsed.action == "ops") {
        json::Value::Array operations;
        for (const auto& item : remoteJobOperations()) operations.emplace_back(item);
        print(json::Value::Object{{"schema", "dynsyslab.remote-job-ops/v1"}, {"operations", json::Value(std::move(operations))},
                                  {"tools", "tool:NAME runs tools/jobs/NAME.json on a worker started with --repo, only when that spec has remote_ok:true"}});
        return 0;
    }
    if (parsed.action == "submit") return submit(parsed);
    if (parsed.action == "fetch") return fetch(parsed);
    const auto client = clientFor(parsed);
    if (parsed.action == "capacity") { print(client.capacity()); return 0; }
    if (parsed.action == "status" && parsed.flags.count("--all")) { print(client.list()); return 0; }
    if ((parsed.action == "status" || parsed.action == "cancel") && parsed.operands.size() == 1) {
        print(parsed.action == "status" ? client.status(parsed.operands[0]) : client.cancel(parsed.operands[0]));
        return 0;
    }
    std::cout << help();
    return 2;
}

}  // namespace dynsyslab::cli
