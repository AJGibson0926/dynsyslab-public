#include "CliSweep.hpp"

#include "CliQueue.hpp"
#include "CliScheduler.hpp"

#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Experiment.hpp>
#include <dynsyslab/workflow/JobGroup.hpp>
#include <dynsyslab/workflow/Queue.hpp>
#include <dynsyslab/workflow/QueueControl.hpp>
#include <dynsyslab/workflow/Sweep.hpp>
#include <dynsyslab/workflow/SweepStarter.hpp>

#include <chrono>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#else
#include <fcntl.h>
#include <unistd.h>
#endif

namespace dynsyslab::cli {
namespace {

namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;
using dynsyslab::core::narrow;

struct Options {
    std::vector<std::string> operands;
    std::map<std::string, std::string> values;
    bool detach{false}, submit{false}, noLabels{false}, undo{false};
    Options(const Arguments& args) {
        for (std::size_t index = 2; index < args.positional.size(); ++index) {
            const auto token = narrow(args.positional[index]);
            if (token == "--detach") { detach = true; continue; }
            if (token == "--submit") { submit = true; continue; }
            if (token == "--undo") { undo = true; continue; }
            if (token == "--no-labels") { noLabels = true; continue; }
            if (token.rfind("--", 0) != 0) { operands.push_back(token); continue; }
            if (index + 1 >= args.positional.size()) throw std::invalid_argument(token + " needs a value");
            values[token] = narrow(args.positional[++index]);
        }
    }
    double number(const std::string& name, double fallback) const {
        const auto found = values.find(name);
        return found == values.end() ? fallback : std::stod(found->second);
    }
    std::size_t count(const std::string& name, std::size_t fallback) const {
        const double value = number(name, static_cast<double>(fallback));
        if (value < 0.0) throw std::invalid_argument(name + " must be nonnegative");
        return static_cast<std::size_t>(value);
    }
    const std::string& operand(const char* what) const {
        if (operands.empty()) throw std::invalid_argument(std::string("sweep needs ") + what);
        return operands.front();
    }
};

void print(const std::string& operation, json::Value payload) {
    std::cout << json::dump(json::Value(json::Value::Object{{"schema", "dynsyslab.sweep-cli/v1"},
        {"operation", operation}, {"payload", std::move(payload)}})) << std::endl;
}

json::Value loadSpec(const Arguments& args, const std::string& path) {
    std::ifstream stream(fs::u8path(path), std::ios::binary);
    if (!stream) throw std::runtime_error("unable to open " + path);
    std::ostringstream text; text << stream.rdbuf();
    return dynsyslab::workflow::applyJobInputs(
        dynsyslab::workflow::bindJobFile(json::parse(text.str()), fs::u8path(path)), args.params, args.sets);
}

// Serves the archive root's queue as its single scheduler (CliQueue.hpp schedulerServe) until the sweep is
// settled (completed, or failed with nothing left to run). When a scheduler already serves the root, it
// waits for the sweep to settle instead (attach). The stop probe reads the status at most every 3 s.
int serveSweep(const Arguments& args, const fs::path& root, const std::string& id, const Options& options) {
    std::mutex lock;
    auto lastCheck = std::chrono::steady_clock::now() - std::chrono::hours(1);
    bool settled = false;
    const auto stop = [&] {
        std::lock_guard<std::mutex> guard(lock);
        if (settled) return true;
        if (std::chrono::steady_clock::now() - lastCheck < std::chrono::seconds(3)) return false;
        lastCheck = std::chrono::steady_clock::now();
        try { settled = dynsyslab::workflow::sweepSettled(dynsyslab::workflow::refreshSweepStatus(root, id)); }
        catch (const std::exception&) {}
        return settled;
    };
    const auto scheduler = dynsyslab::workflow::schedulerInfo(root);
    if (scheduler.at("alive").boolean()) {
        const auto poll = std::chrono::duration<double>(std::max(1.0, options.number("--poll-seconds", 5.0)));
        while (!stop()) std::this_thread::sleep_for(poll);
    } else {
        (void)schedulerServe(args, id, stop);
    }
    const auto status = dynsyslab::workflow::refreshSweepStatus(root, id, true);
    print("serve", json::Value::Object{{"sweep_id", id}, {"state", status.at("state")},
        {"points", status.at("points")}, {"scheduler", dynsyslab::workflow::schedulerInfo(root)}});
    return status.at("state").string() == "completed" ? 0 : 1;
}

// Label sidecars (Lyapunov exponent, Floquet multiplier, period, bands) follow every submitted sweep as
// low-priority `sweep_labels` jobs (SWEEP_COLOURING.md, Backfill); `--no-labels` opts out. Thin client over
// submitSweepLabels, so the Viewer's Lyapunov strip fills in without a second command.
void chainLabels(const fs::path& root, json::Value& submitted, const Options& options) {
    if (options.noLabels || (submitted.at("existing").boolean() && std::as_const(submitted).at("job_ids").array().empty())) return;
    submitted.at("labels") = dynsyslab::workflow::submitSweepLabels(root, {submitted.at("sweep_id").string()}, {},
        options.count("--label-every", 8), static_cast<int>(options.number("--label-priority", -10.0)));
}

}  // namespace

int sweepCommand(const Arguments& args) {
    if (args.positional.size() < 2)
        throw std::invalid_argument("sweep requires starter, submit, refine, consolidate, plan, serve, run, status, list, points, index, index-archives, labels or clock");
    const auto operation = narrow(args.positional[1]);
    const Options options(args);
    const auto& root = args.archiveRoot;
    if (operation == "list") { print("list", dynsyslab::workflow::sweepList(root)); return 0; }
    if (operation == "status") {
        print("status", dynsyslab::workflow::sweepStatus(root, options.operand("a sweep id or status file")));
        return 0;
    }
    if (operation == "plan") {
        print("plan", dynsyslab::workflow::planSweep(root, loadSpec(args, options.operand("a spec file"))));
        return 0;
    }
    if (operation == "starter") {   // sweep starter <request.json>: the first diagram of a system (SweepStarter.hpp)
        auto request = json::load(fs::u8path(options.operand("a starter request file")).wstring());
        if (options.noLabels) request.at("labels") = false;
        print("starter", dynsyslab::workflow::submitStarterDiagram(root, request));
        return 0;
    }
    if (operation == "refine") {
        const auto path = fs::u8path(options.operand("a refinement request file"));
        auto request = json::load(path.wstring());
        request.at("labels") = options.noLabels ? json::Value(false) : json::Value(json::Value::Object{
            {"every", double(options.count("--label-every", 8))}, {"priority", options.number("--label-priority", -10.0)}});
        print("refine", dynsyslab::workflow::submitSweepRefinement(root, request));
        return 0;
    }
    if (operation == "consolidate") {
        // sweep consolidate <sweep> [--label NAME] [--undo]: one sweep to every view, its files in the combined store.
        json::Value request = json::Value::Object{{"schema", "dynsyslab.sweep-consolidate/v1"},
            {"source", dynsyslab::workflow::resolveSweepId(root, options.operand("a sweep id"))}, {"undo", options.undo}};
        if (args.importLabel != "legacy-dynbatch-import") request.at("label") = args.importLabel;  // --label
        print("consolidate", dynsyslab::workflow::consolidateSweeps(root, request));
        return 0;
    }
    if (operation == "points") {
        dynsyslab::workflow::SweepPointsQuery query;
        if (!args.auditSystems.empty()) query.system = args.auditSystems.front();
        if (const auto found = options.values.find("--settings"); found != options.values.end())
            query.settings = found->second;
        query.output = args.output;
        if (!query.output.empty() && query.settings.empty())
            throw std::invalid_argument("sweep points --output needs --settings KEY");
        print("points", dynsyslab::workflow::sweepPoints(root, query));
        return 0;
    }
    if (operation == "index") {
        // sweep index <sweep folder or status.json>... : published chunks into this root's point store.
        if (options.operands.empty()) throw std::invalid_argument("sweep index needs a sweep folder or status file");
        json::Value::Array indexed;
        for (const auto& operand : options.operands)
            indexed.push_back(dynsyslab::workflow::indexSweep(root, fs::u8path(operand)));
        print("index", json::Value::Object{{"archive_root", fs::absolute(root).generic_u8string()},
            {"sweeps", json::Value(std::move(indexed))}});
        return 0;
    }
    if (operation == "index-archives") {
        // sweep index-archives <archive.npz>... --like <sweep> [--last 1024] [--label NAME]
        const auto like = options.values.find("--like");
        if (like == options.values.end() || options.operands.empty())
            throw std::invalid_argument("sweep index-archives needs archives and --like <sweep folder or status file>");
        std::vector<fs::path> archives;
        for (const auto& operand : options.operands) archives.push_back(fs::u8path(operand));
        const auto label = args.importLabel == "legacy-dynbatch-import" ? std::string("solution archives") : args.importLabel;  // --label
        print("index-archives", dynsyslab::workflow::indexSolutionArchives(root, fs::u8path(like->second), archives,
            options.count("--last", 1024), label));
        return 0;
    }
    if (operation == "labels") {
        // sweep labels <sweep>... [--runs LABEL] [--threads N] [--submit [--every 8] [--priority -10]]: label sidecars
        // for the colour modes, now or as low-priority queue jobs that follow the sweeps (SWEEP_COLOURING.md).
        std::vector<std::string> runs;
        if (const auto found = options.values.find("--runs"); found != options.values.end()) runs.push_back(found->second);
        if (options.operands.empty() && runs.empty()) throw std::invalid_argument("sweep labels needs sweeps or --runs LABEL");
        if (options.submit)
            print("labels", dynsyslab::workflow::submitSweepLabels(root, options.operands, runs, options.count("--every", 8),
                static_cast<int>(options.number("--priority", -10.0))));
        else print("labels", dynsyslab::workflow::labelSweeps(root, options.operands, runs, options.count("--threads", 1)));
        return 0;
    }
    if (operation == "clock") {
        // sweep clock <flips and merges .json> [--sweep ID] [--key NAME] [--scale S]: the Psi-clock marks the Viewer stripes.
        const auto key = options.values.find("--key"), sweep = options.values.find("--sweep");
        print("clock", dynsyslab::workflow::writeSweepClock(root, fs::u8path(options.operand("a flips/merges file")),
            key == options.values.end() ? std::string() : key->second, options.number("--scale", 1.0),
            sweep == options.values.end() ? std::string() : sweep->second));
        return 0;
    }
    if (operation == "serve")
        return serveSweep(args, root, dynsyslab::workflow::resolveSweepId(root, options.operand("a sweep id")), options);
    if (operation == "submit" || operation == "run") {
        auto submitted = dynsyslab::workflow::submitSweep(root, loadSpec(args, options.operand("a spec file")));
        const auto id = submitted.at("sweep_id").string();
        chainLabels(root, submitted, options);
        if (operation == "run") { print("submit", submitted); return serveSweep(args, root, id, options); }
        // Only enqueued; --detach starts the root's scheduler unless one is alive.
        if (options.detach) submitted.at("server") = detachScheduler(root, options.values);
        print("submit", std::move(submitted));
        return 0;
    }
    throw std::invalid_argument("unknown sweep operation " + operation);
}

}  // namespace dynsyslab::cli
