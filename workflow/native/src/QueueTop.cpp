// `queue top` / `sweep queue`: what the scheduler is doing, per campaign (QueueControl.hpp).
#include <dynsyslab/workflow/QueueControl.hpp>

#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/JobStore.hpp>

#include <algorithm>
#include <cstdio>
#include <map>
#include <optional>
#include <tuple>
#include <sstream>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;

struct Waiting {
    std::map<std::string, double> reasons;
    std::map<std::string, double> dependencyStates;  // status of the jobs waited on
};

std::string campaignOf(const std::string& arrayId) {
    return arrayId.rfind("array-", 0) == 0 ? arrayId.substr(6) : arrayId;
}

std::string duration(double seconds) {
    if (seconds < 0.0) return "-";
    char text[32];
    if (seconds < 3600.0) std::snprintf(text, sizeof(text), "%.0fm", seconds / 60.0);
    else if (seconds < 86400.0) std::snprintf(text, sizeof(text), "%.1fh", seconds / 3600.0);
    else std::snprintf(text, sizeof(text), "%.1fd", seconds / 86400.0);
    return text;
}

}  // namespace

json::Value queueTop(const fs::path& root) {
    const auto database = root / L"job_manager" / L"state.sqlite";
    core::JobStore store(database);
    core::CampaignRegistry registry(database);
    std::map<std::string, std::string> duplicateOf;
    for (const auto& item : registry.duplicates()) duplicateOf[item.campaignId] = item.keptId;
    std::map<std::string, Waiting> waiting;
    for (const auto& item : store.readiness()) {
        auto& entry = waiting[item.job.arrayId];
        entry.reasons[core::jobWaitName(item.wait)] += 1.0;
        if (item.wait == core::JobWait::dependency && !item.detail.empty()) {
            const auto state = store.state(item.detail);
            entry.dependencyStates[state ? core::jobStatusName(state->first) : "missing"] += 1.0;
        }
    }
    json::Value::Array campaigns;
    double running = 0.0, queued = 0.0, rate = 0.0;
    for (const auto& counts : store.arrayCounts()) {
        const auto id = campaignOf(counts.arrayId);
        const auto plan = counts.arrayId.empty() ? std::nullopt : registry.plan(id);
        const auto& wait = waiting[counts.arrayId];
        const double unfinished = static_cast<double>(counts.queued + counts.running + counts.paused + counts.reserved);
        const double perHour = static_cast<double>(counts.completedLastHour);
        const double perHourRecent = 6.0 * static_cast<double>(counts.completedLast10Minutes);
        const double useRate = perHour > 0.0 ? perHour : perHourRecent;
        const auto ready = wait.reasons.count("ready") ? wait.reasons.at("ready") : 0.0;
        std::string state = counts.running ? "running" : ready > 0.0 ? "ready" : counts.queued ? "waiting"
            : counts.paused ? "paused" : (counts.failed || counts.blocked) ? "failed"
            : counts.completed && !counts.cancelled ? "completed" : counts.cancelled ? "cancelled" : "idle";
        json::Value::Object reasons, dependencies;
        for (const auto& [name, count] : wait.reasons) reasons[name] = count;
        for (const auto& [name, count] : wait.dependencyStates) dependencies[name] = count;
        json::Value::Object item{{"campaign_id", counts.arrayId.empty() ? std::string("(no campaign)") : id},
            {"label", plan ? plan->label : std::string{}}, {"kind", plan ? plan->kind : std::string{}},
            {"state", state}, {"running", static_cast<double>(counts.running)},
            {"queued", static_cast<double>(counts.queued)}, {"waiting", json::Value(std::move(reasons))},
            {"waiting_on_jobs", json::Value(std::move(dependencies))},
            {"blocked", static_cast<double>(counts.blocked)}, {"failed", static_cast<double>(counts.failed)},
            {"paused", static_cast<double>(counts.paused)}, {"quarantined", static_cast<double>(counts.quarantined)},
            {"reserved", static_cast<double>(counts.reserved)}, {"completed", static_cast<double>(counts.completed)},
            {"cancelled", static_cast<double>(counts.cancelled)},
            {"throughput_per_hour", json::Value::Object{{"last_10_minutes", perHourRecent}, {"last_hour", perHour}}},
            {"eta_seconds", useRate > 0.0 && unfinished > 0.0 ? json::Value(unfinished / useRate * 3600.0) : json::Value()}};
        if (duplicateOf.count(id)) item["duplicate_of"] = duplicateOf.at(id);
        running += static_cast<double>(counts.running);
        queued += static_cast<double>(counts.queued);
        rate += useRate;
        campaigns.emplace_back(std::move(item));
    }
    // Active first (most running, then most queued), then by id: a stable order between refreshes.
    std::stable_sort(campaigns.begin(), campaigns.end(), [](const json::Value& a, const json::Value& b) {
        const auto key = [](const json::Value& v) {
            return std::make_tuple(-v.at("running").number(), -v.at("queued").number(), v.at("campaign_id").string());
        };
        return key(a) < key(b);
    });
    return json::Value::Object{{"schema", "dynsyslab.queue-top/v1"}, {"scheduler", schedulerInfo(root)},
        {"totals", json::Value::Object{{"running", running}, {"queued", queued}, {"throughput_per_hour", rate}}},
        {"campaigns", json::Value(std::move(campaigns))}};
}

std::string queueTopText(const json::Value& top) {
    std::ostringstream out;
    const auto& scheduler = top.at("scheduler");
    if (scheduler.at("alive").boolean())
        out << "scheduler: pid " << static_cast<long long>(scheduler.at("process_id").number()) << " on "
            << scheduler.at("host").string() << ", " << static_cast<long long>(scheduler.at("workers").number())
            << " workers, heartbeat " << static_cast<long long>(scheduler.at("heartbeat_age_seconds").number())
            << " s ago\n";
    else out << "scheduler: not running (start one with `queue serve` or `sweep submit --detach`)\n";
    char line[256];
    std::snprintf(line, sizeof(line), "%-17s %-24s %-9s %4s %5s %5s %5s %5s %5s %5s %7s %7s %6s\n", "CAMPAIGN", "LABEL",
                  "STATE", "RUN", "READY", "DEP", "RETRY", "BLOCK", "FAIL", "PAUSE", "DONE", "JOBS/H", "ETA");
    out << line;
    std::size_t finished = 0;
    for (const auto& item : top.at("campaigns").array()) {
        const auto state = item.at("state").string();
        if (state == "completed" || state == "cancelled" || state == "idle") { ++finished; continue; }
        const auto reason = [&](const char* name) { return item.at("waiting").at(name).number(0.0); };
        auto label = item.at("label").string();
        if (!item.at("duplicate_of").isNull()) label = "dup:" + label;
        if (label.size() > 24) label = label.substr(0, 23) + "~";
        const double eta = item.at("eta_seconds").isNull() ? -1.0 : item.at("eta_seconds").number();
        std::snprintf(line, sizeof(line), "%-17s %-24s %-9s %4.0f %5.0f %5.0f %5.0f %5.0f %5.0f %5.0f %7.0f %7.1f %6s\n",
            item.at("campaign_id").string().substr(0, 17).c_str(), label.c_str(), state.c_str(), item.at("running").number(),
            reason("ready"), reason("dependency"), reason("backoff"), item.at("blocked").number(),
            item.at("failed").number(), item.at("paused").number(), item.at("completed").number(),
            item.at("throughput_per_hour").at("last_hour").number(), duration(eta).c_str());
        out << line;
    }
    out << finished << " finished campaigns not shown; totals: " << top.at("totals").at("running").number()
        << " running, " << top.at("totals").at("queued").number() << " queued\n";
    return out.str();
}

}  // namespace dynsyslab::workflow
