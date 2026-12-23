// Running chunk jobs and sweep progress from status files (SweepActivity.hpp).
#include "SweepActivity.hpp"
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "Sweep3D.hpp"
#include "DocumentPayload.hpp"

#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <set>
#include <map>
#include <numeric>

namespace dsl {
namespace {
namespace json = dynsyslab::core::json;
namespace fs = std::filesystem;

constexpr double kStaleSeconds = 120.0;   // the queue's own rule for a remote worker's heartbeat

void accumulateEta(SweepFigure::SweepEta& eta, const SweepFigure::SweepRun& run) {
    if (!run.workers) return;
    ++eta.active;
    if (!std::isfinite(run.eta) || run.eta < 0) return;
    // Each sweep's estimate already reflects its observed rate while other
    // work runs. Use the latest estimated finish across the concurrent sweeps.
    eta.seconds = std::max(eta.seconds, run.eta);
    ++eta.estimated;
}

std::string axisKey(const json::Value& status) {
    const auto& sweep = status.at("sweep");
    const auto& axes = sweep.at("axes").array();
    if (axes.empty()) return {};
    return axes.front().at("path").string() + "|" + std::to_string(sweep.at("value_component").number(0.0));
}

std::string lower(std::string text) {
    for (auto& c : text) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return text;
}

// Seconds since an ISO-8601 UTC time "YYYY-MM-DDTHH:MM:SSZ", or -1. A worker whose status writer has
// stopped too (a suspended sweep) keeps its last heartbeat_age_seconds; the time itself keeps ageing.
double ageOf(const std::string& utc) {
    std::tm t{};
    if (std::sscanf(utc.c_str(), "%d-%d-%dT%d:%d:%d", &t.tm_year, &t.tm_mon, &t.tm_mday, &t.tm_hour, &t.tm_min, &t.tm_sec) != 6)
        return -1.0;
    t.tm_year -= 1900; t.tm_mon -= 1;
    const auto when = _mkgmtime(&t);
    if (when < 0) return -1.0;
    const auto now = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
    return std::max(0.0, std::difftime(now, when));
}

// A worker's identity: one queue worker name may run several processes (one per sweep server).
std::string workerName(const json::Value& worker) {
    const auto pid = static_cast<long long>(worker.at("process_id").number(0.0));
    return worker.at("worker").string() + (pid > 0 ? " (pid " + std::to_string(pid) + ")" : std::string());
}

std::string minutes(double seconds) {
    return std::to_string(std::max(1LL, static_cast<long long>(std::llround(seconds / 60.0)))) + " min";
}

// A worker's status text, including healthy retries. Local: the process is gone (the queue requeues the
// orphan) or alive with a stale heartbeat (suspended or hung). Remote: only the heartbeat is known.
std::string workerStatus(const json::Value& worker, bool remote, double age) {
    const bool alive = worker.at("alive").boolean(false);
    if (remote && (!alive || age > kStaleSeconds)) return "Remote heartbeat overdue (" + minutes(std::max(age, 0.0)) + ")";
    if (!alive) return "Worker exited";
    if (age > kStaleSeconds) return "Heartbeat overdue (" + minutes(age) + ")";

    return {};
}

// One status file: its running chunks as strips over the first axis, and the sweep's progress.
using RemoteWorkers = std::map<std::string, json::Value::Array>;

RemoteWorkers readRemoteWorkers(const fs::path& database) {
    const dynsyslab::core::JobStore store(database);
    const dynsyslab::core::CampaignRegistry registry(database);
    std::map<std::string, std::map<std::string, dynsyslab::core::CampaignChunkRecord>> chunks;
    RemoteWorkers workers;
    for (const auto& job : store.remoteLeases()) {
        if (job.arrayId.rfind("array-", 0) != 0) continue;
        const auto id = job.arrayId.substr(6);
        auto [known, inserted] = chunks.try_emplace(id);
        if (inserted) for (const auto& chunk : registry.chunks(id))
            known->second.emplace(chunk.jobId, chunk);
        const auto chunk = known->second.find(job.id);
        if (chunk == known->second.end() || !chunk->second.pointCount) continue;
        const auto first = static_cast<double>(chunk->second.firstPoint);
        const auto count = static_cast<double>(chunk->second.pointCount);
        const double age = ageOf(job.updatedUtc);
        workers[id].emplace_back(json::Value::Object{{"job_id", job.id}, {"host", job.host},
            {"worker", job.worker}, {"heartbeat_utc", job.updatedUtc}, {"alive", age >= 0 && age <= kStaleSeconds},
            {"chunk", json::Value::Array{first, first + count - 1}}, {"point_count", count},
            {"points_done", std::clamp(job.progress, 0.0, 1.0) * count},
            {"attempts", double(job.attempts)}, {"retry_limit", double(job.retryLimit)}});
    }
    return workers;
}

json::Value withCurrentLeases(json::Value status, const RemoteWorkers& workers) {
    auto& list = status.at("workers").array();
    list.erase(std::remove_if(list.begin(), list.end(), [](const auto& worker) {
        return worker.at("worker").string().rfind("remote:", 0) == 0;
    }), list.end());
    const auto found = workers.find(status.at("sweep_id").string());
    if (found != workers.end()) {
        list.insert(list.end(), found->second.begin(), found->second.end());
        status.at("state") = "running";
    } else if (list.empty() && (status.at("state").string() == "running" || status.at("state").string() == "stalled")) {
        status.at("state") = "queued";
    }
    return status;
}

std::vector<std::pair<double, double>> publishedRanges(const json::Value& status, const std::vector<double>& x) {
    using Range = std::pair<std::size_t, std::size_t>;
    const auto n = x.size();
    const double totalValue = status.at("points").at("total").number(static_cast<double>(n));
    if (!(totalValue >= n && totalValue <= 1e9)) return {};
    const auto total = static_cast<std::size_t>(totalValue);
    std::vector<Range> ranges;
    for (const auto& file : status.at("results").array()) {
        const auto name = fs::u8path(file.string()).filename().u8string();
        if (const auto range = dynsyslab::core::parseSweepChunkFileName(name))
            if (range->first < total && range->second >= range->first)
                ranges.emplace_back(range->first, std::min(range->second, total - 1) + 1);
    }
    std::sort(ranges.begin(), ranges.end());
    std::vector<long> difference(n + 1);
    const auto mark = [&](std::size_t first, std::size_t last) { ++difference[first]; --difference[last]; };
    for (std::size_t i = 0; i < ranges.size();) {
        auto [first, last] = ranges[i];
        for (++i; i < ranges.size() && ranges[i].first <= last; ++i) last = std::max(last, ranges[i].second);
        if (first / n == (last - 1) / n) mark(first % n, (last - 1) % n + 1);
        else {
            mark(first % n, n);
            mark(0, (last - 1) % n + 1);
            const auto full = static_cast<long>((last - 1) / n - first / n - 1);
            difference.front() += full;
            difference.back() -= full;
        }
    }
    std::partial_sum(difference.begin(), difference.end(), difference.begin());
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](auto a, auto b) { return x[a] < x[b]; });
    const auto edge = [&](std::size_t k) {
        if (n == 1) return x.front();
        if (k == 0) return x[order[0]] - (x[order[1]] - x[order[0]]) / 2;
        if (k == n) return x[order[n-1]] + (x[order[n-1]] - x[order[n-2]]) / 2;
        return (x[order[k-1]] + x[order[k]]) / 2;
    };
    const auto done = [&](std::size_t i) {
        const auto point = order[i];
        return difference[point] >= static_cast<long>((total - 1 - point) / n + 1);
    };
    std::vector<std::pair<double, double>> published;
    for (std::size_t i = 0; i < n;) {
        if (!done(i)) { ++i; continue; }
        const auto first = i;
        while (++i < n && done(i)) {}
        published.emplace_back(edge(first), edge(i));
    }
    return published;
}

void addStatus(Figure& figure, const json::Value& status, const std::string& localHost,
               const dynsyslab::core::CampaignRegistry* registry,
               const dynsyslab::core::JobArrayCounts* counts) {
    const auto& points = status.at("points");
    const double total = points.at("total").number();
    const double published = points.at("done").number();
    const auto state = status.at("state").string();
    // A superseded array can retain failed attempts even after another
    // sweep published every point it needed. The archive establishes completion.
    if (state == "completed" && total > 0 && published >= total) return;
    const auto& workers = status.at("workers").array();
    const bool paused = counts && counts->paused && !counts->queued && !counts->running;
    const auto stopped = counts ? counts->failed + counts->quarantined : 0;
    // Every submitted chunk is done but the plan has more: the submission was cut short (SweepStatus.cpp).
    const bool unsubmitted = workers.empty() && state == "incomplete";
    if (workers.empty() && !paused && !stopped &&
        !unsubmitted && state != "queued" && state != "running" && state != "stalled") return;
    const auto& axes = status.at("sweep").at("axes").array();
    if (axes.empty()) return;
    const auto& axis = axes.front();
    const double first = axis.at("first").number(0.0), last = axis.at("last").number(1.0);
    const auto n = static_cast<std::size_t>(std::clamp(axis.at("points").number(1.0), 1.0, 1e6));
    const double step = n > 1 ? (last - first) / static_cast<double>(n - 1) : 0.0;
    const double half = std::abs(step) / 2;   // a point's strip reaches halfway to its neighbours
    const auto sweepId = status.at("sweep_id").string();
    const auto label = status.at("label").string(sweepId);
    std::vector<double> coordinates(n);
    for (std::size_t i = 0; i < n; ++i) coordinates[i] = first + step * static_cast<double>(i);
    if (registry) if (const auto plan = registry->plan(sweepId)) {
        const auto manifest = json::parse(plan->planJson);
        const auto& planAxes = manifest.at("campaign").at("axes").array();
        if (!planAxes.empty()) {
            const auto& values = planAxes.front().at("values").array();
            if (values.size() == n) for (std::size_t i = 0; i < n; ++i) coordinates[i] = values[i].number(coordinates[i]);
        }
    }
    const auto [min, max] = std::minmax_element(coordinates.begin(), coordinates.end());
    // Seconds per point and worker, from the sweep's mean rate (ETA of a running chunk).
    std::size_t alive = 0, failed = 0;
    std::set<std::string> names;
    const auto heartbeatAge = [](const json::Value& worker) {
        return std::max(worker.at("heartbeat_age_seconds").number(-1.0), ageOf(worker.at("heartbeat_utc").string()));
    };
    for (const auto& worker : workers)
        if (worker.at("alive").boolean(false) && heartbeatAge(worker) <= kStaleSeconds) {
            ++alive;
            names.insert(worker.at("host").string() + "#" + workerName(worker));
        }
    const double computed = status.at("orbits").at("computed").number(0.0);
    const double perPoint = computed > 0 ? status.at("elapsed_seconds").number(0.0) * std::max<std::size_t>(1, alive) / computed : -1.0;
    for (const auto& worker : workers) {
        const auto& chunk = worker.at("chunk").array();
        if (chunk.size() != 2) continue;
        const auto a = static_cast<std::size_t>(chunk[0].number()), b = static_cast<std::size_t>(chunk[1].number());
        const std::size_t i0 = a % n, i1 = b % n;
        SweepFigure::SweepJob job;
        job.sweepId = sweepId;
        if (b < a || b - a + 1 >= n || i1 < i0) { job.x0 = *min - half; job.x1 = *max + half; }
        else {
            const auto interval = std::minmax_element(coordinates.begin() + i0, coordinates.begin() + i1 + 1);
            job.x0 = *interval.first - half; job.x1 = *interval.second + half;
        }
        const double count = std::max(1.0, worker.at("point_count").number(1.0));
        const double done = worker.at("points_done").number(0.0) + worker.at("current_point_fraction").number(0.0);
        job.fraction = std::clamp(done / count, 0.0, 1.0);
        job.eta = perPoint > 0 ? (count - done) * perPoint : -1.0;
        job.alive = worker.at("alive").boolean(false);
        job.worker = workerName(worker);
        const auto host = worker.at("host").string();
        const bool remote = !host.empty() && !localHost.empty() && lower(host) != lower(localHost);
        if (remote) job.host = host;
        const double age = heartbeatAge(worker);
        job.status = workerStatus(worker, remote, age);
        job.failed = !job.alive || age > kStaleSeconds;
        job.alive = !job.failed;
        if (job.alive) {
            if (job.fraction >= 1.0) job.status = "Publishing";
            const auto attempts = static_cast<long long>(worker.at("attempts").number(1.0));
            if (attempts > 1) {
                const auto nominalTotal = static_cast<long long>(worker.at("retry_limit").number(2.0)) + 1;
                if (!job.status.empty()) job.status += " · ";
                job.status += "Attempt " + std::to_string(attempts);
                if (attempts <= nominalTotal) job.status += " of " + std::to_string(nominalTotal);
            }
        }
        failed += job.failed ? 1 : 0;
        figure.sweep().sweepJobs.push_back(job);
    }
    SweepFigure::SweepRun run;
    run.label = label;
    run.sweepId = sweepId;
    run.fraction = total > 0 ? published / total : 0.0;
    run.eta = status.at("eta_seconds").number(-1.0);
    run.chunks = workers.size();
    if (counts) run.priority = counts->pendingPriority.value_or(0);
    run.workers = names.size();
    run.x0 = *min - half; run.x1 = *max + half;
    run.published = publishedRanges(status, coordinates);
    if (failed + stopped) {
        const auto attention = failed + stopped;
        run.status = std::to_string(attention) + (attention == 1 ? " chunk needs attention" : " chunks need attention");
    }
    else if (paused) { run.status = "paused"; run.eta = -1.0; }
    else if (unsubmitted) {
        run.status = "stopped: " + std::to_string(static_cast<long long>(total - published)) + " points not submitted";
        run.eta = -1.0;
    }
    else if (state == "stalled") run.status = "stalled";
    else if (state == "queued") run.status = "queued";
    figure.sweep().sweepRuns.push_back(run);
}

}  // namespace

void addSweepActivitySnapshot(Figure& figure, const json::Value& status, const fs::path& root) {
    if (!root.empty()) figure.sweep().sweepQueueDatabase = (root / L"job_manager" / L"state.sqlite").u8string();
    try {
        addStatus(figure, status, dynsyslab::core::currentHost(), nullptr, nullptr);
        for (const auto& run : figure.sweep().sweepRuns) accumulateEta(figure.sweep().sweepPageEta, run);
        figure.sweep().sweepSystemEta = figure.sweep().sweepPageEta;
    } catch (const std::exception&) {}
}

void addSweepActivity(Figure& figure, const json::Value& status, const fs::path& root, bool group,
                      const std::string& localHost, const SweepSheetCatalog* sheet, bool allSheets,
                      SweepSchedulerSnapshot* scheduler) {
    try {
        figure.sweep().sweepPageEta = {};
        figure.sweep().sweepSystemEta = {};
        const auto host = localHost.empty() ? dynsyslab::core::currentHost() : localHost;
        std::optional<RemoteWorkers> live;
        std::map<std::string, dynsyslab::core::JobArrayCounts> counts;
        std::optional<dynsyslab::core::CampaignRegistry> registry;
        const auto database = root / L"job_manager" / L"state.sqlite";
        if (!root.empty() && fs::is_regular_file(database)) {
            figure.sweep().sweepQueueDatabase = database.u8string();
            try { live = readRemoteWorkers(database); } catch (const std::exception&) {}
            try { registry.emplace(database); } catch (const std::exception&) {}
            try {
                const dynsyslab::core::JobStore store(database);
                for (auto& array : store.arrayCounts()) counts.emplace(array.arrayId, std::move(array));
            } catch (const std::exception&) {}
        }
        const auto add = [&](Figure& target, const json::Value& document) {
            const auto array = counts.find("array-" + document.at("sweep_id").string());
            addStatus(target, live ? withCurrentLeases(document, *live) : document, host,
                registry ? &*registry : nullptr, array == counts.end() ? nullptr : &array->second);
        };
        const auto observe = [&](const json::Value& document) {
            if (!scheduler) return;
            const auto id = document.at("sweep_id").string();
            if (id.empty()) return;
            auto& entry = scheduler->sweeps[id];
            entry.label = document.at("label").string(id);
            entry.state = document.at("state").string();
            const auto& points = document.at("points");
            entry.publishedPoints = static_cast<std::size_t>(std::max(0., points.at("done").number()));
            entry.totalPoints = static_cast<std::size_t>(std::max(0., points.at("total").number()));
            entry.publishedChunks = static_cast<std::size_t>(std::max(0., document.at("chunks").at("done").number()));
            const auto track = [&](const json::Value& worker) {
                const auto age = std::max(worker.at("heartbeat_age_seconds").number(-1.0),
                    ageOf(worker.at("heartbeat_utc").string()));
                if (!worker.at("alive").boolean(false) || age > kStaleSeconds) return;
                ++entry.running;
                const double total = worker.at("point_count").number();
                const double done = worker.at("points_done").number() + worker.at("current_point_fraction").number();
                if (total > 0 && done >= total) ++entry.publishing;
                const auto job = worker.at("job_id").string();
                const double attempt = worker.at("attempts").number();
                if (!job.empty() && attempt > 1) entry.retryAttempts.emplace(job, static_cast<std::size_t>(attempt));
            };
            for (const auto& worker : document.at("workers").array())
                if (!live || worker.at("worker").string().rfind("remote:", 0) != 0) track(worker);
            if (live) {
                const auto leases = live->find(id);
                if (leases != live->end()) for (const auto& worker : leases->second) track(worker);
            }
            if (entry.running && entry.state != "completed") entry.state = "running";
        };
        if (root.empty()) {
            observe(status);
            add(figure, status);
            for (const auto& run : figure.sweep().sweepRuns) accumulateEta(figure.sweep().sweepPageEta, run);
            figure.sweep().sweepSystemEta = figure.sweep().sweepPageEta;
            return;
        }
        const auto anchorId = status.at("sweep_id").string();
        const auto systems = sweepSystemsBySettings(root);
        const auto anchorSystem = sweepSystemIdentifier(status, dynsyslab::core::sweepStatusPath(root, anchorId), &systems);
        const auto read = [&](const json::Value& document, const fs::path& path, bool sameAxis) {
            observe(document);
            const auto id = document.at("sweep_id").string();
            const bool anchor = id == anchorId;
            const bool onPage = anchor || (group && sameAxis
                && (!sheet || sheet->currentSweepIds.empty() || sheet->currentSweepIds.count(id))
                && (anchorSystem.empty() || sweepSystemIdentifier(document, path, &systems) == anchorSystem));
            const bool onBoard = onPage || (allSheets && sameAxis && !anchorSystem.empty()
                && sweepSystemIdentifier(document, path, &systems) == anchorSystem);
            if (onBoard) {
                const auto previous = figure.sweep().sweepRuns.size();
                add(figure, document);
                if (figure.sweep().sweepRuns.size() == previous) return;
                const auto& run = figure.sweep().sweepRuns.back();
                if (onPage) accumulateEta(figure.sweep().sweepPageEta, run);
                accumulateEta(figure.sweep().sweepSystemEta, run);
            } else if (!anchorSystem.empty() && (document.at("state").string() == "running"
                || !document.at("workers").array().empty() || (live && live->count(id)))
                && sweepSystemIdentifier(document, path, &systems) == anchorSystem) {
                Figure activity;
                add(activity, document);
                for (const auto& run : activity.sweep().sweepRuns) accumulateEta(figure.sweep().sweepSystemEta, run);
            }
        };
        const auto key = axisKey(status);
        std::error_code error;
        std::vector<fs::path> files;
        for (const auto& entry : fs::directory_iterator(root / L"sweeps", error)) files.push_back(entry.path() / L"status.json");
        std::sort(files.begin(), files.end());
        read(status, dynsyslab::core::sweepStatusPath(root, anchorId), true);
        for (const auto& file : files) {
            if (!fs::exists(file, error)) continue;
            try {
                const auto other = json::load(file.wstring());
                if (other.at("sweep_id").string() != anchorId) read(other, file, axisKey(other) == key);
            } catch (const std::exception&) {}
        }
        std::stable_partition(figure.sweep().sweepRuns.begin(), figure.sweep().sweepRuns.end(),
            [](const SweepFigure::SweepRun& run) { return run.workers > 0; });
    } catch (const std::exception&) {}
}

}  // namespace dsl
