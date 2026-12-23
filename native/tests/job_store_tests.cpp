#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/JobStore.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>

#include <sqlite3.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <thread>

namespace {
using dynsyslab::core::DependencyCondition;
using dynsyslab::core::JobStatus;
using dynsyslab::core::JobStore;
using dynsyslab::core::JobSubmission;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

JobSubmission job(const std::string& label) {
    JobSubmission result;
    result.label = label; result.kind = "solve"; result.manifestJson = "{\"label\":\"" + label + "\"}";
    return result;
}

void basics(JobStore& store) {
    const auto id = store.submit("test", "solve", "{\"kind\":\"solve\"}");
    require(store.find(id)->status == JobStatus::queued, "queued job");
    const auto claimed = store.claimNext("test-worker");
    require(claimed && claimed->id == id && claimed->attempts == 1, "atomic claim");
    store.updateProgress(id, 0.5, "halfway");
    require(store.find(id)->progress == 0.5, "progress update");
    store.complete(id, "done");
    require(store.find(id)->status == JobStatus::completed, "completed job");
    require(!store.claimNext("idle-worker"), "empty queue");
}

void retries(JobStore& store) {
    auto item = job("retry"); item.retryLimit = 1;
    const auto id = store.submit(item);
    require(store.claimNext("w")->id == id, "retry claim 1");
    require(store.fail(id, "boom"), "first failure is requeued");
    require(store.find(id)->status == JobStatus::queued, "requeued status");
    require(store.claimNext("w")->attempts == 2, "second attempt");
    require(!store.fail(id, "boom"), "second failure is terminal");
    require(store.find(id)->status == JobStatus::failed, "terminal failure");
}

void dependencies(JobStore& store) {
    const auto first = store.submit(job("first"));
    auto afterOk = job("after-ok"); afterOk.dependencies = {{first, DependencyCondition::afterok}};
    auto afterNotOk = job("after-not-ok");
    afterNotOk.dependencies = {{first, DependencyCondition::afternotok}};
    auto afterAny = job("after-any"); afterAny.dependencies = {{first, DependencyCondition::afterany}};
    const auto ok = store.submit(afterOk), notOk = store.submit(afterNotOk), any = store.submit(afterAny);
    require(store.claimNext("w")->id == first, "dependency source runs first");
    require(!store.claimNext("w"), "dependents wait for a running source");
    store.fail(first, "failed on purpose");
    const auto next = store.claimNext("w");
    require(next && next->id == notOk, "afternotok runs after a failure");
    require(store.find(ok)->status == JobStatus::cancelled, "afterok is cancelled after a failure");
    store.complete(notOk, "done");
    require(store.claimNext("w")->id == any, "afterany runs after any end");
    store.complete(any, "done");
    using dynsyslab::core::dependencyState;
    using dynsyslab::core::DependencyState;
    require(dependencyState(DependencyCondition::afterok, std::nullopt) == DependencyState::impossible,
            "unknown dependency is impossible");
    require(dependencyState(DependencyCondition::afternotok, JobStatus::completed)
                == DependencyState::impossible, "afternotok after success is impossible");
}

void arrays(JobStore& store) {
    std::vector<std::string> source, sink;
    for (std::size_t index = 0; index < 3; ++index) {
        auto task = job("array-" + std::to_string(index));
        task.arrayId = "array-a"; task.arrayIndex = index; task.arrayMaxConcurrent = 1;
        source.push_back(store.submit(task));
    }
    for (std::size_t index = 0; index < 2; ++index) {
        auto task = job("corr-" + std::to_string(index));
        task.arrayId = "array-b"; task.arrayIndex = index;
        task.dependencies = {{"array-a", DependencyCondition::aftercorr}};
        sink.push_back(store.submit(task));
    }
    const auto a0 = store.claimNext("w");
    require(a0 && a0->id == source[0], "array task 0 first");
    require(!store.claimNext("w"), "array cap and aftercorr hold the rest");
    store.complete(source[0], "done");
    const auto a1 = store.claimNext("w");
    require(a1 && a1->id == source[1], "array task 1 after task 0 ends");
    const auto b0 = store.claimNext("w");
    require(b0 && b0->id == sink[0], "aftercorr task 0 follows array task 0");
    store.complete(sink[0], "done"); store.fail(source[1], "bad");
    require(store.claimNext("w")->id == source[2], "array task 2");
    store.complete(source[2], "done");
    require(!store.claimNext("w"), "nothing left to claim");
    require(store.find(sink[1])->status == JobStatus::cancelled, "aftercorr cancelled with its partner");
    require(store.arrayTasks("array-a").size() == 3, "array task listing");
}

void claimsAndAdmission(JobStore& store) {
    auto first = job("spec-a"); first.specKey = "same";
    auto second = job("spec-b"); second.specKey = "same";
    auto heavy = job("heavy"); heavy.resources.memoryBytes = 600;
    const auto a = store.submit(first), b = store.submit(second), h = store.submit(heavy);
    const dynsyslab::core::AdmissionPolicy policy{0, 0, 1000};
    auto big = job("big"); big.resources.memoryBytes = 500;
    require(store.claimNext("w", policy)->id == a, "spec owner claimed");
    const auto next = store.claimNext("w", policy);
    require(next && next->id == h, "same spec waits; the next job is admitted");
    store.complete(a, "done");
    require(store.claimNext("w", policy)->id == b, "spec free after its owner ends");
    const auto blocked = store.submit(big);
    require(!store.claimNext("w", policy), "memory pool blocks a job that does not fit");
    store.complete(h, "done"); store.complete(b, "done");
    require(store.claimNext("w", policy)->id == blocked, "job admitted once memory frees");
    store.complete(blocked, "done");
    require(store.findBySpec("same")->id == b, "newest completed job of a spec");
    require(dynsyslab::core::admissionDenial({4, 0}, {}, {0, 2, 0}).empty(),
            "a lone job is never blocked by the pool");
}

void pauseTrayWatchdog(JobStore& store) {
    auto held = job("tray"); held.reserved = true;
    const auto tray = store.submit(held);
    require(!store.claimNext("w"), "reserved jobs are not claimed");
    store.release(tray);
    require(store.pause(tray) == JobStatus::paused, "queued job pauses at once");
    require(!store.claimNext("w"), "paused jobs are not claimed");
    store.resume(tray);
    const auto running = store.claimNext("w", {}, 4000000000ull);  // a pid that is not alive
    require(running && running->id == tray, "resumed job claimed");
    require(store.pause(tray) == JobStatus::running && store.find(tray)->pauseRequested,
            "running job gets a pause request");
    const auto findings = store.watchPausedJobs(120.0);
    require(findings.size() == 1 && findings.front().quarantined
                && findings.front().classification == "exited_without_acknowledgement",
            "watchdog quarantines an exited worker");
    require(store.find(tray)->status == JobStatus::quarantined, "quarantined status");
    store.resume(tray);
    require(store.claimNext("w")->id == tray, "reviewed job runs again");
    store.pause(tray);
    store.acknowledgePause(tray, "paused at a safe boundary");
    require(store.find(tray)->status == JobStatus::paused, "acknowledged pause");
    auto removable = job("removable"); removable.reserved = true;
    const auto gone = store.submit(removable);
    store.remove(gone);
    require(!store.find(gone), "reserved job removed");
}

void registry(const std::filesystem::path& database) {
    dynsyslab::core::CampaignRegistry campaigns(database);
    campaigns.registerPlan({"c1", "campaign", "sweep", 4, "{\"first\":true}", {}});
    campaigns.registerPlan({"c1", "campaign", "sweep", 4, "{\"second\":true}", {}});
    require(campaigns.plan("c1")->planJson == "{\"first\":true}", "original plan is kept");
    campaigns.recordChunk({"c1", 0, 2, "job-a", {}, {}});
    campaigns.recordChunk({"c1", 0, 2, {}, "manifest.json", {}});
    const auto chunks = campaigns.chunks("c1");
    require(chunks.size() == 1 && chunks.front().jobId == "job-a"
                && chunks.front().manifestPath == "manifest.json", "chunk upsert keeps both fields");
}

void sweepOverlap(const std::filesystem::path& database) {
    JobStore store(database), secondWorker(database);
    dynsyslab::core::CampaignRegistry campaigns(database);
    dynsyslab::core::SweepPointIndex points(database);
    const auto enqueue = [&](const std::string& label, const std::string& key) {
        auto submission = job(label);
        submission.arrayId = "array-" + label;
        const auto id = store.submit(submission);
        campaigns.registerPlan({label, label, "bifurcation_sweep", 1, "{}", {}});
        campaigns.recordChunk({label, 0, 1, id, {}, {}});
        points.setMembers(label, {{label, 0, 0, key}});
        return id;
    };
    const auto first = enqueue("first", "shared-orbit");
    const auto overlapping = enqueue("overlapping", "shared-orbit");
    const auto separate = enqueue("separate", "different-ic");
    require(store.claimNext("local-worker")->id == first, "first requested orbit is claimed");
    const auto readiness = secondWorker.readiness();
    const auto state = std::find_if(readiness.begin(), readiness.end(), [&](const auto& row) {
        return row.job.id == overlapping;
    });
    require(state != readiness.end() && state->wait == dynsyslab::core::JobWait::sweepOverlap
                && state->detail == first, "scheduler reports the chunk producing the shared orbit");
    require(secondWorker.claimNext("remote:pc/1")->id == separate, "a different initial condition can run concurrently");
    require(!secondWorker.claimNext("remote:pc/2"), "overlapping exact work cannot receive a concurrent lease");
    dynsyslab::core::SweepPointRecord published;
    published.orbitKey = "shared-orbit";
    published.sweepId = "first";
    points.record({published});
    store.complete(first, "published");
    require(secondWorker.claimNext("remote:pc/2")->id == overlapping, "the waiting chunk can now reuse the published orbit");
}

// A dense pass of one start does not hide a coarser pass: every line gives its nearest orbit on each side.
void nearestLines(const std::filesystem::path& database) {
    dynsyslab::core::SweepPointIndex points(database);
    std::vector<dynsyslab::core::SweepPointRecord> records;
    const auto add = [&](const std::string& sweep, const std::string& branch, double coordinate) {
        dynsyslab::core::SweepPointRecord record;
        record.orbitKey = sweep + branch + std::to_string(coordinate);
        record.settingsKey = "lines";
        record.sweepId = sweep;
        record.branchKey = branch;
        record.coordinate = coordinate;
        records.push_back(record);
    };
    for (int i = -200; i <= 200; ++i) add("dense", "a", 1 + 1e-4 * i);
    add("coarse", "b", 0.985); add("coarse", "b", 1.015); add("coarse", "b", 1.03); add("coarse", "c", 1.5);
    points.record(records);
    const auto lines = points.nearLines("lines", 1.00005, 0.1);
    require(lines.size() == 4, "two lines on two sides, and nothing from beyond the neighbourhood");
    std::vector<double> coarse;
    for (const auto& line : lines) if (line.sweepId == "coarse") coarse.push_back(line.coordinate); else
        require(std::abs(line.coordinate - 1.00005) < 6e-5, "the dense pass gives its nearest orbits");
    require(coarse == std::vector<double>({1.015, 0.985}), "and so does the coarse one");
}

void queuedSweepOwnership(const std::filesystem::path& database) {
    JobStore store(database), secondWorker(database);
    dynsyslab::core::CampaignRegistry campaigns(database);
    dynsyslab::core::SweepPointIndex points(database);
    const auto chunk = [&](const std::string& campaign, std::size_t point, int priority,
                           std::string worker = {}, std::string prerequisite = {}) {
        auto submission = job(campaign);
        submission.arrayId = "array-" + campaign;
        submission.arrayIndex = point;
        submission.priority = priority;
        submission.workerTargets = std::move(worker);
        if (!prerequisite.empty()) submission.dependencies.push_back({std::move(prerequisite), DependencyCondition::afterok});
        const auto id = store.submit(submission);
        campaigns.recordChunk({campaign, point, 1, id, {}, {}});
        return id;
    };
    campaigns.registerPlan({"large-grid", "large grid", "bifurcation_sweep", 100, "{}", {}});
    campaigns.registerPlan({"small-grid", "small grid", "bifurcation_sweep", 5, "{}", {}});
    points.setMembers("large-grid", {{"large-grid", 0, 0, "same-orbit"}, {"large-grid", 1, 0, "large-only"},
        {"large-grid", 2, 0, "worker-target"}, {"large-grid", 3, 0, "dependency"}});
    points.setMembers("small-grid", {{"small-grid", 0, 0, "small-only"}, {"small-grid", 1, 0, "same-orbit"},
        {"small-grid", 2, 0, "worker-target"}, {"small-grid", 3, 0, "dependency"}});
    const auto largeShared = chunk("large-grid", 0, 50);
    const auto largeOnly = chunk("large-grid", 1, 50);
    const auto smallOnly = chunk("small-grid", 0, 2);
    const auto smallShared = chunk("small-grid", 1, 2);
    const auto largeTarget = chunk("large-grid", 2, 1);
    const auto smallTarget = chunk("small-grid", 2, 2, "other");
    const auto largeDependency = chunk("large-grid", 3, 1);
    const auto smallDependency = chunk("small-grid", 3, 2, {}, largeDependency);
    require(store.claimNext("local-worker")->id == largeOnly, "large campaign can bypass a shared chunk to compute unique work");
    require(secondWorker.claimNext("remote:pc/1")->id == smallOnly, "smaller campaign keeps the order of its ready chunks");
    require(secondWorker.claimNext("remote:pc/2")->id == smallShared, "smaller ready sweep gets the exact overlap despite lower manual priority");
    auto published = dynsyslab::core::SweepPointRecord{};
    published.orbitKey = "same-orbit";
    published.sweepId = "small-grid";
    points.record({published});
    store.complete(smallShared, "published");
    require(secondWorker.claimNext("remote:pc/2")->id == largeShared, "after publication the larger sweep can reuse the shared orbit");
    require(store.claimNext("local-worker")->id == largeTarget, "an ineligible worker target does not reserve shared work");
    require(store.claimNext("local-worker")->id == largeDependency, "a waiting dependency does not reserve shared work");
    require(!store.claimNext("local-worker"), "smaller jobs still respect their worker and dependency requirements");
    store.complete(largeDependency, "published");
    require(store.claimNext("local-worker")->id == smallDependency, "dependent chunk can run once the prerequisite succeeds");
    published.orbitKey = "worker-target";
    published.sweepId = "large-grid";
    points.record({published});
    store.complete(largeTarget, "published");
    require(secondWorker.claimNext("remote:other/1")->id == smallTarget, "targeted chunk is eligible on its selected worker");
}

// Writers wait for SQLite's single write lock instead of failing after a few seconds: another process
// (a sweep server registering a large plan) may hold it longer, and every write here only adds rows.
void writersWaitTheirTurn(const std::filesystem::path& database) {
    JobStore store(database);
    std::atomic<bool> locked{false};
    std::thread holder([&] {
        sqlite3* other = nullptr;
        sqlite3_open(database.u8string().c_str(), &other);
        sqlite3_exec(other, "BEGIN IMMEDIATE", nullptr, nullptr, nullptr);
        locked = true;
        std::this_thread::sleep_for(std::chrono::milliseconds(6500));  // longer than the old 5 s limit
        sqlite3_exec(other, "COMMIT", nullptr, nullptr, nullptr);
        sqlite3_close(other);
    });
    while (!locked) std::this_thread::sleep_for(std::chrono::milliseconds(10));
    bool submitted = false;
    try { submitted = !store.submit("waits", "test", "{\"waits\":true}").empty(); } catch (...) {}
    holder.join();
    require(submitted, "a submit waits for another connection's long write instead of failing");
}

}  // namespace

int main(int, char** argv) {
    // One folder per test binary: the plain and embedded builds of this file run in parallel under ctest.
    const auto root = std::filesystem::temp_directory_path()
        / ("dynsyslab-" + std::filesystem::path(argv[0]).stem().string());
    std::error_code ignored; std::filesystem::remove_all(root, ignored);
    try {
        {
            JobStore store(root / "state.sqlite");
            basics(store); retries(store); dependencies(store); arrays(store);
            claimsAndAdmission(store); pauseTrayWatchdog(store);
        }
        registry(root / "state.sqlite");
        sweepOverlap(root / "overlap.sqlite");
        nearestLines(root / "lines.sqlite");
        queuedSweepOwnership(root / "queued-overlap.sqlite");
        writersWaitTheirTurn(root / "state.sqlite");
        std::filesystem::remove_all(root, ignored);
        std::cout << "dynsyslab_job_store_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_job_store_tests: FAIL: " << error.what() << '\n';
        std::filesystem::remove_all(root, ignored); return 1;
    }
}
