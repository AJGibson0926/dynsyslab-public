// Claim latency and throughput of the job store on a synthetic campaign store (QueueControl.hpp,
// docs/architecture/SCHEDULER.md "Benchmark"). Uses only the public JobStore API. The store is marked
// job_manager/scheduler-benchmark.json; claims run only on a marked store, because they complete jobs.
#include <dynsyslab/workflow/QueueControl.hpp>

#include <dynsyslab/core/JobStore.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <fstream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

fs::path databaseOf(const fs::path& root) { return root / "job_manager" / "state.sqlite"; }
fs::path markerOf(const fs::path& root) { return root / "job_manager" / "scheduler-benchmark.json"; }

}  // namespace

json::Value createSchedulerBenchmarkStore(const fs::path& root, const SchedulerBenchmarkStore& shape) {
    if (fs::exists(databaseOf(root)))
        throw std::invalid_argument("the benchmark creates a new store; " + databaseOf(root).u8string() + " exists");
    if (!shape.arrays || !shape.line || shape.jobs < shape.arrays)
        throw std::invalid_argument("benchmark: jobs >= arrays >= 1 and line >= 1");
    fs::create_directories(root / "job_manager");
    { std::ofstream marker(markerOf(root)); marker << "{\"schema\":\"dynsyslab.scheduler-benchmark/v1\"}\n"; }
    core::JobStore store(databaseOf(root));
    const std::string padding(shape.manifestKib * 1024, 'p');
    const auto started = Clock::now();
    std::size_t completed = 0;
    for (std::size_t array = 0; array < shape.arrays; ++array) {
        const auto arrayId = "array-bench" + std::to_string(array);
        std::string previous;
        for (std::size_t index = 0; index < shape.jobs / shape.arrays; ++index) {
            core::JobSubmission job;
            job.label = arrayId + "-chunk-" + std::to_string(index);
            job.kind = "solve";
            job.manifestJson = "{\"schema\":\"dynsyslab.compute-job/v1\",\"kind\":\"solve\",\"label\":\"" + job.label
                + "\",\"padding\":\"" + padding + "\"}";
            job.arrayId = arrayId;
            job.arrayIndex = index;
            job.specKey = arrayId + "|" + std::to_string(index);
            if (index % shape.line) job.dependencies.push_back({previous});
            previous = store.submit(job);
            if (index % shape.line < shape.line / 2) { store.complete(previous, "{}"); ++completed; }
        }
    }
    return json::Value::Object{{"schema", "dynsyslab.scheduler-benchmark/v1"}, {"operation", "create"},
        {"jobs", static_cast<double>(shape.arrays * (shape.jobs / shape.arrays))},
        {"completed", static_cast<double>(completed)}, {"arrays", static_cast<double>(shape.arrays)},
        {"line", static_cast<double>(shape.line)}, {"manifest_kib", static_cast<double>(shape.manifestKib)},
        {"seconds", std::chrono::duration<double>(Clock::now() - started).count()}};
}

json::Value measureSchedulerClaims(const fs::path& root, std::size_t claims, std::size_t threads) {
    if (!fs::exists(markerOf(root)))
        throw std::invalid_argument("claims complete jobs: run them only on a store made by `queue benchmark create`");
    if (!threads) threads = 1;
    std::atomic<std::size_t> taken{0};
    std::mutex lock;
    std::vector<double> latencies;
    const auto started = Clock::now();
    const auto worker = [&](std::size_t index) {
        core::JobStore store(databaseOf(root));
        while (taken.fetch_add(1) < claims) {
            const auto before = Clock::now();
            const auto job = store.claimNext("bench-" + std::to_string(index));
            const double milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - before).count();
            if (!job) break;
            store.complete(job->id, "{}");
            std::lock_guard<std::mutex> guard(lock);
            latencies.push_back(milliseconds);
        }
    };
    std::vector<std::thread> pool;
    for (std::size_t index = 0; index < threads; ++index) pool.emplace_back(worker, index);
    for (auto& thread : pool) thread.join();
    const double seconds = std::chrono::duration<double>(Clock::now() - started).count();
    std::sort(latencies.begin(), latencies.end());
    const auto percentile = [&](double p) {
        return latencies.empty() ? 0.0
            : latencies[std::min(latencies.size() - 1, static_cast<std::size_t>(p * static_cast<double>(latencies.size())))];
    };
    return json::Value::Object{{"schema", "dynsyslab.scheduler-benchmark/v1"}, {"operation", "claim"},
        {"claims", static_cast<double>(latencies.size())}, {"threads", static_cast<double>(threads)},
        {"seconds", seconds}, {"claims_per_second", seconds > 0.0 ? static_cast<double>(latencies.size()) / seconds : 0.0},
        {"latency_ms", json::Value::Object{{"median", percentile(0.5)}, {"p90", percentile(0.9)},
                                           {"max", latencies.empty() ? 0.0 : latencies.back()}}}};
}

}  // namespace dynsyslab::workflow
