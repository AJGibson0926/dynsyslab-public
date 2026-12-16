#include "IntegratorThreads.hpp"

#include <algorithm>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <vector>

namespace dynsyslab::core::detail {

EnsembleFailure integrateOnThreads(
    std::size_t threads, std::size_t trajectories, std::size_t samples, const ExecutionContext* execution,
    const std::function<EnsembleWorker()>& makeWorker,
    const std::function<bool(std::size_t, std::size_t, const IntegrationStatistics&)>& report,
    const std::function<void(std::size_t, std::size_t)>& publish, IntegrationStatistics& statistics) {
    std::vector<EnsembleWorker> workers;
    for (std::size_t w = 0; w < threads; ++w) workers.push_back(makeWorker());
    std::vector<std::atomic<std::size_t>> completed(trajectories);
    std::vector<std::exception_ptr> failures(trajectories);
    std::vector<std::size_t> published(trajectories);
    std::atomic<std::size_t> next{0}, firstFailure{trajectories};
    std::atomic<bool> stop{false};
    std::mutex mutex;                 // statistics, running
    std::condition_variable finished;
    std::size_t running = threads;
    ExecutionContext checks;
    checks.cancellation = [&stop] { return stop.load(std::memory_order_relaxed); };
    const auto work = [&](const EnsembleWorker& integrate) {
        for (std::size_t k; !stop && (k = next++) < trajectories && k < firstFailure;) {
            IntegrationStatistics own;
            try {
                integrate(k, own, checks, completed[k]);
            } catch (const ExecutionCancelled&) {
                break;
            } catch (...) {
                failures[k] = std::current_exception();
                for (auto first = firstFailure.load(); k < first && !firstFailure.compare_exchange_weak(first, k);) {}
            }
            const std::lock_guard lock(mutex);
            statistics.acceptedSteps += own.acceptedSteps;
            statistics.rejectedSteps += own.rejectedSteps;
            statistics.rightHandSideCalls += own.rightHandSideCalls;
            statistics.controllerCalls += own.controllerCalls;
            statistics.methodSwitches += own.methodSwitches;
        }
        const std::lock_guard lock(mutex);
        --running;
        finished.notify_all();
    };
    std::vector<std::thread> pool;
    const auto join = [&] { for (auto& thread : pool) if (thread.joinable()) thread.join(); };
    try {
        for (const auto& worker : workers) pool.emplace_back(work, std::cref(worker));
        for (bool done = false; !done;) {
            IntegrationStatistics sofar;
            {
                std::unique_lock lock(mutex);
                done = finished.wait_for(lock, std::chrono::milliseconds(50), [&] { return running == 0; });
                sofar = statistics;
            }
            if (execution) execution->checkpoint();
            if (done && firstFailure < trajectories) break;
            std::size_t total = 0, current = trajectories - 1;
            for (std::size_t k = trajectories; k-- > 0;) {
                const auto count = completed[k].load(std::memory_order_acquire);
                total += count;
                if (count < samples) current = k;
            }
            if (!report(current, total, sofar) && !done) continue;
            for (std::size_t k = 0; k < trajectories; ++k)
                if (const auto count = completed[k].load(std::memory_order_acquire); count != published[k]) {
                    published[k] = count;
                    publish(k, count);
                }
        }
    } catch (...) {
        stop = true;
        join();
        throw;
    }
    join();
    const auto first = firstFailure.load();
    return first < trajectories ? EnsembleFailure{first, failures[first]} : EnsembleFailure{};
}

}  // namespace dynsyslab::core::detail
