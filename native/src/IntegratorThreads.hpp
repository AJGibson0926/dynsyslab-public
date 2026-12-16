#pragma once

// The independent trajectories of an ensemble on several threads. Only the calling thread uses the caller's execution
// context (cancellation, progress, heartbeats); the workers see a copy of its cancellation flag.

#include <dynsyslab/core/Integrator.hpp>

#include <atomic>
#include <cstddef>
#include <exception>
#include <functional>

namespace dynsyslab::core::detail {

// Integrates one trajectory, storing in `completed` how many of its samples are in place.
using EnsembleWorker = std::function<void(std::size_t trajectory, IntegrationStatistics& statistics,
                                          const ExecutionContext& checks, std::atomic<std::size_t>& completed)>;

struct EnsembleFailure {
    std::size_t trajectory{};
    std::exception_ptr error;   // null: every trajectory finished
};

// The first failed trajectory ends the solve: later ones are not started, earlier ones finish, so the outcome is that of
// integrating them in order. report(trajectory, samples done, statistics) says whether to publish heartbeats now.
[[nodiscard]] EnsembleFailure integrateOnThreads(
    std::size_t threads, std::size_t trajectories, std::size_t samples, const ExecutionContext* execution,
    const std::function<EnsembleWorker()>& makeWorker,
    const std::function<bool(std::size_t, std::size_t, const IntegrationStatistics&)>& report,
    const std::function<void(std::size_t, std::size_t)>& publish, IntegrationStatistics& statistics);

}  // namespace dynsyslab::core::detail
