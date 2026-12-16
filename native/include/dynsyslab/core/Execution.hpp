#pragma once

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace dynsyslab::core {

struct ExecutionLimits {
    std::size_t maximumThreads{};
    std::size_t maximumMemoryBytes{};
};

struct ExecutionProgress {
    std::string stage;
    std::string message;
    double fraction{};
    std::size_t completed{};
    std::size_t planned{};
};

// Process-wide worker-thread cap set by the queue and CLI (`--max-threads`, job key
// `execution.max_threads`); zero means no cap. It also sets OMP_NUM_THREADS and the BLAS
// thread variables for libraries started afterwards. Kernels that spawn threads ask
// workerThreads (defined in Execution.cpp so every module shares one cap).
void setProcessThreadLimit(std::size_t threads);
[[nodiscard]] std::size_t processThreadLimit();
[[nodiscard]] std::size_t workerThreads(std::size_t wanted);

using CancellationProbe = std::function<bool()>;
using ExecutionProgressCallback = std::function<void(const ExecutionProgress&)>;

class ExecutionCancelled final : public std::runtime_error {
public:
    ExecutionCancelled() : std::runtime_error("DynSysLab execution cancelled") {}
};

class ExecutionLimitExceeded final : public std::runtime_error {
public:
    explicit ExecutionLimitExceeded(const std::string& message)
        : std::runtime_error(message) {}
};

// Borrowed view over the accepted samples of one trajectory. The callback may
// use the arrays only until it returns. No sample copies are made by the integrator.
struct TrajectoryHeartbeat {
    std::string_view system;
    const std::vector<std::string>& stateNames;
    std::size_t trajectory;
    std::size_t trajectoryCount;
    std::size_t samples;
    std::size_t dimension;
    bool complete;
    const double* time;
    const double* states;
    std::size_t run = 0;   // the position of its system in a job of several (solve_set)
};

class ExecutionContext {
public:
    ExecutionLimits limits;
    CancellationProbe cancellation;
    ExecutionProgressCallback progress;
    std::function<void(const TrajectoryHeartbeat&)> trajectoryHeartbeat;

    [[nodiscard]] bool cancelled() const {
        return cancellation && cancellation();
    }
    void checkpoint() const {
        if (cancelled()) throw ExecutionCancelled{};
    }
    void report(ExecutionProgress event) const {
        checkpoint();
        if (progress) progress(event);
    }
    void requireMemory(std::size_t bytes, std::string_view purpose) const {
        if (limits.maximumMemoryBytes && bytes > limits.maximumMemoryBytes)
            throw ExecutionLimitExceeded(
                "DynSysLab memory limit exceeded by " + std::string(purpose));
    }
};

}  // namespace dynsyslab::core
