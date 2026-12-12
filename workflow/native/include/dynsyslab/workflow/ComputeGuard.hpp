#pragma once
// Machine safeguards for compute processes (docs/architecture/SCHEDULER.md, "Machine safeguards").
//
// On 2026-12-10 one `queue serve` with 8 compute threads at High priority, with Windows power throttling
// off, froze a 15 W laptop (i7-1260U, 12 logical cores): no input, Task Manager could not end it, and a
// hard reboot was needed. DynSysLab therefore never runs compute above Normal priority and never uses
// every core:
//   - the process priority is idle, below_normal (the default) or normal; higher levels are refused;
//   - a watcher thread lowers the priority again if anything raises it above Normal;
//   - worker counts default to half the logical cores and are capped at the logical cores minus two.

#include <cstddef>
#include <memory>
#include <string>

namespace dynsyslab::workflow {

enum class ComputePriority { idle, belowNormal, normal };

// idle, below_normal (also belownormal, low) or normal. Anything else, including high, above_normal and
// realtime, throws std::invalid_argument: higher priorities can freeze the machine and are refused.
[[nodiscard]] ComputePriority parseComputePriority(const std::string& text);
[[nodiscard]] std::string computePriorityName(ComputePriority priority);  // idle | below_normal | normal

[[nodiscard]] std::size_t defaultComputeWorkers();  // half the logical cores, at least 1
[[nodiscard]] std::size_t maxComputeWorkers();      // logical cores minus two, at least 1
// 0 means defaultComputeWorkers(); every value is capped at maxComputeWorkers().
[[nodiscard]] std::size_t clampComputeWorkers(std::size_t requested);

// Sets this process's priority: Windows priority class IDLE, BELOW_NORMAL or NORMAL; POSIX nice 19, 10
// or 0 (an unprivileged process cannot lower its nice value, so `normal` after a raise may fail).
bool applyComputePriority(ComputePriority priority);
// This process's priority now: idle, below_normal, normal, above_normal, high or realtime.
[[nodiscard]] std::string currentProcessPriority();

// RAII guard for a whole compute process: applies the priority, then every checkSeconds checks whether
// the priority was raised above Normal (by a tool, a script or Task Manager) and lowers it back to the
// chosen level, counting a correction. The destructor stops and joins the watcher.
class ComputePriorityGuard {
public:
    explicit ComputePriorityGuard(ComputePriority priority = ComputePriority::belowNormal, double checkSeconds = 5.0);
    ~ComputePriorityGuard();
    ComputePriorityGuard(const ComputePriorityGuard&) = delete;
    ComputePriorityGuard& operator=(const ComputePriorityGuard&) = delete;

    [[nodiscard]] ComputePriority priority() const { return priority_; }
    [[nodiscard]] std::size_t corrections() const;  // times the watcher lowered a raised priority

private:
    struct State;
    ComputePriority priority_;
    std::shared_ptr<State> state_;
};

}  // namespace dynsyslab::workflow
