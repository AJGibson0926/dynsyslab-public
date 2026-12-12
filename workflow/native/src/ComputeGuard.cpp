// Machine safeguards (ComputeGuard.hpp, docs/architecture/SCHEDULER.md "Machine safeguards"): compute
// never runs above Normal priority and never takes every core.
#include <dynsyslab/workflow/ComputeGuard.hpp>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <cerrno>
#include <sys/resource.h>
#endif

namespace dynsyslab::workflow {
namespace {

std::size_t logicalCores() { return std::max<std::size_t>(1, std::thread::hardware_concurrency()); }

#ifdef _WIN32
DWORD priorityClass(ComputePriority priority) {
    switch (priority) {
    case ComputePriority::idle: return IDLE_PRIORITY_CLASS;
    case ComputePriority::normal: return NORMAL_PRIORITY_CLASS;
    default: return BELOW_NORMAL_PRIORITY_CLASS;
    }
}
bool raisedAboveNormal() {
    const DWORD current = GetPriorityClass(GetCurrentProcess());
    return current == ABOVE_NORMAL_PRIORITY_CLASS || current == HIGH_PRIORITY_CLASS
        || current == REALTIME_PRIORITY_CLASS;
}
#else
int niceValue(ComputePriority priority) {
    switch (priority) {
    case ComputePriority::idle: return 19;
    case ComputePriority::normal: return 0;
    default: return 10;
    }
}
int currentNice() {
    errno = 0;
    const int value = getpriority(PRIO_PROCESS, 0);
    return errno ? 0 : value;
}
bool raisedAboveNormal() { return currentNice() < 0; }
#endif

}  // namespace

ComputePriority parseComputePriority(const std::string& text) {
    std::string key;
    for (const char c : text) key += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (key == "idle") return ComputePriority::idle;
    if (key == "below_normal" || key == "belownormal" || key == "below-normal" || key == "low")
        return ComputePriority::belowNormal;
    if (key == "normal") return ComputePriority::normal;
    throw std::invalid_argument("--compute-priority '" + text + "' is refused: use idle, below_normal or normal. Priorities above "
                                "normal (above_normal, high, realtime) can freeze the machine and are never used for compute");
}

std::string computePriorityName(ComputePriority priority) {
    switch (priority) {
    case ComputePriority::idle: return "idle";
    case ComputePriority::normal: return "normal";
    default: return "below_normal";
    }
}

std::size_t defaultComputeWorkers() { return std::max<std::size_t>(1, logicalCores() / 2); }

std::size_t maxComputeWorkers() {
    const auto cores = logicalCores();
    return cores > 2 ? cores - 2 : 1;
}

std::size_t clampComputeWorkers(std::size_t requested) {
    return std::min(requested ? requested : defaultComputeWorkers(), maxComputeWorkers());
}

bool applyComputePriority(ComputePriority priority) {
#ifdef _WIN32
    return SetPriorityClass(GetCurrentProcess(), priorityClass(priority)) != 0;
#else
    return setpriority(PRIO_PROCESS, 0, niceValue(priority)) == 0;
#endif
}

std::string currentProcessPriority() {
#ifdef _WIN32
    switch (GetPriorityClass(GetCurrentProcess())) {
    case IDLE_PRIORITY_CLASS: return "idle";
    case BELOW_NORMAL_PRIORITY_CLASS: return "below_normal";
    case ABOVE_NORMAL_PRIORITY_CLASS: return "above_normal";
    case HIGH_PRIORITY_CLASS: return "high";
    case REALTIME_PRIORITY_CLASS: return "realtime";
    default: return "normal";
    }
#else
    const int nice = currentNice();
    if (nice >= 19) return "idle";
    if (nice > 0) return "below_normal";
    if (nice == 0) return "normal";
    if (nice > -10) return "above_normal";
    return nice > -20 ? "high" : "realtime";
#endif
}

struct ComputePriorityGuard::State {
    std::mutex mutex;
    std::condition_variable wake;
    bool stop{false};
    std::atomic<std::size_t> corrections{0};
    std::thread watcher;
};

ComputePriorityGuard::ComputePriorityGuard(ComputePriority priority, double checkSeconds)
    : priority_(priority), state_(std::make_shared<State>()) {
    (void)applyComputePriority(priority);
    const auto period = std::chrono::duration<double>(std::max(0.05, checkSeconds));
    state_->watcher = std::thread([state = state_, priority, period] {
        std::unique_lock<std::mutex> lock(state->mutex);
        while (!state->wake.wait_for(lock, period, [&state] { return state->stop; })) {
            if (raisedAboveNormal() && applyComputePriority(priority)) ++state->corrections;
        }
    });
}

ComputePriorityGuard::~ComputePriorityGuard() {
    {
        std::lock_guard<std::mutex> lock(state_->mutex);
        state_->stop = true;
    }
    state_->wake.notify_all();
    if (state_->watcher.joinable()) state_->watcher.join();
}

std::size_t ComputePriorityGuard::corrections() const { return state_->corrections.load(); }

}  // namespace dynsyslab::workflow
