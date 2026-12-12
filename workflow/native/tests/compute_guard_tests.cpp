// Machine safeguards (ComputeGuard.hpp): priority parsing refuses levels above Normal, worker counts are
// clamped, and the guard applies its priority and lowers a raised one back.
#include <dynsyslab/workflow/ComputeGuard.hpp>

#include <chrono>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#endif

namespace {

using namespace dynsyslab::workflow;

void require(bool condition, const std::string& message) {
    if (!condition) { std::cerr << "FAILED: " << message << '\n'; std::exit(1); }
}

bool refused(const std::string& text) {
    try { (void)parseComputePriority(text); } catch (const std::invalid_argument&) { return true; }
    return false;
}

void parsing() {
    require(parseComputePriority("idle") == ComputePriority::idle, "idle");
    require(parseComputePriority("below_normal") == ComputePriority::belowNormal, "below_normal");
    require(parseComputePriority("BelowNormal") == ComputePriority::belowNormal, "BelowNormal");
    require(parseComputePriority("low") == ComputePriority::belowNormal, "low");
    require(parseComputePriority("normal") == ComputePriority::normal, "normal");
    for (const char* level : {"high", "above_normal", "abovenormal", "realtime", "High", ""})
        require(refused(level), std::string("refuses ") + level);
    require(computePriorityName(ComputePriority::belowNormal) == "below_normal", "name");
    std::cout << "priority parsing\n";
}

void workers() {
    require(clampComputeWorkers(0) == defaultComputeWorkers(), "0 means the default");
    require(clampComputeWorkers(10000) == maxComputeWorkers(), "capped at the max");
    require(defaultComputeWorkers() >= 1 && defaultComputeWorkers() <= maxComputeWorkers(), "1 <= default <= max");
    require(clampComputeWorkers(1) == 1, "one stays one");
    std::cout << "worker clamp: default " << defaultComputeWorkers() << ", max " << maxComputeWorkers() << '\n';
}

void guard() {
    ComputePriorityGuard guard(ComputePriority::belowNormal, 0.5);
    require(currentProcessPriority() == "below_normal", "the guard applies below_normal");
#ifdef _WIN32
    require(SetPriorityClass(GetCurrentProcess(), HIGH_PRIORITY_CLASS) != 0, "raise to High for the test");
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
    while ((currentProcessPriority() != "below_normal" || guard.corrections() == 0)
           && std::chrono::steady_clock::now() < deadline)
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    require(currentProcessPriority() == "below_normal", "a raised priority is lowered back");
    require(guard.corrections() >= 1, "the correction is counted");
#endif
    std::cout << "priority guard: corrections " << guard.corrections() << '\n';
}

}  // namespace

int main() {
    parsing();
    workers();
    guard();
    std::cout << "compute guard tests passed\n";
    return 0;
}
