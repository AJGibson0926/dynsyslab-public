#pragma once
// A control target as a motion of the system: its states over time, the input that would carry the system along it exactly,
// and what no input can supply. Seen before a run, it says whether the target can be followed at all and at what cost.
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

namespace dynsyslab::workflow {

struct TargetMotion {
    std::size_t dimension{};
    std::vector<double> time, states;      // states: time.size() rows of `dimension`
    // The least-squares input of x*' = f(t, x*) + g(x*) u and the length of the rest, x*' - f - g u.
    std::vector<double> input, residual;
    bool hasInput{};                       // g is not zero along the target
    bool moves{};
    double largestInput{}, largestResidual{};
    // Whether the system can move along the target under some input: the rest is below 1e-4 of the velocities in play.
    bool followable{};
};

[[nodiscard]] TargetMotion targetMotion(const core::SystemConfiguration& system, const json::Value& target,
                                        double start, double stop, std::size_t samples = 800);

// The longest time over which the target does anything new: a smooth start, then one turn of its slowest sine. Zero for a
// fixed point; infinite for a target whose repetition is not known (a trajectory, an expression).
[[nodiscard]] double targetSpan(const json::Value& target);

// Whether and how the target repeats: with `period` from the time `from` on. Found from its sines (several of them repeat after up to
// twelve turns of the slowest) and checked on the target itself. A fixed point repeats with any period and does not move.
struct TargetRepetition { double from{}, period{}; bool moves{true}; };
[[nodiscard]] std::optional<TargetRepetition> targetRepetition(const json::Value& spec, const std::function<std::vector<double>(double)>& target);

}  // namespace dynsyslab::workflow
