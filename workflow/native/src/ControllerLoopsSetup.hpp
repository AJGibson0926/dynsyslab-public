#pragma once
// The controller of a recorded control run, rebuilt for linear analysis (controller_loops, controller_floquet).
#include "HistoryTrackingPrediction.hpp"

#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/ControlFactory.hpp>

#include <filesystem>
#include <memory>
#include <optional>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

struct ControllerLoopSource {
    std::unique_ptr<dynsyslab::core::ODESystem> plant;
    ControllerSetup setup;
    std::optional<detail::HistoryLawPieces> law;   // set for a causal-history law (a window of the measurement)
    dynsyslab::core::ControlPolicy policy;         // the law as u(t, x): the deployed one, or the history law's equivalent
    bool sampled{false};
    double step{0.001};                             // the control clock
    std::size_t n{};
};

// controller / solver / initial_state from the settings, else those the source run recorded. A law with states of its own
// (integral action, PID, KPID) is accepted when `dynamicLaw` is set and then read through setup.frozenFeedback.
ControllerLoopSource prepareControllerLoopSource(const std::vector<std::filesystem::path>& sources, const dynsyslab::core::json::Value& settings,
                                                 bool dynamicLaw = false);

}  // namespace dynsyslab::workflow::postprocess_detail
