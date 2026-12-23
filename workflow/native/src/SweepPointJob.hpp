#pragma once
// The job of one point of a registered bifurcation sweep: the sweep's plan with the selected parameter (and slice) set.
// Shared by the archived-trajectory path (SweepTrajectory.cpp) and the torus sections (SweepSections.cpp).
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <memory>
#include <string>

namespace dynsyslab::workflow::detail {

struct SweepPointJob {
    std::shared_ptr<const json::Value> source;   // the registered plan, parsed once per process (it lists every parameter value)
    json::Value job;         // the plan with the point's parameter values set, without its campaign
    std::string sweepId;     // the plan's own id
    std::string settingsKey; // its settings group in the point store (SweepDesign.hpp)
    double span{};           // the swept range of the first axis
    double wrap{};           // wrap period of the plotted coordinate
    std::size_t component{}; // state component plotted
    bool stroboscopic{};
};

// Throws std::invalid_argument for a sweep without a registered plan, without a wrapped coordinate, or a request without a
// finite parameter (and slice, for two parameter axes).
[[nodiscard]] SweepPointJob sweepPointJob(const std::filesystem::path& archiveRoot, const json::Value& request);

// The system and driver at a value of the swept parameter, everything else as in the point. Not for several threads at once.
[[nodiscard]] core::DrivenFamily pointFamily(const SweepPointJob& point);

}  // namespace dynsyslab::workflow::detail
