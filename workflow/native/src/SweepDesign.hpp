#pragma once
// Parameter sweeps (docs/architecture/PARAMETER_SWEEPS.md): a solve job whose campaign carries a
// `sweep` block. Each campaign point is integrated through a transient and reduced to its section
// samples (core/SectionSampling.hpp); each chunk publishes one immutable archive and refreshes the
// sweep's status file (core/SweepResults.hpp).
//
//   "campaign": {"enabled": true, "kind": "bifurcation_sweep", "axes": [...], "systems_per_job": 10,
//     "sweep": {"sampling": "stroboscopic" | "poincare",
//               "section": {"component": 1, "value": 0.0, "direction": -1},   (poincare)
//               "value_component": 0, "wrap_period": 6.283185307179586, "value_label": "theta",
//               "continuation": true, "cycles_per_block": 256, "status_interval_seconds": 5}}
//
// Time is cycle based (time.transient_cycles, retained_cycles, samples_per_cycle) and the driver is
// the system's own (system.driver) or none. With continuation every point along the first axis
// starts from the previous point's final state; chunks then follow lines of the first axis and each
// waits for the chunk before it in its line.

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/SectionSampling.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/Json.hpp>

#include <cstddef>
#include <filesystem>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

struct SweepSettings {
    core::SectionMode mode{core::SectionMode::stroboscopic};
    std::size_t sectionComponent{};
    double sectionValue{};
    int sectionDirection{1};
    std::size_t valueComponent{};
    double wrapPeriod{};
    std::string valueLabel;
    bool continuation{false};
    // Segmented continuation: each line of the first axis is continued in this many segments at once,
    // seeded by a coarse pass over the segments' first points (SweepSegments.cpp). 1: one chain per line.
    std::size_t segments{1};
    // Adaptive transient (campaign.sweep.transient, core/SectionSampling.hpp): time.transient_cycles is
    // then the maximum. Disabled when absent, so earlier sweeps keep their keys.
    core::TransientConvergence transient;
    std::size_t cyclesPerBlock{256};
    double statusIntervalSeconds{5.0};
    // campaign.sweep.labels (SweepLabels.cpp, docs/architecture/SWEEP_COLOURING.md): "lyapunov":"period_map" gives each chaotic
    // orbit the long-time exponent of period_map_lyapunov on the Taylor period map (PeriodMapStatistics.hpp; Benettin et al.
    // 1980) instead of the 256-period RK4 colour. Only the sidecars change; nothing is re-swept.
    struct LabelExponent {
        bool periodMap{false};
        std::size_t transient{3000}, blocks{8}, blockLength{2000}, taylorOrder{16}, stepsPerPeriod{40};
    } labelExponent;
};

[[nodiscard]] bool isSweepJob(const json::Value& job);
// Validates and reads campaign.sweep of a resolved job (CampaignDesign.hpp resolveJobDesign).
[[nodiscard]] SweepSettings sweepSettings(const json::Value& job);
// The sweep block as recorded in status files and chunk archives (with the axes' labels).
[[nodiscard]] json::Value sweepDescription(const json::Value& job);
// Segmented continuation: the first point of segment k of a line of `line` points (k = 0..segments-1).
[[nodiscard]] std::size_t sweepSegmentStart(std::size_t k, std::size_t line, std::size_t segments);
// The point a continued point starts from: the previous point of its line, or, for the first point of a
// segment, the first point of the segment before (the coarse pass). Returns `point` at a line start.
[[nodiscard]] std::size_t sweepPreviousPoint(std::size_t point, std::size_t line, std::size_t segments);
// An enabled adaptive-transient rule as recorded (and as it enters the orbit keys).
[[nodiscard]] json::Value transientDescription(const core::TransientConvergence& rule);

// Point store keys (SweepKeys.cpp). The settings key groups every sweep of one system and settings
// (union view); an orbit key addresses one computed orbit.
struct SweepKeyContext {
    SweepSettings settings;
    std::vector<std::size_t> sizes;
    std::size_t line{1};        // points per line of the first axis
    int direction{1};           // +1 when the first axis increases, -1 when it decreases
    std::size_t startCount{1};  // orbits (starts) per point
    std::string settingsKey, system;
    json::Value description;    // the settings, readable (recorded once per settings key)
};
struct SweepOrbitPlan {
    std::size_t point{}, start{};
    double coordinate{};        // first-axis value (unscaled)
    std::vector<json::Value> coordinates;
    std::vector<double> startState;  // the start's specified initial state at this point
    double origin{};            // continuation: first-axis value where the branch was seeded
    std::string branchKey, orbitKey;
};
[[nodiscard]] SweepKeyContext sweepKeyContext(const json::Value& job);
// Orbits of points [firstPoint, firstPoint + pointCount), point by point, start by start.
[[nodiscard]] std::vector<SweepOrbitPlan> sweepOrbits(const json::Value& job, const SweepKeyContext& context,
    std::size_t firstPoint = 0, std::size_t pointCount = std::numeric_limits<std::size_t>::max());
// Continuation: chooses each line's branch origin per start (campaign.sweep.origins) so that a sweep
// joins a known branch that already reached its first value from upstream (refinement, extension).
[[nodiscard]] json::Value resolveSweepOrigins(const json::Value& job, const core::SweepPointIndex& index);
[[nodiscard]] std::string sweepHash(const json::Value& content);
// The point store's hash of a start state (its raw doubles).
[[nodiscard]] std::string sweepStateHash(const std::vector<double>& state);

struct SweepChunkPlan {
    std::size_t first{}, count{};
    std::optional<std::size_t> after;  // index of the chunk this one continues from
};
// Queue chunks of `size` points. With continuation, chunks never cross a line of the first axis
// and each depends on its predecessor in the line; otherwise consecutive chunks of the plan.
// Chunks whose every point is known (`known`, by point) are left out; a continuation chunk then
// depends on the nearest earlier chunk of its line that is queued.
// With `segments` K > 1 each line is split at sweepSegmentStart(k): a one-point chunk at every segment
// start (chained, the coarse pass) and the segment's remaining points in chunks after it, so up to K
// chains of a line run at once. Chunks are listed in point order.
[[nodiscard]] std::vector<SweepChunkPlan> sweepChunkPlan(const json::Value& job, std::size_t total,
                                                         std::size_t size, const std::vector<bool>& known = {});

// Reuse at submission (SweepKeys.cpp): the job with continuation origins resolved, its orbit count,
// how many of those the point store already holds, and which points are fully known.
struct SweepReuse {
    json::Value job;
    std::size_t orbits{}, reused{};
    std::vector<bool> pointKnown;
};
// With a sweep id, records the settings group and the sweep's planned orbits (members) as well.
[[nodiscard]] SweepReuse planSweepReuse(const json::Value& job, core::SweepPointIndex& index,
                                        const std::string& sweepId = {});

// Heartbeat of a running chunk, sweeps/<id>/running/AAAAAA-BBBBBB.json (dynsyslab.sweep-heartbeat/v1):
// points done, the current point's fraction, process and host (SweepStatus.cpp).
void writeSweepHeartbeat(const std::filesystem::path& sweepFolder, std::size_t first, std::size_t count,
                         std::size_t done, double currentFraction);
void removeSweepHeartbeat(const std::filesystem::path& sweepFolder, std::size_t first, std::size_t count);

// Runs this job's points (campaign.point_range) and publishes the chunk archive, the campaign
// manifest and the registry record. A chunk whose archive already exists is not recomputed.
[[nodiscard]] CampaignResult executeSweepChunk(const json::Value& job, const std::filesystem::path& archiveRoot,
                                               const std::filesystem::path& progressPath,
                                               const core::ExecutionContext* execution);

}  // namespace dynsyslab::workflow::detail
