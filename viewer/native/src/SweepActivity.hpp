#pragma once
// Running chunk jobs of a sweep view, read from the sweeps' status files (dynsyslab.sweep-status/v1,
// written by the sweep server from the job store; docs/architecture/PARAMETER_SWEEPS.md): the parameter
// range each running chunk computes (the Viewer's green strips, red when a worker fails), its host and
// failure state, and each running sweep's progress and planned range (the job board, the grey strips). Remote lease heartbeats come directly from the scheduler while the archive summary catches up.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <map>
#include <string>

namespace dsl {

struct SweepSheetCatalog;

struct SweepSchedulerSnapshot {
    struct Sweep {
        std::string label, state;
        std::size_t publishedChunks{}, publishedPoints{}, totalPoints{}, running{}, publishing{};
        std::map<std::string, std::size_t> retryAttempts;
    };
    std::map<std::string, Sweep> sweeps;
};

// Fills figure.sweep().sweepJobs and figure.sweep().sweepRuns. `group`: every sweep in root/sweeps with the shown
// sweep's first axis and value component (composite and union views); otherwise the shown sweep only.
// A worker whose host differs from `localHost` (default: this machine) is remote: only its heartbeat
// (stale after 120 s) tells whether it runs.
void addSweepActivity(Figure& figure, const dynsyslab::core::json::Value& status, const std::filesystem::path& root,
                      bool group, const std::string& localHost = {}, const SweepSheetCatalog* sheet = nullptr,
                      bool allSheets = false, SweepSchedulerSnapshot* scheduler = nullptr);
void addSweepActivitySnapshot(Figure& figure, const dynsyslab::core::json::Value& status,
    const std::filesystem::path& root);

}  // namespace dsl
