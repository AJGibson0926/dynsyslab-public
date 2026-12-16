#pragma once

#include <dynsyslab/core/Execution.hpp>
#include <dynsyslab/core/Json.hpp>

#include <chrono>
#include <filesystem>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace dsl::compute {

// What the Viewer shows of a running job: one folder in the cache with `progress.json`, the job's systems, clusters and
// trajectories with the latest samples, and a bounded preview of each trajectory beside it (livePreviewFile). Every file is
// replaced whole. The solver's archives keep the full resolution.
class LiveSolvePublisher {
public:
    LiveSolvePublisher(std::filesystem::path path, std::string label);
    // The tree of a solve or solve_set job. Without it the first samples tell.
    void plan(const dynsyslab::core::json::Value& job);
    bool start(const std::string& system);
    void publish(const dynsyslab::core::TrajectoryHeartbeat& data) noexcept;
    void finish(const char* state, const std::vector<std::filesystem::path>& archives = {}) noexcept;

private:
    using Value = dynsyslab::core::json::Value;
    using Array = Value::Array;
    using Clock = std::chrono::steady_clock;
    struct Run {                         // one configured system
        std::string label, batch, system, coordinates;
        std::size_t trajectories = 1;
        std::vector<std::size_t> clusters{1};
        std::vector<std::string> names;  // of the previewed states
        std::size_t width = 0, stride = 1, finished = 0;
        std::map<std::size_t, Clock::time_point> previews;   // stored so far, and when
        std::vector<std::filesystem::path> archives;
    };
    void stage(const dynsyslab::core::TrajectoryHeartbeat& data);
    void preview(Run& run, const dynsyslab::core::TrajectoryHeartbeat& data);
    bool write() noexcept;

    std::filesystem::path path_;
    Value::Object document_;
    std::vector<Run> runs_;
    Clock::time_point last_{};
};

// Removes the folders of all but the newest `keep` live solves in `folder`.
void dropOldLiveSolves(const std::filesystem::path& folder, std::size_t keep) noexcept;

}  // namespace dsl::compute
