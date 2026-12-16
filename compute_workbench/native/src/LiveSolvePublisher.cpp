#include "LiveSolvePublisher.hpp"

#include <dynsyslab/workflow/CurveCluster.hpp>

#include <windows.h>

#include <algorithm>
#include <fstream>

namespace dsl::compute {
namespace {

constexpr std::size_t kPreviews = 256;        // trajectories kept of one system
constexpr std::size_t kCoarse = 2048;         // samples of the whole trajectory
constexpr std::size_t kFine = 1024;           // consecutive samples at its end, for the spectrum

bool replaceFile(const std::filesystem::path& path, const char* bytes, std::size_t count) {
    auto temporary = path;
    temporary += L".next";
    {
        std::ofstream file(temporary, std::ios::binary | std::ios::trunc);
        file.write(bytes, static_cast<std::streamsize>(count));
        file.close();
        if (!file) return false;
    }
    return MoveFileExW(temporary.c_str(), path.c_str(), MOVEFILE_REPLACE_EXISTING) != FALSE;
}

// The columns shown: every state of a system, a few sites of a field.
std::vector<std::size_t> shownColumns(const dynsyslab::core::TrajectoryHeartbeat& data) {
    const bool field = data.system == "pde-field";
    const auto width = std::min<std::size_t>(data.dimension, field ? 4 : 16);
    std::vector<std::size_t> out;
    for (std::size_t k = 0; k < width; ++k) out.push_back(field ? (k + 1) * data.dimension / (width + 1) : k);
    return out;
}

std::string columnName(const dynsyslab::core::TrajectoryHeartbeat& data, std::size_t column) {
    return data.system == "pde-field" ? "Field site " + std::to_string(column)
        : column < data.stateNames.size() ? data.stateNames[column] : "x" + std::to_string(column + 1);
}

}  // namespace

LiveSolvePublisher::LiveSolvePublisher(std::filesystem::path path, std::string label) : path_(std::move(path)) {
    document_["schema"] = "dynsyslab.live-solve/v1";
    document_["title"] = std::move(label);
    document_["state"] = "Waiting for accepted samples";
}

void LiveSolvePublisher::plan(const Value& job) {
    runs_.clear();
    const auto add = [&](const Value& child, const std::string& batch) {
        Run run;
        run.batch = batch;
        run.system = child.at("system").at("name").string();
        run.label = child.at("ui_system_label").string(run.system.empty() ? "System" : run.system);
        run.coordinates = child.at("time").at("coordinate_system").string();
        const auto& initial = child.at("initial_conditions");
        run.trajectories = static_cast<std::size_t>(std::max(1.0, initial.at("count").number(1)));
        try { run.clusters = dynsyslab::workflow::clusterSizes(initial, run.trajectories); }
        catch (const std::exception&) { run.clusters = {run.trajectories}; }
        runs_.push_back(std::move(run));
    };
    const auto& batches = job.at("batches").array();
    for (std::size_t b = 0; b < batches.size(); ++b)
        for (const auto& child : batches[b].at("systems").array())
            add(child, batches[b].at("label").string("Batch " + std::to_string(b + 1)));
    if (batches.empty()) add(job, "Batch 1");
}

bool LiveSolvePublisher::start(const std::string& system) {
    if (path_.empty()) return false;
    std::error_code error;
    std::filesystem::create_directories(path_.parent_path(), error);
    document_["system"] = system;
    return !error && write();
}

void LiveSolvePublisher::publish(const dynsyslab::core::TrajectoryHeartbeat& data) noexcept {
    if (path_.empty() || !data.samples || !data.dimension) return;
    try {
        if (runs_.size() <= data.run) runs_.resize(data.run + 1);
        auto& run = runs_[data.run];
        if (run.trajectories < data.trajectoryCount) run.clusters = {run.trajectories = data.trajectoryCount};
        preview(run, data);
        const auto now = Clock::now();
        const bool due = !last_.time_since_epoch().count() || now - last_ >= std::chrono::milliseconds(300);
        if (!due && !(data.complete && data.trajectory + 1 == data.trajectoryCount)) return;
        stage(data);
        if (due && write()) last_ = now;
    } catch (...) {}
}

void LiveSolvePublisher::preview(Run& run, const dynsyslab::core::TrajectoryHeartbeat& data) {
    const auto columns = shownColumns(data);
    if (run.names.empty()) {
        run.width = columns.size();
        run.stride = (run.trajectories + kPreviews - 1) / kPreviews;
        for (const auto column : columns) run.names.push_back(columnName(data, column));
        if (run.system.empty()) run.system = run.label = std::string(data.system);
    }
    if (data.complete) ++run.finished;
    if (columns.size() != run.width || data.trajectory % run.stride) return;
    const auto now = Clock::now();
    const auto stored = run.previews.find(data.trajectory);
    if (!data.complete && stored != run.previews.end() && now - stored->second < std::chrono::milliseconds(300)) return;
    std::vector<double> table;
    const auto append = [&](std::size_t row) {
        table.push_back(data.time ? data.time[row] : static_cast<double>(row + 1));
        for (const auto column : columns) table.push_back(data.states[row * data.dimension + column]);
    };
    const auto stride = 1 + (data.samples - 1) / kCoarse;
    const auto fine = std::min(kFine, data.samples);
    table.reserve(2 + (data.samples / stride + 2 + fine) * (run.width + 1));
    table.push_back(0);
    table.push_back(static_cast<double>(run.width));
    for (std::size_t row = 0; row < data.samples; row += stride) append(row);
    if ((data.samples - 1) % stride) append(data.samples - 1);
    table[0] = static_cast<double>((table.size() - 2) / (run.width + 1));
    for (auto row = data.samples - fine; row < data.samples; ++row) append(row);
    const auto file = path_.parent_path()
        / ("trajectory-" + std::to_string(data.run) + "-" + std::to_string(data.trajectory) + ".f64");
    if (replaceFile(file, reinterpret_cast<const char*>(table.data()), table.size() * sizeof(double)))
        run.previews[data.trajectory] = now;
}

void LiveSolvePublisher::stage(const dynsyslab::core::TrajectoryHeartbeat& data) {
    const auto columns = shownColumns(data);
    const auto timeAt = [&](std::size_t row) { return data.time ? data.time[row] : static_cast<double>(row + 1); };
    Array names, times, states, spectrumTimes, spectrumValues;
    for (const auto column : columns) names.emplace_back(columnName(data, column));
    const auto append = [&](std::size_t row) {
        times.emplace_back(timeAt(row));
        for (const auto column : columns) states.emplace_back(data.states[row * data.dimension + column]);
    };
    const auto stride = 1 + (data.samples - 1) / 1536;
    for (std::size_t row = 0; row < data.samples; row += stride) append(row);
    if ((data.samples - 1) % stride) append(data.samples - 1);
    const auto window = std::min(kFine, data.samples);
    for (auto row = data.samples - window; row < data.samples; ++row) {
        spectrumTimes.emplace_back(timeAt(row));
        spectrumValues.emplace_back(data.states[row * data.dimension + columns.front()]);
    }
    document_["system"] = std::string(data.system);
    document_["trajectory"] = static_cast<double>(data.trajectory + 1);
    document_["trajectory_count"] = static_cast<double>(data.trajectoryCount);
    document_["discrete_clock"] = data.time == nullptr;
    document_["sample_count"] = static_cast<double>(data.samples);
    document_["state"] = "Integrating trajectory";
    document_["names"] = std::move(names);
    document_["time"] = std::move(times);
    document_["samples"] = std::move(states);
    document_["spectrum_time"] = std::move(spectrumTimes);
    document_["spectrum_samples"] = std::move(spectrumValues);
}

void LiveSolvePublisher::finish(const char* state, const std::vector<std::filesystem::path>& archives) noexcept {
    if (path_.empty()) return;
    try {
        document_["state"] = state;
        document_["finished"] = true;
        if (!archives.empty()) document_["archive"] = archives.back().u8string();
        // One archive a trajectory, in the order of the job; a campaign solves a system many times, and its archives are the job's.
        std::size_t planned = 0;
        for (const auto& run : runs_) planned += run.trajectories;
        if (planned == archives.size()) {
            auto next = archives.begin();
            for (auto& run : runs_) {
                run.archives.assign(next, next + static_cast<std::ptrdiff_t>(run.trajectories));
                next += static_cast<std::ptrdiff_t>(run.trajectories);
            }
        } else {
            Array all;
            for (const auto& archive : archives) all.emplace_back(archive.u8string());
            document_["archives"] = std::move(all);
        }
        (void)write();
    } catch (...) {}
}

bool LiveSolvePublisher::write() noexcept {
    try {
        Array runs;
        for (const auto& run : runs_) {
            Array names, clusters, previews, archives;
            for (const auto& name : run.names) names.emplace_back(name);
            for (const auto size : run.clusters) clusters.emplace_back(static_cast<double>(size));
            for (const auto& [trajectory, when] : run.previews) previews.emplace_back(static_cast<double>(trajectory));
            for (const auto& archive : run.archives) archives.emplace_back(archive.u8string());
            runs.emplace_back(Value::Object{{"label", run.label}, {"batch", run.batch}, {"system", run.system},
                {"coordinate_system", run.coordinates}, {"trajectories", static_cast<double>(run.trajectories)},
                {"finished", static_cast<double>(run.finished)}, {"clusters", std::move(clusters)}, {"names", std::move(names)},
                {"previews", std::move(previews)}, {"archives", std::move(archives)}});
        }
        document_["runs"] = std::move(runs);
        const auto text = dynsyslab::core::json::dump(Value(document_));
        return replaceFile(path_, text.data(), text.size());
    } catch (...) { return false; }
}

void dropOldLiveSolves(const std::filesystem::path& folder, std::size_t keep) noexcept {
    try {
        std::vector<std::pair<std::filesystem::file_time_type, std::filesystem::path>> solves;
        std::error_code error;
        for (const auto& entry : std::filesystem::directory_iterator(folder, error))
            if (entry.is_directory() && entry.path().filename().wstring().rfind(L"solve-", 0) == 0)
                solves.emplace_back(entry.last_write_time(), entry.path());
        std::sort(solves.rbegin(), solves.rend());
        for (std::size_t k = keep; k < solves.size(); ++k) std::filesystem::remove_all(solves[k].second, error);
    } catch (...) {}
}

}  // namespace dsl::compute
