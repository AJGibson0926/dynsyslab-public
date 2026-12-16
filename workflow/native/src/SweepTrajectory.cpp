#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/DimensionalSystem.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include "SweepDesign.hpp"
#include "SolveSettings.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;
constexpr double tau = 6.28318530717958647693;
constexpr double trajectoryPeriods = 24.0;
constexpr double majorRadius = 2.4;
constexpr double minorRadius = .75;

struct StrobeSeed {
    double time{};
    std::vector<double> state;
};

StrobeSeed chooseStrobeSeed(const fs::path& root, const json::Value& sweep, double parameter,
                           const json::Value& slice, double angle, std::size_t component, double wrap) {
    const auto context = detail::sweepKeyContext(sweep);
    core::SweepPointIndex index(root / "job_manager" / "state.sqlite");
    std::map<std::string, core::SweepChunkRecord> chunks;
    double best = std::numeric_limits<double>::infinity();
    StrobeSeed seed;
    const auto& axis = sweep.at("campaign").at("axes").array().front();
    const auto& grid = axis.at("values").array();
    if (grid.empty()) return seed;
    const double neighborhood = std::max(1e-10, .02 * std::abs(grid.front().number() - grid.back().number()));
    for (const auto& candidate : index.nearCoordinate(context.settingsKey, parameter)) {
        if (candidate.branchKey == "solution_archive" || std::abs(candidate.coordinate - parameter) > neighborhood) continue;
        if (!slice.isNull()) {
            const auto coordinates = json::parse(candidate.coordinatesJson).array();
            if (coordinates.size() < 2 || coordinates[1].number() != slice.number()) continue;
        }
        auto [where, inserted] = chunks.try_emplace(candidate.chunkPath);
        if (inserted) {
            try { where->second = core::readSweepChunk(root / fs::u8path(candidate.chunkPath)); }
            catch (const std::exception&) { continue; }
        }
        const auto& chunk = where->second;
        if (component >= chunk.dimension || candidate.orbitRow >= chunk.sampleCounts.size()) continue;
        const auto start = static_cast<std::size_t>(std::accumulate(chunk.sampleCounts.begin(),
            chunk.sampleCounts.begin() + candidate.orbitRow, 0.0));
        const auto end = std::min(chunk.sampleTimes.size(), start + std::size_t(chunk.sampleCounts[candidate.orbitRow]));
        for (auto i = start; i < end && (i + 1) * chunk.dimension <= chunk.sampleStates.size(); ++i) {
            const double difference = std::abs(std::remainder(chunk.sampleStates[i * chunk.dimension + component] - angle, wrap));
            const double score = difference / wrap + .25 * std::abs(candidate.coordinate - parameter) / neighborhood;
            if (score >= best) continue;
            best = score;
            seed.time = chunk.sampleTimes[i];
            if (axis.at("path").string() == "system.driver.frequency_hz" && parameter > 0.0)
                seed.time *= candidate.coordinate / parameter;
            seed.state.assign(chunk.sampleStates.begin() + i * chunk.dimension,
                chunk.sampleStates.begin() + (i + 1) * chunk.dimension);
        }
    }
    return seed;
}

struct TrajectoryProjection {
    json::Value::Array points, crossings;
    std::size_t period{};
    double branchDistance = std::numeric_limits<double>::infinity();
};

TrajectoryProjection projectTrajectory(const core::NpzRecord& archive, double period,
    double phase, double wrap, std::size_t component, double pickedAngle, double settleUntil,
    bool stroboscopic) {
    const auto times = archive.at("time").doubles();
    const auto& state = archive.at("values");
    if (state.shape.size() != 2 || state.shape[0] != times.size() || component >= state.shape[1]
        || times.size() < 17 || times.back() - times.front() < 2 * period) return {};
    const auto startTime = std::max({settleUntil, times.front(), times.back() - trajectoryPeriods * period});
    const auto first = std::lower_bound(times.begin(), times.end(), startTime);
    if (first == times.end()) return {};
    const auto begin = std::size_t(std::distance(times.begin(), first));
    for (auto i = begin ? begin - 1 : 0; i + 1 < times.size(); ++i)
        if (!(times[i+1] > times[i]) || times[i+1] - times[i] > period / 8) return {};
    const auto width = state.shape[1];
    const auto values = state.doubles();
    const auto point = [&](double stateValue, double drive) {
        const double theta = tau * std::remainder(stateValue, wrap) / wrap;
        const double radius = majorRadius + minorRadius * std::cos(theta);
        return json::Value::Array{radius * std::cos(drive), radius * std::sin(drive), minorRadius * std::sin(theta)};
    };
    TrajectoryProjection result;
    const auto stride = std::max<std::size_t>(1, (times.size() - begin) / 4000);
    for (auto i = begin; i < times.size(); i += stride)
        result.points.emplace_back(point(values[i * width + component],
            tau * std::remainder(times[i] / period, 1.0) + phase));

    // The sweep samples at t = nT. Drive phase on the torus includes the
    // forcing offset, so the matching meridian is phase, not always zero.
    std::vector<std::vector<double>> sectionStates;
    const auto firstCycle = std::ceil(startTime / period - 1e-9);
    const auto lastCycle = std::floor(times.back() / period + 1e-9);
    auto sample = times.begin() + begin;
    for (int cycle = 0; cycle <= int(trajectoryPeriods) && firstCycle + cycle <= lastCycle; ++cycle) {
        const double t = std::clamp((firstCycle + cycle) * period, times.front(), times.back());
        sample = std::lower_bound(sample, times.end(), t);
        if (sample == times.end()) break;
        const auto hi = std::size_t(sample - times.begin()), lo = hi ? hi - 1 : hi;
        const double u = hi == lo ? 0.0 : (t - times[lo]) / (times[hi] - times[lo]);
        std::vector<double> crossing(width);
        for (std::size_t j = 0; j < width; ++j) {
            const double a = values[lo * width + j], b = values[hi * width + j];
            crossing[j] = a + u * (j == component ? std::remainder(b-a, wrap) : b-a);
        }
        result.branchDistance = std::min(result.branchDistance, std::abs(std::remainder(crossing[component] - pickedAngle, wrap)));
        sectionStates.push_back(std::move(crossing));
    }
    if (!stroboscopic) return result;
    const auto n = sectionStates.size();
    const auto close = [&](std::size_t a, std::size_t b) {
        for (std::size_t j = 0; j < width; ++j) {
            const auto x = sectionStates[a][j], y = sectionStates[b][j];
            const auto distance = std::abs(j == component ? std::remainder(x-y, wrap) : x-y);
            if (!(distance < 2e-4 * (j == component ? 1.0 : std::max({1.0, std::abs(x), std::abs(y)}))))
                return false;
        }
        return true;
    };
    for (std::size_t p = 1; 3*p <= n; ++p) {
        bool repeats = true;
        for (std::size_t j = n - 2*p; j < n && repeats; ++j) repeats = close(j, j-p);
        if (repeats) { result.period = p; break; }
    }
    for (std::size_t i = result.period ? n-result.period : 0; i < n; ++i)
        result.crossings.emplace_back(point(sectionStates[i][component], phase));
    return result;
}

// Serialize archive lookup and publication within the Viewer process. Completed archives are
// published atomically through the ordinary solve job path.
std::mutex trajectorySolveMutex;

}  // namespace

json::Value sweepTrajectory(const fs::path& archiveRoot, const json::Value& request) {
    const auto parameter = request.at("parameter").number(std::numeric_limits<double>::quiet_NaN());
    const auto angle = request.at("ordinate").number(std::numeric_limits<double>::quiet_NaN());
    if (!std::isfinite(parameter) || !std::isfinite(angle)) throw std::invalid_argument("Select a finite parameter and angle.");
    const auto database = archiveRoot / "job_manager" / "state.sqlite";
    if (!fs::is_regular_file(database)) throw std::invalid_argument("The selected sweep has no registered archive.");
    const auto plan = core::CampaignRegistry(database).plan(request.at("source").string());
    if (!plan || plan->kind != "bifurcation_sweep") throw std::invalid_argument("The selected sweep has no registered plan.");
    const auto source = json::parse(plan->planJson);
    const auto& campaign = source.at("campaign");
    const auto& axes = campaign.at("axes").array();
    const auto& section = campaign.at("sweep");
    const double wrap = section.at("wrap_period").number();
    const auto component = static_cast<std::size_t>(section.at("value_component").number());
    const bool stroboscopic = section.at("sampling").string("stroboscopic") == "stroboscopic";
    if (axes.empty() || axes.size() > 2 || !(wrap > 0))
        throw std::invalid_argument("The torus view requires a wrapped coordinate and one or two parameter axes.");
    auto job = source;
    json::setPath(job, axes[0].at("path").string(), parameter * axes[0].at("scale").number(1.0));
    if (axes.size() == 2) {
        const auto slice = request.at("slice").number(std::numeric_limits<double>::quiet_NaN());
        if (!std::isfinite(slice)) throw std::invalid_argument("Select a parameter slice first.");
        json::setPath(job, axes[1].at("path").string(), slice * axes[1].at("scale").number(1.0));
    }
    const auto& driver = std::as_const(job).at("system").at("driver");
    const double frequency = driver.at("frequency_hz").number(), phase = driver.at("phase_rad").number(driver.at("phase_radians").number());
    if (!(frequency > 0.0)) throw std::invalid_argument("The torus view needs a periodic driver with positive frequency.");
    auto system = core::systemInCoordinates(core::createSystem(detail::jobSystemConfiguration(job)),
        std::as_const(job).at("time").at("coordinate_system").string("automatic"));
    const auto coordinates = system->coordinates();
    if (!coordinates.physicalTimeAvailable || !(coordinates.secondsPerModelTime > 0))
        throw std::invalid_argument("The system does not specify a physical time scale.");
    const double period = 1.0 / (frequency * coordinates.secondsPerModelTime);
    const auto relevant = [](const json::Value& spec) {
        return detail::sweepHash(json::Value::Array{spec.at("system"), spec.at("controller"), spec.at("estimator")});
    };
    const auto identity = relevant(job);
    const auto folder = archiveRoot / "solutions" / fs::u8path(system->configuration().identifier);
    const std::lock_guard<std::mutex> guard(trajectorySolveMutex);
    fs::path chosen;
    TrajectoryProjection nearest;
    std::error_code error;
    for (const auto& entry : fs::directory_iterator(folder, error)) {
        if (entry.path().extension() != L".npz") continue;
        try {
            const auto header = json::parse(core::readNpzIndex(entry.path()).metadataJson);
            const auto& resolved = std::as_const(header).at("run_provenance").at("resolved_job");
            if (resolved.isNull() || relevant(resolved) != identity ||
                std::abs(header.at("time_scale_to_seconds").number(1.0) - coordinates.secondsPerModelTime) > 1e-12)
                continue;
            auto projected = projectTrajectory(core::readNpz(entry.path()), period, phase, wrap, component, angle,
                -std::numeric_limits<double>::infinity(), stroboscopic);
            if (!projected.points.empty() && (chosen.empty() || projected.branchDistance < nearest.branchDistance)) {
                chosen = entry.path();
                nearest = std::move(projected);
            }
        } catch (const std::exception&) {}
    }
    const auto result = [&](const fs::path& file, bool reused, TrajectoryProjection projected) {
        return json::Value::Object{{"archive", file.generic_u8string()}, {"reused", reused},
            {"torus", std::move(projected.points)}, {"major_radius", majorRadius}, {"minor_radius", minorRadius},
            {"section_phase", stroboscopic ? json::Value(phase) : json::Value{}},
            {"section_points", std::move(projected.crossings)}, {"sampled_period", double(projected.period)}};
    };
    if (!chosen.empty()) return result(chosen, true, std::move(nearest));

    auto seed = chooseStrobeSeed(archiveRoot, source, parameter, request.at("slice"), angle, component, wrap);
    const bool seedFromSweep = !seed.state.empty();
    if (seed.state.empty()) {
        const auto initial = resolveOdeInitialConditions(job);
        if (initial.values.empty() || !initial.trajectoryCount)
            throw std::runtime_error("No initial state is available for the selected parameters.");
        seed.state.assign(initial.values.begin(), initial.values.begin() + initial.values.size() / initial.trajectoryCount);
        seed.time = std::as_const(job).at("time").at("start").number();
    }
    const double settled = seed.time + (seedFromSweep ? 0.0 : 64.0) * period;
    auto& time = job.at("time");
    time.at("start") = seed.time;
    time.at("stop") = settled + trajectoryPeriods * period;
    time.at("output_step") = period / 64.0;
    for (const auto* field : {"output_times", "transient_cycles", "retained_cycles", "samples_per_cycle",
                              "cycle_frequency_hz", "retained_start"})
        time.object().erase(field);
    json::Value::Array initial;
    for (const auto value : seed.state) initial.emplace_back(value);
    job.at("initial_conditions") = json::Value::Object{{"mode", "explicit"}, {"count", 1.0},
        {"values", json::Value::Array{json::Value(std::move(initial))}}};
    for (const auto* field : {"batch", "campaign", "preflight", "queue"}) job.object().erase(field);
    job.at("label") = "sweep-point-trajectory";
    const auto run = executeJob(job, archiveRoot);
    if (run.archives.empty()) throw std::runtime_error("The solver produced no trajectory archive.");
    auto projected = projectTrajectory(core::readNpz(run.archives.front()), period, phase, wrap, component, angle, settled, stroboscopic);
    return result(run.archives.front(), false, std::move(projected));
}

}  // namespace dynsyslab::workflow
