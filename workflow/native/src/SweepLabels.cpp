// `sweep labels` (Sweep.hpp): label sidecars for published sweep chunks and indexed long runs
// (core/SweepOrbitLabels.hpp), computed from the stored samples and final states; nothing is
// re-swept and no chunk is rewritten. Incremental: an archive that already has its sidecar is skipped,
// so the low-priority queue jobs submitted by submitSweepLabels pick up chunks as they publish.
// Address radices continue along each start in point order (continuation order); a sidecar written
// before they were stored gets them (and its orbits' starts) once.
// docs/architecture/SWEEP_COLOURING.md.
#include <dynsyslab/workflow/Sweep.hpp>

#include "CampaignDesign.hpp"
#include "SolveSettings.hpp"
#include "SweepDesign.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/DimensionalSystem.hpp>
#include <dynsyslab/core/OrbitLabels.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <variant>
#include <map>
#include <optional>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

struct Problem {
    std::vector<std::size_t> angles;   // the plotted component when the sweep wraps it
    std::size_t angle{};
};

// Labels of one orbit from its samples (count x dimension) and the system at its parameter value.
core::SweepOrbitLabel labelOrbit(const json::Value& pointJob, const double* samples, std::size_t count,
                                 std::size_t dimension, double lastTime, const Problem& problem) {
    core::SweepOrbitLabel label;
    core::OrbitCycleOptions cycles;
    cycles.angles = problem.angles;
    const auto structure = core::orbitCycles(samples, count, dimension, cycles);
    label.period = structure.period; label.bands = structure.bands;
    label.centroids = structure.centroids; label.diameter = structure.diameter;
    try {
        const auto system = core::systemInCoordinates(core::createSystem(detail::jobSystemConfiguration(pointJob)),
                                                      pointJob.at("time").at("coordinate_system").string("automatic"));
        const double frequency = pointJob.at("system").at("driver").at("frequency_hz").number(0.0);
        core::OrbitDynamicsOptions options;
        options.angle = problem.angles.empty() ? dimension : problem.angle;
        const std::vector<double> last(samples + (count - 1) * dimension, samples + count * dimension);
        const auto dynamics = core::orbitDynamics(*system, frequency, lastTime, last, structure.period, options);
        label.resonance = dynamics.kind;
        label.multiplierReal = dynamics.multiplier.real(); label.multiplierImag = dynamics.multiplier.imag();
        label.exponent = dynamics.exponent; label.meanAngle = dynamics.meanAngle;
        label.angleSpan = dynamics.angleSpan; label.winding = dynamics.winding;
        label.mirrorDistance = dynamics.mirrorDistance;
    } catch (const std::exception& error) { label.error = error.what(); }
    return label;
}

// Radices of an orbit continuing `previous` (null: none) along its chain; core::addressRadices decides.
struct ChainEnd { std::vector<std::size_t> radices; core::OrbitClass kind; };
std::vector<std::size_t> radicesAfter(const ChainEnd* previous, const core::SweepOrbitLabel& label) {
    std::vector<core::LabelledOrbit> pair;
    if (previous) {
        core::LabelledOrbit before; before.chain = "c"; before.kind = previous->kind; before.radices = &previous->radices;
        pair.push_back(before);
    }
    core::LabelledOrbit orbit; orbit.chain = "c"; orbit.bands = label.bands; orbit.kind = core::classifyOrbit(label);
    pair.push_back(orbit);
    return core::addressRadices(pair).back();
}

Problem problemOf(const json::Value& job) {
    const auto settings = detail::sweepSettings(job);
    Problem problem;
    problem.angle = settings.valueComponent;
    if (settings.wrapPeriod > 0) problem.angles = {settings.valueComponent};
    return problem;
}

json::Value labelSweep(const fs::path& target, const fs::path& statusPath, std::size_t& labelled, std::size_t& orbits,
                       std::size_t& upgraded) {
    const auto status = json::load(statusPath.wstring());
    const auto id = status.at("sweep_id").string();
    const auto source = statusPath.parent_path().parent_path().parent_path();
    const auto plan = core::CampaignRegistry(source / L"job_manager" / L"state.sqlite").plan(id);
    if (!plan) throw std::invalid_argument("the campaign registry of " + source.u8string() + " has no plan for sweep " + id);
    const auto job = json::parse(plan->planJson);
    const auto problem = problemOf(job);
    std::vector<fs::path> chunks;
    const auto folder = statusPath.parent_path() / L"chunks";
    if (fs::exists(folder))
        for (const auto& entry : fs::directory_iterator(folder))
            if (entry.path().extension() == L".npz") chunks.push_back(entry.path());
    std::sort(chunks.begin(), chunks.end());
    std::size_t fresh = 0, added = 0;
    // The last orbit of each start (continuation chain), in point order: its radices continue.
    std::map<long, ChainEnd> ends;
    const auto advance = [&](core::SweepOrbitLabel& label) {
        const auto found = ends.find(label.start);
        if (!label.hasRadices) {
            label.radices = label.bands ? radicesAfter(found == ends.end() ? nullptr : &found->second, label)
                                        : std::vector<std::size_t>{};
            label.hasRadices = true;
        }
        ends[label.start] = {label.radices, core::classifyOrbit(label)};
    };
    for (const auto& path : chunks) {
        const auto key = fs::relative(path, target).generic_u8string();
        const auto sidecar = core::sweepLabelsPath(target, key);
        if (auto existing = fs::exists(sidecar) ? core::readSweepLabels(sidecar) : std::nullopt) {
            bool complete = true;
            for (const auto& label : existing->orbits) complete = complete && label.hasRadices && label.start >= 0;
            if (!complete) {   // written before radices were stored: add them once, from the chunk's starts
                const auto record = core::readSweepChunk(path);
                std::vector<std::vector<std::size_t>> radices;
                std::vector<long> starts;
                for (auto& label : existing->orbits) {
                    label.start = label.row < record.orbitStarts.size() ? static_cast<long>(record.orbitStarts[label.row]) : 0;
                    label.hasRadices = false;
                    advance(label);
                    radices.push_back(label.radices); starts.push_back(label.start);
                }
                if (core::addSweepLabelRadices(sidecar, radices, starts)) ++added;
            } else for (auto& label : existing->orbits) advance(label);
            continue;
        }
        if (fs::exists(sidecar)) continue;   // unreadable or another schema: left alone
        const auto started = Clock::now();
        const auto record = core::readSweepChunk(path);
        core::SweepOrbitLabels labels;
        labels.source = key; labels.dimension = record.dimension; labels.angles = problem.angles;
        std::map<std::size_t, json::Value> pointJobs;
        std::size_t sample = 0;
        const std::size_t width = std::max<std::size_t>(1, record.axisCount);
        for (std::size_t row = 0; row < record.orbitCount(); ++row) {
            const auto count = static_cast<std::size_t>(record.sampleCounts[row]);
            const auto point = static_cast<std::size_t>(record.orbitPoints[row]);
            auto found = pointJobs.find(point);
            if (found == pointJobs.end()) found = pointJobs.emplace(point, detail::campaignPointJob(job, point, id, "labels").job).first;
            while (sample < record.sampleOrbits.size() && static_cast<std::size_t>(record.sampleOrbits[sample]) < row) ++sample;
            core::SweepOrbitLabel label;
            if (count && sample + count <= record.sampleOrbits.size())
                label = labelOrbit(found->second, record.sampleStates.data() + sample * record.dimension, count,
                                   record.dimension, record.sampleTimes[sample + count - 1], problem);
            else label.error = "no samples";
            label.row = row;
            label.coordinate = record.orbitCoordinates[row * width];
            label.start = row < record.orbitStarts.size() ? static_cast<long>(record.orbitStarts[row]) : 0;
            advance(label);
            labels.orbits.push_back(std::move(label));
        }
        labels.seconds = std::chrono::duration<double>(Clock::now() - started).count();
        core::writeSweepLabels(sidecar, labels);
        ++fresh; orbits += labels.orbits.size();
    }
    labelled += fresh; upgraded += added;
    return json::Value::Object{{"sweep_id", id}, {"chunks", static_cast<double>(chunks.size())},
                               {"labelled", static_cast<double>(fresh)}, {"radices_added", static_cast<double>(added)}};
}

// Long runs indexed under `label` (sweep index-archives): their member orbits, one sidecar per archive.
json::Value labelRuns(const fs::path& target, const std::string& label, std::size_t& labelled, std::size_t& orbits,
                      std::size_t& upgraded) {
    core::SweepPointIndex index(target / L"job_manager" / L"state.sqlite");
    std::map<std::string, json::Value> descriptions;
    for (const auto& group : index.settingsGroups()) descriptions[group.settingsKey] = json::parse(group.descriptionJson);
    std::size_t fresh = 0, total = 0, added = 0;
    for (const auto& [member, record] : index.members(label)) {
        if (!record || record->branchKey != "solution_archive") continue;
        ++total;
        const auto key = record->chunkPath + "|" + std::to_string(record->sampleCount);
        const auto sidecar = core::sweepLabelsPath(target, key);
        if (fs::exists(sidecar)) {   // a run has no continuation: its radices factor its period
            if (const auto existing = core::readSweepLabels(sidecar)) {
                std::vector<std::vector<std::size_t>> radices;
                for (const auto& orbit : existing->orbits) radices.push_back(radicesAfter(nullptr, orbit));
                if (core::addSweepLabelRadices(sidecar, radices, std::vector<long>(radices.size(), -1))) ++added;
            }
            continue;
        }
        const auto started = Clock::now();
        const auto& description = descriptions.at(record->settingsKey);
        const auto& axis = description.at("axes").array().front().array();
        json::Value pointJob(json::Value::Object{{"system", description.at("system")},
            {"time", json::Value(json::Value::Object{{"coordinate_system", "dimensional"}})}});
        json::setPath(pointJob, axis.front().string(), json::Value(record->coordinate * axis.at(1).number(1.0)));
        const auto archive = core::readNpz(target / fs::u8path(record->chunkPath));
        const auto& values = archive.at("values");
        if (values.shape.size() != 2) continue;
        const auto states = values.doubles();
        const std::size_t rows = values.shape[0], dimension = values.shape[1], count = std::min(record->sampleCount, rows);
        Problem problem;   // runs join pendulum-like sweeps whose plotted angle is component 0
        problem.angles = {0};
        const auto times = archive.at("time").doubles();
        const double lastTime = times.size() == rows ? times.back() : 0.0;
        core::SweepOrbitLabels labels;
        labels.source = key; labels.dimension = dimension; labels.angles = problem.angles;
        auto orbit = labelOrbit(pointJob, states.data() + (rows - count) * dimension, count, dimension, lastTime, problem);
        orbit.coordinate = record->coordinate;
        orbit.radices = radicesAfter(nullptr, orbit); orbit.hasRadices = true;
        labels.orbits.push_back(std::move(orbit));
        labels.seconds = std::chrono::duration<double>(Clock::now() - started).count();
        core::writeSweepLabels(sidecar, labels);
        ++fresh; ++orbits;
    }
    labelled += fresh; upgraded += added;
    return json::Value::Object{{"runs", label}, {"archives", static_cast<double>(total)}, {"labelled", static_cast<double>(fresh)},
                               {"radices_added", static_cast<double>(added)}};
}

}  // namespace

json::Value labelSweeps(const fs::path& archiveRoot, const std::vector<std::string>& sweeps, const std::vector<std::string>& runs) {
    const auto target = fs::absolute(archiveRoot);
    const auto started = Clock::now();
    std::size_t labelled = 0, orbits = 0, upgraded = 0;
    json::Value::Array items;
    for (const auto& sweep : sweeps) {
        fs::path status = fs::u8path(sweep);
        if (!fs::exists(status)) status = core::sweepStatusPath(target, resolveSweepId(target, sweep));
        if (fs::is_directory(status)) status /= L"status.json";
        items.push_back(labelSweep(target, fs::absolute(status), labelled, orbits, upgraded));
    }
    for (const auto& label : runs) items.push_back(labelRuns(target, label, labelled, orbits, upgraded));
    return json::Value::Object{{"schema", "dynsyslab.sweep-labels/v1"}, {"labelled", static_cast<double>(labelled)},
        {"radices_added", static_cast<double>(upgraded)},
        {"orbits", static_cast<double>(orbits)}, {"seconds", std::chrono::duration<double>(Clock::now() - started).count()},
        {"items", json::Value(std::move(items))}};
}

json::Value writeSweepClock(const fs::path& archiveRoot, const fs::path& source, const std::string& key, double scale) {
    if (!(scale > 0)) throw std::invalid_argument("sweep clock: --scale must be positive");
    const auto document = json::load(fs::absolute(source).wstring());
    const auto& record = key.empty() ? document : document.at(key);
    const auto values = [&](const json::Value& list) {
        json::Value::Array result;
        const auto add = [&](const json::Value& item) {
            const double value = std::holds_alternative<double>(item.storage()) ? item.number() : item.at("amplitude").number(0.0);
            if (value != 0.0) result.emplace_back(value / scale);
        };
        if (std::holds_alternative<json::Value::Array>(list.storage())) for (const auto& item : list.array()) add(item);
        else if (std::holds_alternative<json::Value::Object>(list.storage())) for (const auto& [name, item] : list.object()) add(item);
        std::sort(result.begin(), result.end(), [](const json::Value& a, const json::Value& b) { return a.number() < b.number(); });
        return json::Value(std::move(result));
    };
    const auto flips = values(record.at("flips")), merges = values(record.at("merges"));
    if (flips.array().empty() && merges.array().empty()) throw std::invalid_argument(source.u8string() + " has no flips or merges");
    double accumulation = record.at("inf").number(record.at("accumulation").number(0.0)) / scale;
    json::Value clock(json::Value::Object{{"schema", "dynsyslab.sweep-clock/v1"}, {"flips", flips}, {"merges", merges},
        {"accumulation", accumulation}, {"source", fs::absolute(source).generic_u8string() + (key.empty() ? "" : "#" + key)}});
    const auto path = core::sweepClockPath(fs::absolute(archiveRoot));
    fs::create_directories(path.parent_path());
    auto temporary = path; temporary += L".tmp";
    { std::ofstream out(temporary, std::ios::binary | std::ios::trunc); out << json::dump(clock); }
    fs::rename(temporary, path);
    clock.at("path") = json::Value(path.generic_u8string());
    return clock;
}

}  // namespace dynsyslab::workflow
