// `sweep labels` (Sweep.hpp): label sidecars for published sweep chunks and indexed long runs
// (core/SweepOrbitLabels.hpp), computed from the stored samples and final states; nothing is
// re-swept and no chunk is rewritten. Incremental: an archive that already has its sidecar is skipped,
// so the low-priority queue jobs submitted by submitSweepLabels pick up chunks as they publish.
// Address radices continue along each start in point order (continuation order); a sidecar written
// before they were stored gets them (and its orbits' starts) once. Each chunk also gets its ergodic averages
// (SweepErgodicLabels.hpp) once, in a sidecar of their own.
// docs/architecture/SWEEP_COLOURING.md.
#include <dynsyslab/workflow/Sweep.hpp>

#include "CampaignDesign.hpp"
#include "SolveSettings.hpp"
#include "SweepDesign.hpp"
#include "SweepErgodicLabels.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/DimensionalSystem.hpp>
#include <dynsyslab/core/ErgodicPartition.hpp>
#include <dynsyslab/core/OrbitLabels.hpp>
#include <dynsyslab/core/PeriodMapStatistics.hpp>
#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/SweepOrbitLabels.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <cmath>
#include <atomic>
#include <chrono>
#include <fstream>
#include <variant>
#include <map>
#include <optional>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace {
namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

struct Problem {
    std::vector<std::size_t> angles;   // the plotted component when the sweep wraps it
    std::size_t angle{};
    detail::SweepSettings::LabelExponent exponent;   // campaign.sweep.labels
};

// The long-time exponent of a chaotic orbit (labels "lyapunov":"period_map"): period_map_lyapunov from the last sample on
// the Taylor period map of the sweep's system (PeriodMapStatistics.hpp; Benettin et al. 1980). The map integrates the
// system's expressions with the job's driver; one period is checked against RK4 on the configured system, so a system
// whose driver enters in other units keeps the RK4 colour (the throw is caught by the caller).
double periodMapExponent(const json::Value& pointJob, const std::vector<double>& last, double lastTime, const Problem& problem) {
    if (pointJob.at("time").at("coordinate_system").string("automatic") != "automatic")
        throw std::invalid_argument("period-map exponent: native coordinates only");
    auto config = detail::jobSystemConfiguration(pointJob);
    const auto driven = core::createSystem(config);
    const auto& d = pointJob.at("system").at("driver");
    const double frequency = d.at("frequency_hz").number(0.0), pi = 3.14159265358979323846;
    const core::SinusoidalDriver drive{d.at("amplitude").number(0.0), frequency,
                                       d.at("phase_radians").number(0.0) + 2 * pi * frequency * lastTime};
    config.driver = {};
    const auto system = core::createSystem(config);
    const auto& e = problem.exponent;
    const core::TaylorPeriodMap map(*system, drive, {e.taylorOrder, e.stepsPerPeriod, problem.angles});
    // one period by RK4 on the configured, driven system
    const std::size_t n = last.size(), steps = 512;
    const double h = 1 / frequency / double(steps);
    std::vector<double> x = last, k1(n), k2(n), k3(n), k4(n), y(n);
    for (std::size_t s = 0; s < steps; ++s) {
        const double t = lastTime + double(s) * h;
        driven->rhs(t, x.data(), k1.data());
        for (std::size_t i = 0; i < n; ++i) y[i] = x[i] + h / 2 * k1[i];
        driven->rhs(t + h / 2, y.data(), k2.data());
        for (std::size_t i = 0; i < n; ++i) y[i] = x[i] + h / 2 * k2[i];
        driven->rhs(t + h / 2, y.data(), k3.data());
        for (std::size_t i = 0; i < n; ++i) y[i] = x[i] + h * k3[i];
        driven->rhs(t + h, y.data(), k4.data());
        for (std::size_t i = 0; i < n; ++i) x[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    }
    const auto image = map.flow(last, 1);
    for (std::size_t i = 0; i < n; ++i) {
        double diff = x[i] - image[i];
        if (std::find(problem.angles.begin(), problem.angles.end(), i) != problem.angles.end())
            diff = std::remainder(diff, 2 * pi);
        if (!(std::abs(diff) <= 1e-6 * (1 + std::abs(x[i])))) throw std::runtime_error("period-map exponent: the driver does not match");
    }
    core::PeriodMapLyapunovOptions o;
    o.transient = e.transient; o.blocks = e.blocks; o.blockLength = e.blockLength;
    return core::periodMapLyapunov(map, last, o).exponent;
}

// Labels of one orbit from its samples (count x dimension) and the system at its parameter value.
core::SweepOrbitLabel labelOrbit(const json::Value& pointJob, const double* samples, std::size_t count,
                                 std::size_t dimension, double lastTime, const Problem& problem) {
    core::SweepOrbitLabel label;
    core::OrbitCycleOptions cycles;
    cycles.angles = problem.angles;
    cycles.maxPeriod = std::size_t(core::settings::number("sweeps", "labels.longest_period"));
    cycles.maxBands = std::size_t(core::settings::number("sweeps", "labels.most_bands"));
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
        if (problem.exponent.periodMap && structure.period == 0) {
            try { label.exponent = periodMapExponent(pointJob, last, lastTime, problem); }
            catch (const std::exception&) {}   // keeps the RK4 exponent
        }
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
    problem.exponent = settings.labelExponent;
    if (settings.wrapPeriod > 0) problem.angles = {settings.valueComponent};
    return problem;
}

// One sweep to label: its plan, plotting problem and published chunks.
struct SweepInput {
    std::string id;
    json::Value job;
    Problem problem;
    std::vector<fs::path> chunks;
};

SweepInput sweepInput(const fs::path& statusPath) {
    const auto status = json::load(statusPath.wstring());
    SweepInput input;
    input.id = status.at("sweep_id").string();
    const auto source = statusPath.parent_path().parent_path().parent_path();
    const auto plan = core::CampaignRegistry(source / L"job_manager" / L"state.sqlite").plan(input.id);
    if (!plan) throw std::invalid_argument("the campaign registry of " + source.u8string() + " has no plan for sweep " + input.id);
    input.job = json::parse(plan->planJson);
    input.problem = problemOf(input.job);
    const auto folder = statusPath.parent_path() / L"chunks";
    if (fs::exists(folder))
        for (const auto& entry : fs::directory_iterator(folder))
            if (entry.path().extension() == L".npz") input.chunks.push_back(entry.path());
    std::sort(input.chunks.begin(), input.chunks.end());
    return input;
}

// Labels of one chunk's orbits from its samples; radices are added afterwards, in point order.
core::SweepOrbitLabels chunkLabels(const fs::path& path, const std::string& key, const SweepInput& input) {
    const auto started = Clock::now();
    const auto record = core::readSweepChunk(path);
    core::SweepOrbitLabels labels;
    labels.source = key; labels.dimension = record.dimension; labels.angles = input.problem.angles;
    std::map<std::size_t, json::Value> pointJobs;
    std::size_t sample = 0;
    const std::size_t width = std::max<std::size_t>(1, record.axisCount);
    for (std::size_t row = 0; row < record.orbitCount(); ++row) {
        const auto count = static_cast<std::size_t>(record.sampleCounts[row]);
        const auto point = static_cast<std::size_t>(record.orbitPoints[row]);
        auto found = pointJobs.find(point);
        if (found == pointJobs.end()) found = pointJobs.emplace(point, detail::campaignPointJob(input.job, point, input.id, "labels").job).first;
        while (sample < record.sampleOrbits.size() && static_cast<std::size_t>(record.sampleOrbits[sample]) < row) ++sample;
        core::SweepOrbitLabel label;
        if (count && sample + count <= record.sampleOrbits.size())
            label = labelOrbit(found->second, record.sampleStates.data() + sample * record.dimension, count,
                               record.dimension, record.sampleTimes[sample + count - 1], input.problem);
        else label.error = "no samples";
        label.row = row;
        label.coordinate = record.orbitCoordinates[row * width];
        label.start = row < record.orbitStarts.size() ? static_cast<long>(record.orbitStarts[row]) : 0;
        labels.orbits.push_back(std::move(label));
    }
    labels.seconds = std::chrono::duration<double>(Clock::now() - started).count();
    return labels;
}

// Runs task(i) for i < count on up to `threads` threads.
template <class Task> void parallelFor(std::size_t count, std::size_t threads, const Task& task) {
    threads = std::max<std::size_t>(1, std::min(threads, count));
    if (threads == 1) { for (std::size_t i = 0; i < count; ++i) task(i); return; }
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    std::exception_ptr failure;
    std::atomic<bool> failed{false};
    for (std::size_t t = 0; t < threads; ++t)
        pool.emplace_back([&] {
            for (std::size_t i; (i = next++) < count && !failed;)
                try { task(i); } catch (...) { if (!failed.exchange(true)) failure = std::current_exception(); }
        });
    for (auto& thread : pool) thread.join();
    if (failure) std::rethrow_exception(failure);
}

json::Value labelSweep(const fs::path& target, const SweepInput& input, std::size_t threads, std::size_t& labelled,
                       std::size_t& orbits, std::size_t& upgraded, std::size_t& ergodic) {
    const auto& id = input.id;
    const auto& chunks = input.chunks;
    const auto& problem = input.problem;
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
    // Chunks without a sidecar are labelled in parallel batches; radices and writing follow in point order,
    // so an interrupted run keeps every batch it finished.
    const std::size_t batch = std::max<std::size_t>(1, threads) * 4;
    for (std::size_t first = 0; first < chunks.size();) {
        std::vector<std::size_t> window, pending;
        std::size_t last = first;
        for (; last < chunks.size() && pending.size() < batch; ++last) {
            window.push_back(last);
            if (!fs::exists(core::sweepLabelsPath(target, fs::relative(chunks[last], target).generic_u8string()))) pending.push_back(last);
        }
        std::vector<core::SweepOrbitLabels> computed(pending.size());
        parallelFor(pending.size(), threads, [&](std::size_t i) {
            const auto& path = chunks[pending[i]];
            computed[i] = chunkLabels(path, fs::relative(path, target).generic_u8string(), input);
        });
        std::size_t next = 0;
        for (const auto index : window) {
            const auto& path = chunks[index];
            const auto key = fs::relative(path, target).generic_u8string();
            const auto sidecar = core::sweepLabelsPath(target, key);
            if (next < pending.size() && pending[next] == index) {
                auto& labels = computed[next++];
                for (auto& label : labels.orbits) advance(label);
                core::writeSweepLabels(sidecar, labels);
                ++fresh; orbits += labels.orbits.size();
                continue;
            }
            if (auto existing = core::readSweepLabels(sidecar)) {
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
            }   // unreadable or another schema: left alone
        }
        first = last;
    }
    const auto averaged = detail::writeChunkErgodic(target, chunks, problem.angles);
    labelled += fresh; upgraded += added; ergodic += averaged;
    return json::Value::Object{{"sweep_id", id}, {"chunks", static_cast<double>(chunks.size())},
                               {"labelled", static_cast<double>(fresh)}, {"radices_added", static_cast<double>(added)},
                               {"ergodic", static_cast<double>(averaged)}};
}

// Long runs indexed under `label` (sweep index-archives): their member orbits, one sidecar per archive.
json::Value labelRuns(const fs::path& target, const std::string& label, std::size_t& labelled, std::size_t& orbits,
                      std::size_t& upgraded, std::size_t& ergodic) {
    core::SweepPointIndex index(target / L"job_manager" / L"state.sqlite");
    std::map<std::string, json::Value> descriptions;
    for (const auto& group : index.settingsGroups()) descriptions[group.settingsKey] = json::parse(group.descriptionJson);
    std::size_t fresh = 0, total = 0, added = 0, averaged = 0;
    for (const auto& [member, record] : index.members(label)) {
        if (!record || record->branchKey != "solution_archive") continue;
        ++total;
        const auto key = record->chunkPath + "|" + std::to_string(record->sampleCount);
        const auto sidecar = core::sweepLabelsPath(target, key);
        const bool needsErgodic = !fs::exists(core::sweepErgodicPath(target, key));
        if (fs::exists(sidecar)) {   // a run has no continuation: its radices factor its period
            if (const auto existing = core::readSweepLabels(sidecar)) {
                std::vector<std::vector<std::size_t>> radices;
                for (const auto& orbit : existing->orbits) radices.push_back(radicesAfter(nullptr, orbit));
                if (core::addSweepLabelRadices(sidecar, radices, std::vector<long>(radices.size(), -1))) ++added;
            }
            if (!needsErgodic) continue;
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
        if (needsErgodic && detail::writeRunErgodic(target, key, states.data() + (rows - count) * dimension, count, dimension,
                                                    record->coordinate, problem.angles)) ++averaged;
        if (fs::exists(sidecar)) continue;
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
    labelled += fresh; upgraded += added; ergodic += averaged;
    return json::Value::Object{{"runs", label}, {"archives", static_cast<double>(total)}, {"labelled", static_cast<double>(fresh)},
                               {"radices_added", static_cast<double>(added)}, {"ergodic", static_cast<double>(averaged)}};
}

}  // namespace

json::Value labelSweeps(const fs::path& archiveRoot, const std::vector<std::string>& sweeps, const std::vector<std::string>& runs,
                        std::size_t threads) {
    const auto target = fs::absolute(archiveRoot);
    const auto started = Clock::now();
    std::size_t labelled = 0, orbits = 0, upgraded = 0, ergodic = 0;
    json::Value::Array items;
    std::vector<SweepInput> inputs;
    for (const auto& sweep : sweeps) {
        fs::path status = fs::u8path(sweep);
        if (!fs::exists(status)) status = core::sweepStatusPath(target, resolveSweepId(target, sweep));
        if (fs::is_directory(status)) status /= L"status.json";
        inputs.push_back(sweepInput(fs::absolute(status)));
    }
    {   // a root without an ergodic box gets one spanning every sweep listed, so all their averages compare
        std::vector<fs::path> all;
        std::vector<std::size_t> angles;
        for (const auto& input : inputs) {
            all.insert(all.end(), input.chunks.begin(), input.chunks.end());
            for (const auto a : input.problem.angles) if (std::find(angles.begin(), angles.end(), a) == angles.end()) angles.push_back(a);
        }
        detail::fixErgodicBox(target, all, angles);
    }
    for (const auto& input : inputs) items.push_back(labelSweep(target, input, threads, labelled, orbits, upgraded, ergodic));
    for (const auto& label : runs) items.push_back(labelRuns(target, label, labelled, orbits, upgraded, ergodic));
    return json::Value::Object{{"schema", "dynsyslab.sweep-labels/v1"}, {"labelled", static_cast<double>(labelled)},
        {"radices_added", static_cast<double>(upgraded)}, {"ergodic", static_cast<double>(ergodic)},
        {"orbits", static_cast<double>(orbits)}, {"seconds", std::chrono::duration<double>(Clock::now() - started).count()},
        {"items", json::Value(std::move(items))}};
}

namespace {
// The problem a clock is for: the sweep's, else the only one the root has. Null for a root without sweeps.
json::Value clockProblem(const fs::path& root, const std::string& sweep) {
    core::SweepPointIndex index(root / L"job_manager" / L"state.sqlite");
    std::string wanted;
    if (!sweep.empty()) {
        const auto status = json::load(core::sweepStatusPath(root, resolveSweepId(root, sweep)).wstring());
        wanted = status.at("sweep").at("settings_key").string();
    }
    std::map<std::string, json::Value> problems;
    for (const auto& group : index.settingsDescriptions())
        if (wanted.empty() || group.settingsKey == wanted) {
            auto problem = core::sweepClockProblem(json::parse(group.descriptionJson));
            problems.emplace(json::dump(problem), std::move(problem));
        }
    if (!sweep.empty() && problems.empty()) throw std::invalid_argument("sweep clock: sweep " + sweep + " has no recorded settings");
    if (problems.size() > 1) throw std::invalid_argument("sweep clock: the archive has sweeps of several systems or parameter values; name one with --sweep");
    return problems.empty() ? json::Value() : std::move(problems.begin()->second);
}
}  // namespace

json::Value writeSweepClock(const fs::path& archiveRoot, const fs::path& source, const std::string& key, double scale, const std::string& sweep) {
    if (!(scale > 0)) throw std::invalid_argument("sweep clock: --scale must be positive");
    const auto document = json::load(fs::absolute(source).wstring());
    // A band_merges report carries its flips, merges and accumulation point ready for the clock.
    const bool bandMerges = key.empty() && document.at("schema").string() == "dynsyslab.band-merges/v1";
    const auto& record = bandMerges ? document.at("clock") : key.empty() ? document : document.at(key);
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
    // Level zero (symmetry breaking and the crisis of the twins) and the openings of the forks at the superstable parameters.
    if (const auto& zero = record.at("level_zero"); zero.at("flip").number(0.0) != 0.0)
        clock.at("level_zero") = json::Value(json::Value::Object{{"flip", zero.at("flip").number() / scale}, {"merge", zero.at("merge").number(0.0) / scale}});
    if (const auto& forks = record.at("forks"); std::holds_alternative<json::Value::Array>(forks.storage())) {
        json::Value::Array scaled;
        for (const auto& fork : forks.array())
            scaled.push_back(json::Value::Object{{"parameter", fork.at("parameter").number() / scale}, {"from", fork.at("from").number()}, {"to", fork.at("to").number()}});
        clock.at("forks") = json::Value(std::move(scaled));
    }
    const auto root = fs::absolute(archiveRoot);
    const auto problem = clockProblem(root, sweep);
    if (!problem.isNull()) clock.at("problem") = problem;
    const auto path = problem.isNull() ? core::unnamedSweepClockPath(root) : core::sweepClockPath(root, problem);
    fs::create_directories(path.parent_path());
    auto temporary = path; temporary += L".tmp";
    { std::ofstream out(temporary, std::ios::binary | std::ios::trunc); out << json::dump(clock); }
    fs::rename(temporary, path);
    clock.at("path") = json::Value(path.generic_u8string());
    return clock;
}

}  // namespace dynsyslab::workflow
