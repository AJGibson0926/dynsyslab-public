// One chunk of a parameter sweep (SweepDesign.hpp): every orbit (point x start) not yet in the point
// store is integrated through its transient and reduced to section samples (core/SectionSampling.hpp);
// the computed orbits are published as one immutable chunk archive (core/SweepResults.hpp) and
// recorded in the point store (core/SweepPointIndex.hpp); a campaign manifest and a registry record
// follow. Known orbits are reused, never recomputed.
#include "SweepDesign.hpp"

#include "CampaignDesign.hpp"
#include "SolveSettings.hpp"
#include "SweepRepeats.hpp"
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/DimensionalSystem.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/Hierarchy.hpp>
#include <dynsyslab/core/SweepResults.hpp>
#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow::detail {
namespace {

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

json::Value originalPlan(const json::Value& job) {
    json::Value plan = job;
    plan.at("campaign").object().erase("point_range");
    plan.object().erase("queue");
    return plan;
}

bool finite(const std::vector<double>& values) {
    for (const double value : values) if (!std::isfinite(value)) return false;
    return !values.empty();
}

// Numeric coordinates as they are; any other axis value (a preset name) as its index on the axis.
std::vector<double> numericCoordinates(const std::vector<json::Value>& coordinates, std::size_t point,
                                       const std::vector<std::size_t>& sizes) {
    std::vector<double> result;
    std::size_t divisor = 1;
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        const double index = static_cast<double>((point / divisor) % sizes[axis]);
        divisor *= sizes[axis];
        result.push_back(std::holds_alternative<double>(coordinates[axis].storage())
                             ? coordinates[axis].number() : index);
    }
    return result;
}

core::SectionSampling sectionSampling(const json::Value& child, const SweepSettings& settings) {
    const auto& time = child.at("time");
    core::SectionSampling sampling;
    const double frequency = time.at("cycle_frequency_hz").number(0.0);
    if (!(frequency > 0.0)) throw std::invalid_argument("a sweep point needs a positive driver frequency");
    sampling.mode = settings.mode;
    sampling.period = 1.0 / frequency;
    sampling.transientCycles = static_cast<std::size_t>(time.at("transient_cycles").number(0.0));
    sampling.retainedCycles = static_cast<std::size_t>(time.at("retained_cycles").number(1.0));
    sampling.samplesPerCycle = static_cast<std::size_t>(time.at("samples_per_cycle").number(1.0));
    sampling.cyclesPerBlock = settings.cyclesPerBlock;
    sampling.component = settings.sectionComponent;
    sampling.value = settings.sectionValue;
    sampling.direction = settings.sectionDirection;
    sampling.convergence = settings.transient;  // adaptive transient, when campaign.sweep.transient is set
    return sampling;
}

std::string stateHash(const std::vector<double>& state) { return sweepStateHash(state); }

// Immutable chunk archives, read once per chunk run (final states of reused orbits).
class ChunkReader {
public:
    explicit ChunkReader(fs::path root) : root_(std::move(root)) {}
    std::vector<double> finalState(const core::SweepPointRecord& orbit) {
        auto& record = cache_[orbit.chunkPath];
        if (!record) record = std::make_shared<core::SweepChunkRecord>(core::readSweepChunk(root_ / fs::u8path(orbit.chunkPath)));
        const auto row = orbit.orbitRow, dimension = record->dimension;
        if (row >= record->orbitCount()) throw std::runtime_error("point store names a missing orbit row");
        return {record->finalStates.begin() + static_cast<std::ptrdiff_t>(row * dimension),
                record->finalStates.begin() + static_cast<std::ptrdiff_t>((row + 1) * dimension)};
    }
private:
    fs::path root_;
    std::map<std::string, std::shared_ptr<core::SweepChunkRecord>> cache_;
};

}  // namespace

CampaignResult executeSweepChunk(const json::Value& job, const fs::path& archiveRoot, const fs::path& progressPath,
                                 const core::ExecutionContext* execution) {
    const auto context = sweepKeyContext(job);
    const auto& settings = context.settings;
    const std::size_t total = campaignPointCount(job);
    const auto [first, count] = campaignPointRange(job);
    const auto& sizes = context.sizes;
    const std::size_t starts = context.startCount, line = context.line;
    CampaignResult result;
    result.label = job.at("label").string("sweep");
    const std::string stamp = timestamp();
    result.id = job.at("campaign").at("id").string(core::stableIdentifier(result.label + "|" + stamp + "|" + uniqueToken() + "|campaign"));
    const std::string kind = job.at("campaign").at("kind").string("bifurcation_sweep");
    const auto database = archiveRoot / L"job_manager" / L"state.sqlite";
    core::CampaignRegistry registry(database);
    registry.registerPlan({result.id, result.label, kind, total, json::dump(originalPlan(job)), {}});
    core::SweepPointIndex index(database);
    index.recordSettings(context.settingsKey, context.system, json::dump(context.description));
    const auto folder = core::sweepDirectory(archiveRoot, result.id);
    const auto chunkName = core::sweepChunkFileName(first, first + count - 1);
    const auto chunkPath = folder / L"chunks" / core::wide(chunkName);
    const std::string chunkRelative = fs::relative(chunkPath, archiveRoot).generic_u8string();

    const auto orbits = sweepOrbits(job, context, first, count);
    std::vector<std::string> keys;
    for (const auto& orbit : orbits) keys.push_back(orbit.orbitKey);
    auto known = index.find(keys);
    ChunkReader reader(archiveRoot);

    auto lastReport = Clock::now() - std::chrono::hours(1);
    auto lastStatus = lastReport;
    std::size_t completed = 0;
    const auto report = [&](double fraction, bool now) {
        if (!now && Clock::now() - lastReport < std::chrono::seconds(1)) {
            if (execution) execution->checkpoint();
            return;
        }
        lastReport = Clock::now();
        const double overall = (static_cast<double>(completed) + fraction) / static_cast<double>(count);
        const std::string message = "Sweep point " + std::to_string(first + completed + 1) + " of "
            + std::to_string(total) + " (chunk " + std::to_string(completed + 1) + "/" + std::to_string(count) + ")";
        atomicProgress(progressPath, overall, completed, count, message);
        if (execution) execution->report({"sweep", message, overall, completed, count});
        writeSweepHeartbeat(folder, first, count, completed, fraction);
        // The status file is rewritten at most every status interval; calling more often only re-reads it.
        if (Clock::now() - lastStatus >= std::chrono::duration<double>(settings.statusIntervalSeconds)) {
            lastStatus = Clock::now();
            try { (void)refreshSweepStatus(archiveRoot, result.id); } catch (const std::exception&) {}
        }
    };

    std::vector<core::SweepPointRecord> computed;
    std::size_t reused = 0;
    if (core::sweepChunkAvailable(chunkPath)) {
        // A rerun after the archive was published: (re)record its orbits, which is idempotent.
        const auto record = core::readSweepChunk(chunkPath);
        // Transient used per orbit, from the archive's notes (-1 for archives written before it was noted).
        const auto* noted = std::get_if<json::Value::Array>(&record.metadata.at("orbits").storage());
        const auto transientOf = [noted](std::size_t row) {
            return noted && row < noted->size()
                ? static_cast<long long>((*noted)[row].at("transient_cycles").number(-1.0)) : -1LL;
        };
        for (std::size_t row = 0; row < record.orbitCount(); ++row) {
            const auto point = static_cast<std::size_t>(record.orbitPoints[row]);
            const auto start = static_cast<std::size_t>(record.orbitStarts[row]);
            const auto& orbit = orbits.at((point - first) * starts + start);
            computed.push_back({orbit.orbitKey, context.settingsKey, orbit.branchKey,
                json::dump(json::Value(orbit.coordinates)), orbit.coordinate, start,
                stateHash({record.initialStates.begin() + static_cast<std::ptrdiff_t>(row * record.dimension),
                           record.initialStates.begin() + static_cast<std::ptrdiff_t>((row + 1) * record.dimension)}),
                orbit.origin, chunkRelative, row, result.id, static_cast<std::size_t>(record.sampleCounts[row]), {},
                transientOf(row)});
        }
    } else {
        core::SweepChunkRecord record;
        record.sweepId = result.id; record.firstPoint = first; record.pointCount = count;
        record.axisCount = sizes.size();
        json::Value::Array notes;
        std::vector<std::vector<double>> carried(starts);  // continuation: previous point's final state per start
        std::map<std::string, std::vector<core::SweepPointRecord>> branches;
        report(0.0, true);
        for (std::size_t local = 0; local < count; ++local) {
            const std::size_t point = first + local;
            std::unique_ptr<core::ODESystem> system;
            json::Value child;
            for (std::size_t start = 0; start < starts; ++start) {
                const auto& orbit = orbits[local * starts + start];
                if (const auto found = known.find(orbit.orbitKey); found != known.end()) {
                    ++reused;
                    if (settings.continuation) carried[start] = reader.finalState(found->second);
                    continue;
                }
                if (!system) {
                    child = campaignPointJob(job, point, result.id, result.label).job;
                    system = core::systemInCoordinates(core::createSystem(jobSystemConfiguration(child)),
                                                       child.at("time").at("coordinate_system").string("automatic"));
                    if (settings.valueComponent >= system->descriptor().stateDimension)
                        throw std::invalid_argument("campaign.sweep.value_component lies outside the state");
                    if (!record.dimension) record.dimension = system->descriptor().stateDimension;
                }
                const std::size_t dimension = system->descriptor().stateDimension;
                // Continuation: from the nearest earlier point of the branch, which is the previous
                // point of this line or a known orbit between it and this point.
                std::vector<double> initial;
                std::string origin = "initial_conditions";
                double continuedFrom = orbit.coordinate;
                const bool lineStart = point % line == 0;
                const bool joined = lineStart && orbit.origin != orbit.coordinate;  // joins a known branch
                if (settings.continuation && (!lineStart || joined)) {
                    bool inclusive = false, segmentStart = false;
                    if (!lineStart) {
                        // The point before, or at a segment start the previous segment's start (SweepDesign.hpp).
                        const std::size_t before = sweepPreviousPoint(point, line, settings.segments);
                        const auto previous = sweepOrbits(job, context, before, 1).at(start);
                        if (local > 0 && before == point - 1) initial = carried[start];
                        else if (const auto found = index.find({previous.orbitKey}); !found.empty())
                            initial = reader.finalState(found.begin()->second);
                        else throw std::runtime_error("sweep continuation needs point " + std::to_string(before)
                                                      + ", which is not published yet");
                        continuedFrom = previous.coordinate;
                        // A segment start follows the coarse pass only: the points between belong to the
                        // previous segment, which may or may not have run yet.
                        segmentStart = before != point - 1;
                    } else {
                        continuedFrom = orbit.origin;
                        inclusive = true;
                    }
                    // The nearest known orbit of the branch between there and this point, if any.
                    auto& onBranch = branches[orbit.branchKey];
                    if (onBranch.empty() && !segmentStart) onBranch = index.byBranch(orbit.branchKey);
                    static const std::vector<core::SweepPointRecord> none;
                    const double from = continuedFrom;
                    const core::SweepPointRecord* nearest = nullptr;
                    double nearestBehind = 0.0;
                    for (const auto& candidate : segmentStart ? none : onBranch) {
                        if (candidate.origin != orbit.origin) continue;
                        const double ahead = context.direction * (candidate.coordinate - from);
                        const double behind = context.direction * (orbit.coordinate - candidate.coordinate);
                        if ((ahead > 0 || (inclusive && ahead == 0)) && behind > 0 && (!nearest || behind < nearestBehind)) {
                            nearest = &candidate;
                            nearestBehind = behind;
                        }
                    }
                    if (nearest) {
                        initial = reader.finalState(*nearest);
                        continuedFrom = nearest->coordinate;
                    }
                    if (finite(initial)) origin = "continued";
                    else { initial.clear(); continuedFrom = orbit.coordinate; }
                }
                if (initial.empty()) initial = orbit.startState;
                if (initial.size() != dimension) throw std::invalid_argument("a sweep start has the wrong dimension");
                const auto samples = core::sampleSection(*system, initial, child.at("time").at("start").number(0.0),
                    solveSettings(child).integration, sectionSampling(child, settings), execution,
                    [&](double fraction) { report((static_cast<double>(start) + fraction) / static_cast<double>(starts), false); });
                const std::size_t row = record.orbitCount(), rows = samples.times.size();
                for (std::size_t sample = 0; sample < rows; ++sample) {
                    record.sampleOrbits.push_back(static_cast<double>(row));
                    record.sampleTimes.push_back(samples.times[sample]);
                    const double* state = samples.states.data() + sample * dimension;
                    record.sampleStates.insert(record.sampleStates.end(), state, state + dimension);
                    record.values.push_back(core::wrapToPeriod(state[settings.valueComponent], settings.wrapPeriod));
                }
                const auto numeric = numericCoordinates(orbit.coordinates, point, sizes);
                record.orbitPoints.push_back(static_cast<double>(point));
                record.orbitStarts.push_back(static_cast<double>(start));
                record.orbitCoordinates.insert(record.orbitCoordinates.end(), numeric.begin(), numeric.end());
                record.initialStates.insert(record.initialStates.end(), initial.begin(), initial.end());
                record.finalStates.insert(record.finalStates.end(), samples.finalState.begin(), samples.finalState.end());
                record.sampleCounts.push_back(static_cast<double>(rows));
                json::Value::Object note{{"point", static_cast<double>(point)}, {"start", static_cast<double>(start)},
                    {"initial_state", origin}, {"continued_from", continuedFrom}, {"orbit_key", orbit.orbitKey},
                    {"cycles_completed", static_cast<double>(samples.cyclesCompleted)},
                    {"transient_cycles", static_cast<double>(samples.transientCycles)},
                    {"accepted_steps", static_cast<double>(samples.statistics.acceptedSteps)},
                    {"rejected_steps", static_cast<double>(samples.statistics.rejectedSteps)}};
                if (!samples.termination.empty()) note["termination"] = samples.termination;
                if (samples.convergedPeriod) note["converged_period"] = static_cast<double>(samples.convergedPeriod);
                notes.emplace_back(std::move(note));
                computed.push_back({orbit.orbitKey, context.settingsKey, orbit.branchKey,
                    json::dump(json::Value(orbit.coordinates)), orbit.coordinate, start, stateHash(initial),
                    orbit.origin, chunkRelative, row, result.id, rows, {},
                    static_cast<long long>(samples.transientCycles)});
                // A terminated orbit is not continued: the next point restarts from the start state.
                carried[start] = samples.termination.empty() ? samples.finalState : std::vector<double>{};
            }
            ++completed;
            report(0.0, false);
        }
        if (record.orbitCount()) {
            record.metadata = json::Value::Object{{"label", result.label}, {"kind", kind},
                {"sweep", sweepDescription(job)}, {"settings_key", context.settingsKey}, {"system", job.at("system")},
                {"solver", job.at("solver")}, {"time", job.at("time")},
                {"initial_conditions", job.at("initial_conditions")},
                {"orbits", json::Value(std::move(notes))}, {"created_utc", isoUtcNow()}};
            try { core::writeSweepChunk(chunkPath, record); }
            catch (const std::exception&) {
                if (!core::sweepChunkAvailable(chunkPath)) throw;  // another attempt of this chunk published it first
            }
        }
    }
    if (!computed.empty()) {
        index.record(computed);
        // An orbit of another start or sweep that ends on the same cycle is stored, but the diagram need not draw it again.
        try {
            (void)markRepeats(index, problemSettings(index, context.settingsKey), computed, core::readSweepChunk(chunkPath),
                              settings.valueComponent, settings.wrapPeriod);
        } catch (const std::exception&) {}   // they are examined by the next consolidation
    }
    removeSweepHeartbeat(folder, first, count);

    // The campaign manifest and registry record make the chunk visible to campaign status/validate.
    known = index.find(keys);
    json::Value::Array points;
    for (std::size_t local = 0; local < count; ++local) {
        const auto& coordinates = orbits[local * starts].coordinates;
        CampaignPoint point;
        for (const auto& coordinate : coordinates) point.coordinates.push_back(json::dump(coordinate));
        result.points.push_back(std::move(point));
        std::set<std::string> archives;
        for (std::size_t start = 0; start < starts; ++start)
            if (const auto found = known.find(orbits[local * starts + start].orbitKey); found != known.end())
                archives.insert((archiveRoot / fs::u8path(found->second.chunkPath)).generic_u8string());
        json::Value::Array files(archives.begin(), archives.end());
        points.emplace_back(json::Value::Object{{"index", static_cast<double>(first + local)},
            {"coordinates", json::Value(coordinates)}, {"solution_archives", json::Value(std::move(files))}});
    }
    result.manifest = archiveRoot / L"campaigns" / core::wide(safeName(result.label, "sweep") + "__" + result.id + "__points-"
        + std::to_string(first) + "-" + std::to_string(first + count - 1) + "__" + stamp + ".campaign.json");
    const json::Value manifest = json::Value::Object{{"schema", "dynsyslab.campaign/v3"}, {"id", result.id},
        {"label", result.label}, {"created_utc", stamp}, {"kind", kind}, {"axes", job.at("campaign").at("axes")},
        {"point_count", static_cast<double>(total)},
        {"point_range", json::Value(json::Value::Array{static_cast<double>(first), static_cast<double>(count)})},
        {"sweep", json::Value::Object{{"status_file", core::sweepStatusPath(archiveRoot, result.id).generic_u8string()},
            {"computed_orbits", static_cast<double>(computed.size())}, {"reused_orbits", static_cast<double>(reused)}}},
        {"time", job.at("time")}, {"points", json::Value(std::move(points))}};
    if (!atomicTextFile(result.manifest, json::dump(manifest) + "\n"))
        throw std::runtime_error("unable to publish the sweep chunk manifest " + result.manifest.u8string());
    registry.recordChunk({result.id, first, count, {}, result.manifest.generic_u8string(), {}});
    atomicProgress(progressPath, 1.0, count, count, "Sweep chunk published");
    try { (void)refreshSweepStatus(archiveRoot, result.id, true); } catch (const std::exception&) {}
    if (execution) execution->report({"sweep", "Sweep chunk published", 1.0, count, count});
    return result;
}

}  // namespace dynsyslab::workflow::detail
