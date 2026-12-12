// Point-store queries (Sweep.hpp): what a sweep would reuse (planSweep) and what is known for a system
// and settings group (sweepPoints). docs/architecture/PARAMETER_SWEEPS.md "Point store".
#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/Plan.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include "CampaignDesign.hpp"
#include "SweepDesign.hpp"

#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {

namespace fs = std::filesystem;

fs::path indexPath(const fs::path& root) { return root / L"job_manager" / L"state.sqlite"; }

std::string settingsKeyOf(const core::SweepPointIndex& index, const std::string& prefix) {
    std::string found;
    for (const auto& group : index.settingsGroups()) {
        if (group.settingsKey.rfind(prefix, 0) != 0) continue;
        if (!found.empty()) throw std::invalid_argument("settings key prefix is ambiguous: " + prefix);
        found = group.settingsKey;
    }
    if (found.empty()) throw std::invalid_argument("no sweep settings group has key " + prefix);
    return found;
}

// Every sample of the given orbits, as CSV: coordinates, start, sweep, time, value, state.
std::size_t exportSamples(const fs::path& root, const std::vector<core::SweepPointRecord>& orbits,
                          const fs::path& output) {
    std::map<std::string, std::shared_ptr<core::SweepChunkRecord>> chunks;
    std::ofstream out(output, std::ios::binary | std::ios::trunc);
    if (!out) throw std::runtime_error("unable to write " + output.u8string());
    out << std::setprecision(17);
    std::size_t rows = 0;
    bool header = false;
    for (const auto& orbit : orbits) {
        auto& chunk = chunks[orbit.chunkPath];
        if (!chunk) chunk = std::make_shared<core::SweepChunkRecord>(core::readSweepChunk(root / fs::u8path(orbit.chunkPath)));
        const auto& r = *chunk;
        if (!header) {
            for (std::size_t axis = 0; axis < r.axisCount; ++axis) out << "coordinate_" << axis << ",";
            out << "start,sweep_id,sample_time,value";
            for (std::size_t component = 0; component < r.dimension; ++component) out << ",state_" << component;
            out << "\n";
            header = true;
        }
        for (std::size_t sample = 0; sample < r.values.size(); ++sample) {
            if (static_cast<std::size_t>(r.sampleOrbits[sample]) != orbit.orbitRow) continue;
            for (std::size_t axis = 0; axis < r.axisCount; ++axis)
                out << r.orbitCoordinates[orbit.orbitRow * r.axisCount + axis] << ",";
            out << orbit.startIndex << "," << orbit.sweepId << "," << r.sampleTimes[sample] << "," << r.values[sample];
            for (std::size_t component = 0; component < r.dimension; ++component)
                out << "," << r.sampleStates[sample * r.dimension + component];
            out << "\n";
            ++rows;
        }
    }
    return rows;
}

}  // namespace

json::Value planSweep(const fs::path& archiveRoot, const json::Value& submitted) {
    json::Value job = submitted;
    if (std::as_const(job).at("campaign").at("systems_per_job").isNull()
        && std::as_const(job).at("campaign").at("quality").isNull())
        job.at("campaign").at("systems_per_job") = 8.0;
    json::Value plan = planJob(job);
    const auto resolved = detail::resolveJobDesign(job);
    if (!detail::isSweepJob(resolved)) throw std::invalid_argument("not a sweep spec");
    const std::size_t total = campaignPointCount(resolved);
    detail::SweepReuse reuse;
    if (fs::exists(indexPath(archiveRoot))) {  // read-only use: nothing is recorded for a plan
        core::SweepPointIndex index(indexPath(archiveRoot));
        reuse = detail::planSweepReuse(resolved, index);
    } else {
        reuse.job = resolved;
        reuse.orbits = total * detail::sweepKeyContext(resolved).startCount;
        reuse.pointKnown.assign(total, false);
    }
    const auto chunk = std::max<std::size_t>(1, detail::campaignSystemsPerJob(resolved));
    plan.at("queue_tasks") = static_cast<double>(detail::sweepChunkPlan(reuse.job, total, chunk, reuse.pointKnown).size());
    plan.at("sweep_reuse") = json::Value::Object{{"orbit_count", static_cast<double>(reuse.orbits)},
        {"reused_orbits", static_cast<double>(reuse.reused)},
        {"orbits_to_compute", static_cast<double>(reuse.orbits - reuse.reused)},
        {"settings_key", detail::sweepKeyContext(resolved).settingsKey}};
    return plan;
}

json::Value sweepPoints(const fs::path& archiveRoot, const SweepPointsQuery& query) {
    if (!fs::exists(indexPath(archiveRoot)))
        return json::Value::Object{{"schema", "dynsyslab.sweep-points/v1"}, {"groups", json::Value::Array{}}};
    core::SweepPointIndex index(indexPath(archiveRoot));
    if (query.settings.empty()) {
        json::Value::Array groups;
        for (const auto& group : index.settingsGroups(query.system))
            groups.emplace_back(json::Value::Object{{"settings_key", group.settingsKey}, {"system", group.system},
                {"orbit_count", static_cast<double>(group.orbitCount)}, {"settings", json::parse(group.descriptionJson)}});
        return json::Value::Object{{"schema", "dynsyslab.sweep-points/v1"}, {"system", query.system},
                                   {"groups", json::Value(std::move(groups))}};
    }
    const auto key = settingsKeyOf(index, query.settings);
    const auto orbits = index.bySettings(key);
    std::map<std::string, double> sweeps;
    json::Value::Array listed;
    for (const auto& orbit : orbits) {
        sweeps[orbit.sweepId] += 1.0;
        if (query.output.empty())
            listed.emplace_back(json::Value::Object{{"coordinates", json::parse(orbit.coordinatesJson)},
                {"start", static_cast<double>(orbit.startIndex)}, {"sweep_id", orbit.sweepId},
                {"chunk", orbit.chunkPath}, {"row", static_cast<double>(orbit.orbitRow)},
                {"samples", static_cast<double>(orbit.sampleCount)}, {"origin", orbit.origin},
                {"start_state_hash", orbit.startStateHash}});
    }
    json::Value::Object provenance;
    for (const auto& [id, count] : sweeps) provenance[id] = count;
    json::Value::Object result{{"schema", "dynsyslab.sweep-points/v1"}, {"settings_key", key},
        {"orbit_count", static_cast<double>(orbits.size())}, {"orbits_by_sweep", json::Value(std::move(provenance))}};
    if (query.output.empty()) result["orbits"] = json::Value(std::move(listed));
    else {
        result["output"] = fs::absolute(query.output).generic_u8string();
        result["sample_rows"] = static_cast<double>(exportSamples(archiveRoot, orbits, query.output));
    }
    return json::Value(std::move(result));
}

}  // namespace dynsyslab::workflow
