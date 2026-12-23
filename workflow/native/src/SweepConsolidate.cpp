// `sweep consolidate` (Sweep.hpp): the sweeps of one diagram become one, and their samples move into the combined store.
#include <dynsyslab/workflow/Sweep.hpp>

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/SweepPack.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepProblem.hpp>

#include "SweepRepeats.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>

namespace dynsyslab::workflow {

json::Value consolidateSweeps(const std::filesystem::path& archiveRoot, const json::Value& request, const core::ExecutionContext& execution) {
    if (request.at("schema").string() != "dynsyslab.sweep-consolidate/v1") throw std::invalid_argument("Invalid sweep consolidation request schema");
    const auto database = archiveRoot / "job_manager" / "state.sqlite";
    if (!std::filesystem::is_regular_file(database)) throw std::invalid_argument("This archive has no sweeps");
    const auto status = sweepStatus(archiveRoot, request.at("source").string());
    core::SweepPointIndex index(database);
    auto key = status.at("sweep").at("settings_key").string();
    if (key.empty())
        for (const auto& [member, record] : index.members(status.at("sweep_id").string())) if (record) { key = record->settingsKey; break; }
    const auto groups = index.settingsGroups();
    const auto own = std::find_if(groups.begin(), groups.end(), [&](const auto& group) { return group.settingsKey == key; });
    if (own == groups.end()) throw std::invalid_argument("The sweep has no published orbits yet");
    // The same system, parameters, swept axes and section: what one diagram shows. Another damping is another problem.
    const auto problem = core::sweepProblem(own->descriptionJson);
    std::set<std::string> sweeps, chunks;
    const bool pack = request.at("pack").boolean(true), undo = request.at("undo").boolean(false);
    for (const auto& group : groups) {
        if (group.system != own->system || core::sweepProblem(group.descriptionJson) != problem) continue;
        for (auto& id : index.sweepsOf(group.settingsKey)) sweeps.insert(std::move(id));
        if (pack && !undo)
            for (const auto& orbit : index.displayReferences(group.settingsKey))
                if (orbit.runOrbitKey.empty() && orbit.chunkPath.rfind("sweeps/", 0) == 0) chunks.insert(orbit.chunkPath);
    }
    // What was drawn from this diagram before: its orbits, and those that repeat another (SweepRepeats.hpp).
    if (undo) for (const auto& group : detail::problemSettings(index, key)) index.forgetCycles(group);
    execution.checkpoint();
    const auto label = request.at("label").string("Consolidated sweeps");
    index.setBatch({sweeps.begin(), sweeps.end()}, undo ? std::string{} : core::sha256Text(problem).substr(0, 16), label);
    json::Value::Object reply{{"schema", "dynsyslab.sweep-consolidated/v1"}, {"sweeps", double(sweeps.size())}, {"label", undo ? "" : label}};
    if (pack && !undo) {
        const auto result = core::appendSweepPack(archiveRoot, own->system, {chunks.begin(), chunks.end()}, [&](std::size_t done, std::size_t planned) {
            if (execution.progress) execution.progress({"consolidate", "Combining sample files", planned ? double(done) / double(planned) : 1.0, done, planned});
        }, execution.cancellation);
        reply["stored"] = double(result.added);
        reply["already_stored"] = double(result.present);
        reply["skipped"] = double(result.skipped);
        reply["disk_full"] = result.diskFull;
        reply["cancelled"] = result.cancelled;
    }
    if (pack && !undo && !reply["cancelled"].boolean(false)) {
        const auto& section = status.at("sweep");
        const auto found = detail::markAllRepeats(index, archiveRoot, detail::problemSettings(index, key),
            static_cast<std::size_t>(section.at("value_component").number(0)), section.at("wrap_period").number(0), [&](std::size_t done, std::size_t planned) {
                if (execution.progress) execution.progress({"consolidate", "Finding repeated orbits", double(done) / double(planned), done, planned});
            }, execution.cancellation);
        reply["examined"] = double(found.examined);
        reply["repeats"] = double(found.repeats);
        reply["cancelled"] = found.cancelled;
    }
    return json::Value(std::move(reply));
}

}  // namespace dynsyslab::workflow
