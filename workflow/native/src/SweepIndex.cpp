// `sweep index` (Sweep.hpp): records the orbits of already published sweep chunks in an archive
// root's point store, so sweeps that predate the store, or live in another archive root, are reused
// and drawn with the rest. docs/architecture/PARAMETER_SWEEPS.md "Point store".
//
// The keys are the ones the sweep itself would have recorded: its plan comes from the campaign
// registry of the root it ran in, and sweepOrbits gives each (point, start) its orbit key. Chunks are
// referenced by path relative to the target root; they are never copied or changed.
#include <dynsyslab/workflow/Sweep.hpp>

#include "SweepDesign.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/CampaignRegistry.hpp>
#include <dynsyslab/core/SweepPointIndex.hpp>
#include <dynsyslab/core/SweepResults.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
namespace {
namespace fs = std::filesystem;

fs::path statusFile(const fs::path& sweep) {
    return fs::is_directory(sweep) ? sweep / L"status.json" : sweep;
}

// A sweep's plan, from the campaign registry of the root it ran in (<root>/sweeps/<id>/status.json).
json::Value sweepPlan(const fs::path& statusPath, std::string& id, fs::path& source) {
    if (!fs::exists(statusPath)) throw std::invalid_argument("no sweep status file at " + statusPath.u8string());
    const auto status = json::load(statusPath.wstring());
    id = status.at("sweep_id").string();
    if (id.empty()) throw std::invalid_argument(statusPath.u8string() + " is not a sweep status file");
    source = statusPath.parent_path().parent_path().parent_path();
    const auto plan = core::CampaignRegistry(source / L"job_manager" / L"state.sqlite").plan(id);
    if (!plan) throw std::invalid_argument("the campaign registry of " + source.u8string() + " has no plan for sweep " + id);
    return json::parse(plan->planJson);
}

const json::Value& valueAt(const json::Value& root, const std::string& dotted) {
    const json::Value* at = &root;
    for (std::size_t begin = 0; begin <= dotted.size();) {
        const auto end = std::min(dotted.find('.', begin), dotted.size());
        at = &at->at(dotted.substr(begin, end - begin));
        begin = end + 1;
    }
    return *at;
}

// The system with the swept paths removed, numbers to 12 digits (SweepKeys.cpp rounds keys alike).
std::string baseSystem(json::Value job, const json::Value& axes) {
    for (const auto& axis : axes.array()) json::setPath(job, axis.at("path").string(), json::Value{});
    return detail::sweepHash(job.at("system"));
}

}  // namespace

json::Value indexSweep(const fs::path& archiveRoot, const fs::path& sweep) {
    const auto statusPath = fs::absolute(statusFile(sweep));
    std::string id;
    fs::path source;
    const auto job = sweepPlan(statusPath, id, source);
    const auto status = json::load(statusPath.wstring());
    const auto folder = statusPath.parent_path();
    const auto context = detail::sweepKeyContext(job);
    const auto orbits = detail::sweepOrbits(job, context);
    const auto target = fs::absolute(archiveRoot);
    core::SweepPointIndex index(target / L"job_manager" / L"state.sqlite");
    index.recordSettings(context.settingsKey, context.system, json::dump(context.description));
    std::vector<fs::path> chunks;
    if (fs::exists(folder / L"chunks"))
        for (const auto& entry : fs::directory_iterator(folder / L"chunks"))
            if (entry.path().extension() == L".npz") chunks.push_back(entry.path());
    std::sort(chunks.begin(), chunks.end());
    std::vector<core::SweepMember> members;
    std::size_t recorded = 0, samples = 0;
    for (const auto& path : chunks) {
        const auto record = core::readSweepChunk(path);
        const auto relative = fs::relative(path, target).generic_u8string();
        std::vector<core::SweepPointRecord> rows;
        for (std::size_t row = 0; row < record.orbitCount(); ++row) {
            const auto point = static_cast<std::size_t>(record.orbitPoints[row]);
            const auto start = static_cast<std::size_t>(record.orbitStarts[row]);
            const auto at = point * context.startCount + start;
            if (start >= context.startCount || at >= orbits.size())
                throw std::runtime_error(path.u8string() + " holds an orbit outside the sweep's plan");
            const auto& orbit = orbits[at];
            const std::vector<double> initial(
                record.initialStates.begin() + static_cast<std::ptrdiff_t>(row * record.dimension),
                record.initialStates.begin() + static_cast<std::ptrdiff_t>((row + 1) * record.dimension));
            const auto count = static_cast<std::size_t>(record.sampleCounts[row]);
            rows.push_back({orbit.orbitKey, context.settingsKey, orbit.branchKey, json::dump(json::Value(orbit.coordinates)),
                orbit.coordinate, start, detail::sweepStateHash(initial), orbit.origin, relative, row, id, count,
                status.at("created_utc").string()});
            members.push_back({id, point, start, orbit.orbitKey});
            samples += count;
        }
        index.record(rows);
        recorded += rows.size();
    }
    index.setMembers(id, members);
    return json::Value::Object{{"sweep_id", id}, {"label", status.at("label")}, {"source_root", source.generic_u8string()},
        {"settings_key", context.settingsKey}, {"chunks", static_cast<double>(chunks.size())},
        {"orbits", static_cast<double>(recorded)}, {"samples", static_cast<double>(samples)}};
}

json::Value indexSolutionArchives(const fs::path& archiveRoot, const fs::path& likeSweep,
                                  const std::vector<fs::path>& archives, std::size_t last, const std::string& label) {
    std::string likeId;
    fs::path likeSource;
    const auto like = sweepPlan(fs::absolute(statusFile(likeSweep)), likeId, likeSource);
    const auto context = detail::sweepKeyContext(like);
    if (context.settings.mode != core::SectionMode::stroboscopic)
        throw std::invalid_argument("solution archives join stroboscopic sweeps only");
    const auto& axes = like.at("campaign").at("axes");
    if (axes.array().size() != 1) throw std::invalid_argument("solution archives join one-axis sweeps only");
    const auto path = axes.array().front().at("path").string();
    const double scale = axes.array().front().at("scale").number(1.0);
    const auto problem = baseSystem(like, axes);
    const auto target = fs::absolute(archiveRoot);
    core::SweepPointIndex index(target / L"job_manager" / L"state.sqlite");
    // One settings group for the archives: the sweep's problem, marked as single-run archives.
    auto description = context.description;
    description.at("time") = json::Value(json::Value::Object{{"retained_samples", static_cast<double>(last)},
        {"source", "solution archives"}});
    description.object().erase("initial_conditions");
    description.object().erase("solver");
    const auto settingsKey = detail::sweepHash(json::Value(json::Value::Array{"solution_archives", description}));
    index.recordSettings(settingsKey, context.system, json::dump(description));
    std::vector<core::SweepPointRecord> rows;
    std::vector<core::SweepMember> members;
    json::Value::Array skipped;
    std::size_t samples = 0;
    for (const auto& archive : archives) {
        const auto file = fs::absolute(archive);
        const auto skip = [&](const std::string& why) {
            skipped.emplace_back(json::Value::Object{{"archive", file.generic_u8string()}, {"reason", why}});
        };
        try {
            const auto record = core::readNpz(file);
            const auto job = json::parse(record.metadataJson()).at("run_provenance").at("resolved_job");
            if (job.at("system").at("name").string() != context.system) { skip("another system"); continue; }
            if (baseSystem(job, axes) != problem) { skip("other fixed parameters"); continue; }
            const double frequency = job.at("system").at("driver").at("frequency_hz").number(0.0);
            const double step = job.at("time").at("output_step").number(0.0);
            if (!(frequency > 0) || std::abs(step * frequency - 1.0) > 1e-9) { skip("not sampled once per drive period"); continue; }
            const auto& parameter = valueAt(job, path);
            if (!std::holds_alternative<double>(parameter.storage())) { skip("no " + path); continue; }
            const auto& values = record.at("values");
            if (values.shape.size() != 2 || !values.shape[0]) { skip("no state samples"); continue; }
            const double coordinate = parameter.number() / scale;
            const auto count = std::min(last, values.shape[0]);
            const auto relative = fs::relative(file, target).generic_u8string();
            core::SweepPointRecord row;
            row.orbitKey = detail::sweepHash(json::Value(json::Value::Array{"solution_archive", file.filename().u8string(),
                static_cast<double>(count)}));
            row.settingsKey = settingsKey; row.branchKey = "solution_archive";
            row.coordinatesJson = json::dump(json::Value(json::Value::Array{coordinate}));
            row.coordinate = coordinate; row.chunkPath = relative; row.sweepId = label; row.sampleCount = count;
            row.createdUtc = json::parse(record.metadataJson()).at("created_utc").string();
            members.push_back({label, members.size(), 0, row.orbitKey});
            rows.push_back(std::move(row));
            samples += count;
        } catch (const std::exception& error) { skip(error.what()); }
    }
    index.record(rows);
    // The label's members are exactly these archives: indexing again with fewer archives (a narrower
    // glob) drops the others from the drawings; their rows stay in the store.
    index.setMembers(label, members);
    return json::Value::Object{{"label", label}, {"settings_key", settingsKey}, {"orbits", static_cast<double>(rows.size())},
        {"samples", static_cast<double>(samples)}, {"skipped", json::Value(std::move(skipped))}};
}

}  // namespace dynsyslab::workflow
