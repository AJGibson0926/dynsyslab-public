#include <dynsyslab/workflow/InputMapDatasets.hpp>

#include "MeasurementMap.hpp"
#include "PostprocessInternal.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveIndex.hpp>
#include <dynsyslab/core/ArchiveLinks.hpp>
#include <dynsyslab/core/LongPath.hpp>
#include <dynsyslab/core/ScientificCompatibility.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>

namespace dynsyslab::workflow {
namespace {
namespace c = core;
namespace detail = postprocess_detail;
using J = core::json::Value;

std::string number(double value) {
    char out[40];
    std::snprintf(out, sizeof out, "%.6g", value);
    return out;
}

bool holds(const std::vector<std::string>& arrays, const char* name) {
    return std::find(arrays.begin(), arrays.end(), name) != arrays.end();
}

// "viscosity is 0.0012, the K-ROM's is 0.001": the differing fields with their values. The dimensionless groups and scales follow
// from the parameters, so they are named only when no parameter differs.
void physicsReasons(const c::SystemConfiguration& model, const c::SystemConfiguration& run, J::Array& reasons) {
    const auto differences = c::systemCompatibilityDifferences(model, run);
    const auto parameters = [](const c::SystemConfiguration& of) {
        auto all = of.parameters;
        try { for (const auto& item : c::createSystem(of)->configuration().parameters) all[item.first] = item.second; } catch (const std::exception&) {}
        return all;
    };
    const auto wanted = parameters(model), found = parameters(run);
    const std::string prefix = "parameters.";
    bool named = false;
    for (const auto& field : differences) {
        if (field.rfind(prefix, 0) != 0) continue;
        const auto key = field.substr(prefix.size());
        const auto a = wanted.find(key), b = found.find(key);
        reasons.emplace_back(key + (a == wanted.end() || b == found.end() ? " is given for only one of the two"
            : " is " + number(b->second) + ", the K-ROM's is " + number(a->second)));
        named = true;
    }
    for (const auto& field : differences) {
        if (field.rfind(prefix, 0) == 0 || (named && field != "equations_version" && field != "system.identifier")) continue;
        reasons.emplace_back(field == "system.identifier" ? "it is another system"
            : field == "equations_version" ? "its equations are another version" : field + " differs");
    }
}
}  // namespace

J inputMapDatasets(const c::KoopmanModel& model, const std::filesystem::path& kromPath, const std::filesystem::path& archiveRoot) {
    J::Object out{{"schema", "dynsyslab.input-map-datasets/v1"}, {"krom", kromPath.generic_u8string()},
        {"archive_root", archiveRoot.generic_u8string()}, {"datasets", J::Array{}}, {"excluded", J::Array{}}};
    const auto stop = [&](const char* status, std::string message) {
        out["status"] = status; out["message"] = std::move(message);
        return J(std::move(out));
    };
    if (!model.hasPhysicalSystem()) return stop("unsupported",
        "This K-ROM names no system, so nothing says which runs belong to the same plant. Fit its map with input_map and the runs you know to match.");
    const bool history = model.coordinates().computableFromMeasurements();
    if (!history && model.requiresExternalCoordinates()) return stop("unsupported",
        "This K-ROM's coordinates are not computed from the states. Fit its map with input_map and records in the same coordinates.");
    double clock = 0;   // of a causal-history K-ROM: its runs must be sampled on it
    if (history) try {
        clock = detail::loadMeasurementMap(model, kromPath, J(J::Object{})).transform.sampleInterval();
    } catch (const std::exception& error) { return stop("unsupported", std::string("The K-ROM's measurement map cannot be read: ") + error.what()); }
    const auto system = detail::systemIdentifier(model.systemConfiguration().identifier);
    const auto links = c::ArchiveLinks::of(archiveRoot);
    const auto samePhase = [&](double a, double b) { return std::abs(a - b) <= 1e-8 * std::max(std::abs(a), std::abs(b)); };

    struct Row { J::Object item; bool feedback{}; std::uint64_t modified{}; };
    std::vector<Row> usable, excluded;
    std::size_t others = 0, elsewhere = 0, missing = 0;
    for (const auto& entry : c::loadArchiveIndex(archiveRoot)) {
        if ((!holds(entry.arrays, "control_values") && !holds(entry.arrays, "control_interval_values"))
            || !holds(entry.arrays, "time") || (!holds(entry.arrays, "values") && !holds(entry.arrays, "states"))) continue;
        J summary;
        try { summary = c::json::parse(entry.summaryJson); } catch (const std::exception&) {}
        const auto named = summary.at("system").string(summary.at("system_configuration").at("identifier").string());
        if (!named.empty() && detail::systemIdentifier(named) != system) { ++others; continue; }
        if (links.containsRelative(entry.relativePath)) { ++elsewhere; continue; }
        std::error_code ignored;
        if (!std::filesystem::is_regular_file(c::extendedLengthPath(entry.path), ignored)) { ++missing; continue; }

        Row row;
        row.modified = entry.modifiedTicks;
        row.item = {{"path", entry.path.generic_u8string()}, {"label", summary.at("label").string(entry.path.stem().u8string())}};
        J::Array reasons;
        try {
            detail::SourceData run;
            run.path = entry.path;
            run.metadataJson = c::readNpzIndex(entry.path).metadataJson;
            const auto meta = c::json::parse(run.metadataJson);
            const auto physics = detail::systemConfiguration(run);
            if (detail::systemIdentifier(physics.identifier) != system) { ++others; continue; }
            physicsReasons(model.systemConfiguration(), physics, reasons);
            if (physics.driver.amplitude != 0) reasons.emplace_back("another drive acts on it besides the recorded input");
            const auto law = meta.at("controller_kind").string(meta.at("controller_configuration").at("kind").string());
            row.item["controller"] = law;
            row.feedback = !(law == "waveform" || law == "random_pulse" || law == "prescribed" || law == "open_loop"
                || meta.at("controller_family").string() == "prescribed");
            row.item["feedback"] = row.feedback;
            if (meta.at("control_input_dimension").number(1) != 1) reasons.emplace_back("it has more than one input");
            if (meta.at("value_space").string() == "observation-coordinates") reasons.emplace_back("it holds an observation, not the states");
            const auto coordinates = meta.at("archive_coordinate_system").string(meta.at("integration_form").string());
            if (const auto preferred = c::createSystem(model.systemConfiguration())->descriptor().preferredCoordinates;
                !coordinates.empty() && coordinates != "automatic" && coordinates != preferred)
                reasons.emplace_back("its states are stored in " + coordinates + " coordinates");
            const auto& times = meta.at("time_configuration");
            const double step = times.at("output_step").number(meta.at("delta_t").number(0));
            if (step > 0) {
                row.item["step"] = step;
                if (const double duration = times.at("stop").number(0) - times.at("start").number(0); duration > 0) {
                    row.item["duration"] = duration;
                    row.item["samples"] = std::floor(duration / step + 1.5);
                }
                if (clock > 0 && !samePhase(step, clock))
                    reasons.emplace_back("its time step is " + number(step) + ", the K-ROM's measurement clock is " + number(clock));
                if (const double held = meta.at("control_sample_time").number(0); meta.at("control_evaluation").string() == "sampled" && held > 0)
                    if (const double ratio = held / step; ratio < 1 - 1e-6 || std::abs(ratio - std::round(ratio)) > 1e-6)
                        reasons.emplace_back("its input changes between the stored samples");
            }
        } catch (const std::exception& error) { reasons.emplace_back(std::string("it cannot be read: ") + error.what()); }
        if (reasons.empty()) usable.push_back(std::move(row));
        else { row.item["reasons"] = std::move(reasons); excluded.push_back(std::move(row)); }
    }
    const auto order = [](const Row& a, const Row& b) { return a.feedback != b.feedback ? !a.feedback : a.modified > b.modified; };
    const auto put = [&](std::vector<Row>& rows, const char* name) {
        std::stable_sort(rows.begin(), rows.end(), order);
        J::Array list;
        for (auto& row : rows) list.emplace_back(std::move(row.item));
        out[name] = std::move(list);
    };
    const bool any = !usable.empty();
    put(usable, "datasets"); put(excluded, "excluded");
    out["other_systems"] = double(others); out["on_other_storage"] = double(elsewhere); out["missing"] = double(missing);
    out["representations"] = J::Array{"constant", "bilinear"};
    return stop(any ? "ready" : "none", any ? "" : "No controlled run of this system with the K-ROM's parameters is on this computer. "
        "Solve one with a random-pulse or waveform input and it appears here.");
}

}  // namespace dynsyslab::workflow
