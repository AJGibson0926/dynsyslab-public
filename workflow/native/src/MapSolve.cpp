// Solves of the one-dimensional maps (family "map", core/IntervalMapSystems.hpp): each trajectory is the orbit
// x_0, f(x_0), ..., f^N(x_0) for N = time.stop - time.start steps, archived with the Batch > System > Cluster > Trajectory
// hierarchy like every solve. Orbits carry the distance to trapping ends and shadow bit-shift maps (core/IntervalMaps.hpp).
//
// Maps of R^d, d >= 2 (core/DiscreteMaps.hpp: Henon family, dissipative standard map, 3-D Henon-like) are iterated the same
// way; values has d columns and "explicit" starts are d-vectors.
// "initial_conditions": {"count": n, "mode": "default" (the map's standard start, then evenly spread across the domain)
//                        | "explicit" ("values": [x0, ...]) | "random" ("seed": s, uniform on the domain)}
#include <dynsyslab/workflow/MapSolve.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/Hierarchy.hpp>
#include "WorkflowSupport.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/core/IntervalMapSystems.hpp>
#include <dynsyslab/core/IntervalMaps.hpp>
#include <dynsyslab/core/Text.hpp>

#include <cmath>
#include <algorithm>
#include <limits>
#include <optional>
#include <random>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
namespace c = dynsyslab::core;

c::SystemConfiguration requestedConfiguration(const json::Value& job) {
    c::SystemConfiguration result;
    const auto& source = job.at("system");
    result.identifier = source.at("name").string();
    result.preset = source.at("preset").string();
    if (const auto* object = std::get_if<json::Value::Object>(&source.at("parameters").storage()))
        for (const auto& [key, value] : *object) result.parameters[key] = value.number(NAN);
    return result;
}

std::vector<double> starts(const json::Value& job, const c::IntervalMap& map, double standard) {
    const auto& spec = job.at("initial_conditions");
    const double requested = spec.at("count").number(1.0);
    if (!std::isfinite(requested) || requested < 1 || requested > 1e6 || std::floor(requested) != requested)
        throw std::invalid_argument("map solve: initial_conditions.count must be a positive integer");
    const auto count = static_cast<std::size_t>(requested);
    const std::string mode = spec.at("mode").string("default");
    std::vector<double> out;
    if (mode == "explicit") {
        for (const auto& v : spec.at("values").array()) out.push_back(v.isNull() ? NAN : (v.array().empty() ? v.number(NAN) : v.array()[0].number(NAN)));
        if (out.size() != count && !(spec.at("count").isNull() && !out.empty()))
            throw std::invalid_argument("map solve: one explicit value per trajectory");
    } else if (mode == "random") {
        std::mt19937_64 engine(static_cast<std::uint64_t>(spec.at("seed").number(0)));
        std::uniform_real_distribution<double> uniform(map.lower(), map.upper());
        for (std::size_t i = 0; i < count; ++i) out.push_back(uniform(engine));
    } else if (mode == "default" || mode == "uniform") {
        out.push_back(standard);
        for (std::size_t i = 1; i < count; ++i) out.push_back(map.lower() + (map.upper() - map.lower()) * (double(i) - 0.5) / double(count));
    } else throw std::invalid_argument("map solve: initial_conditions.mode must be default, explicit or random");
    for (const double x : out)
        if (!(x >= map.lower() && x <= map.upper())) throw std::invalid_argument("map solve: starts must lie in the map's domain");
    return out;
}

// Starts of a map of R^d as a flat count x d array: the standard start, then a deterministic spread in a box around it
// (mode "default"), explicit d-vectors, or uniform random in the box.
std::vector<double> discreteStarts(const json::Value& job, const c::DiscreteMapDescriptor& map, const std::vector<double>& standard) {
    const auto& spec = job.at("initial_conditions");
    const double requested = spec.at("count").number(1.0);
    if (!std::isfinite(requested) || requested < 1 || requested > 1e6 || std::floor(requested) != requested)
        throw std::invalid_argument("map solve: initial_conditions.count must be a positive integer");
    const auto count = static_cast<std::size_t>(requested), d = standard.size();
    const std::string mode = spec.at("mode").string("default");
    std::vector<double> out;
    if (mode == "explicit") {
        for (const auto& v : spec.at("values").array()) {
            if (v.array().size() != d) throw std::invalid_argument("map solve: each explicit start needs " + std::to_string(d) + " values");
            for (const auto& e : v.array()) out.push_back(e.number(NAN));
        }
        if (out.size() != count * d) throw std::invalid_argument("map solve: one explicit start per trajectory");
    } else if (mode == "random" || mode == "default" || mode == "uniform") {
        std::mt19937_64 engine(static_cast<std::uint64_t>(spec.at("seed").number(0)));
        std::uniform_real_distribution<double> uniform(-1.0, 1.0);
        for (std::size_t i = 0; i < count; ++i)
            for (std::size_t k = 0; k < d; ++k)
                out.push_back(mode == "random" ? standard[k] + map.startSpread * uniform(engine)
                              : i == 0 ? standard[k]
                                       : standard[k] + map.startSpread * (2.0 * std::fmod(double(i) * (0.6180339887498949 + 0.1 * double(k)), 1.0) - 1.0));
    } else throw std::invalid_argument("map solve: initial_conditions.mode must be default, explicit or random");
    for (const double x : out) if (!std::isfinite(x)) throw std::invalid_argument("map solve: starts must be finite");
    return out;
}

}  // namespace

bool isMapSolve(const json::Value& job) {
    const auto name = job.at("system").at("name").string();
    return job.at("system").at("family").string() == "map" || c::isIntervalMapSystem(name) || c::isDiscreteMap(name);
}

SolveResult executeMapSolve(const json::Value& job, const std::filesystem::path& archiveRoot,
                            const std::filesystem::path& progressPath, const c::ExecutionContext* execution) {
    if (job.at("controller").at("kind").string("none") != "none") throw std::invalid_argument("map solve: maps are not controlled");
    const auto requested = requestedConfiguration(job);
    const bool discrete = c::isDiscreteMap(requested.identifier);
    const auto resolved = discrete ? c::resolveDiscreteMapSystem(requested) : c::resolveIntervalMapSystem(requested);
    const auto& description = discrete ? c::discreteMapSystemDescriptor(resolved.identifier) : c::intervalMapSystemDescriptor(resolved.identifier);
    const std::size_t dim = description.stateDimension;
    std::optional<c::IntervalMap> interval;
    std::optional<c::DiscreteMap> planar;
    if (discrete) planar.emplace(resolved.identifier, resolved.parameters);
    else interval.emplace(resolved.identifier, resolved.parameters);
    const double start = job.at("time").at("start").number(0.0), stop = job.at("time").at("stop").number(jobDefault("map-solve.stop"));
    const double span = stop - start;
    if (!std::isfinite(start) || !std::isfinite(span) || span < 1 || span > 5e7 || std::floor(span) != span)
        throw std::invalid_argument("map solve: the time span must be a positive whole number of steps (at most 5e7)");
    const auto steps = static_cast<std::size_t>(span);
    const auto x0 = discrete ? discreteStarts(job, c::discreteMapDescriptor(resolved.identifier), resolved.initialState)
                             : starts(job, *interval, resolved.initialState.at(0));
    const auto count = x0.size() / dim;
    const std::string created = detail::timestamp();
    const auto hierarchy = prepareHierarchy(job, resolved, count, archiveRoot, created);
    detail::atomicProgress(progressPath, 0.0, 0, count, "Iterating the map");
    const auto directory = archiveRoot / L"solutions" / c::wide(resolved.identifier);
    std::vector<std::filesystem::path> archives;
    json::Value::Object parameters;
    for (const auto& [key, value] : resolved.parameters) parameters[key] = value;
    std::vector<double> time(steps + 1);
    for (std::size_t n = 0; n <= steps; ++n) time[n] = start + double(n);
    for (std::size_t index = 0; index < count; ++index) {
        if (execution && execution->cancellation && execution->cancellation()) throw std::runtime_error("map solve cancelled");
        std::vector<double> orbit;
        if (discrete) {
            orbit.resize((steps + 1) * dim);
            std::copy(x0.begin() + index * dim, x0.begin() + (index + 1) * dim, orbit.begin());
            for (std::size_t n = 0; n < steps; ++n) {
                planar->apply(&orbit[n * dim], &orbit[(n + 1) * dim]);
                planar->reduce(&orbit[(n + 1) * dim]);
            }
        } else orbit = c::intervalMapOrbit(*interval, x0[index], 0, steps + 1, 0x9E3779B97F4A7C15ull + index);
        const std::string label = job.at("label").string("map-solve") + (count == 1 ? "" : "-trajectory-" + std::to_string(index));
        const auto path = directory / c::wide(detail::safeName(label, "map-solve") + "__" + created + ".npz");
        json::Value metadata(json::Value::Object{
            {"schema", "dynsyslab.solution/v1"}, {"label", job.at("label").string("map-solve")},
            {"system", resolved.identifier}, {"system_label", description.label}, {"system_family", "map"},
            {"system_preset", resolved.preset}, {"resolved_system_parameters", json::Value(parameters)},
            {"equations_version", resolved.equationsVersion}, {"equations_fingerprint", c::equationsFingerprint(resolved)},
            {"integration_form", "discrete"}, {"solver_family", "map"},
            {"method", discrete ? "iteration" : interval->jittered() ? "iteration with 2^-50 shadowing jitter" : "iteration carrying the distance to trapping ends"},
            {"step_start", start}, {"steps", double(steps)},
            {"execution_backend", json::Value(json::Value::Object{{"name", "native-cpp"}, {"compiled", true}, {"python_required", false}})},
            {"hierarchy_manifest", hierarchy.manifestPath.generic_u8string()}, {"campaign_id", hierarchy.campaignId},
            {"campaign_kind", hierarchy.campaignKind}, {"campaign_point_index", job.at("campaign").at("point_index").number(-1.0)},
            {"controller_configuration", job.at("controller")}, {"batch_id", hierarchy.batchId},
            {"system_run_id", hierarchy.systemRunId}, {"parameter_set_key", hierarchy.parameterSetKey},
            {"cluster_id", hierarchy.clusterIds[hierarchy.trajectoryClusters[index]]},
            {"trajectory_id", hierarchy.trajectoryIds[index]}, {"data_role", hierarchy.dataRole},
            {"initial_state", json::Value(json::Value::Array(x0.begin() + index * dim, x0.begin() + (index + 1) * dim))}, {"trajectory_index", double(index)},
            {"created_utc", created}});
        c::NpzRecord archive;
        archive.arrays["time"] = c::NpyArray::fromDoubles({steps + 1}, time);
        archive.arrays["values"] = c::NpyArray::fromDoubles({steps + 1, dim}, orbit);
        archive.arrays["metadata_json"] = c::NpyArray::fromString(json::dump(metadata));
        c::writeNpzAtomic(path, archive);
        archives.push_back(path);
        detail::atomicProgress(progressPath, double(index + 1) / double(count), index + 1, count, "Archived map orbit");
        if (execution) execution->report({"map", "Iterated " + description.label, double(index + 1) / double(count), index + 1, count});
    }
    publishHierarchy(hierarchy, job, requested, description, resolved, x0, archives, false, false, created);
    SolveResult result;
    result.label = job.at("label").string("map-solve");
    result.system = resolved.identifier;
    result.trajectories = count;
    result.samplesPerTrajectory = steps + 1;
    result.acceptedSteps = steps * count;
    result.archives = std::move(archives);
    result.hierarchyManifest = hierarchy.manifestPath;
    return result;
}

}  // namespace dynsyslab::workflow
