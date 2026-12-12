// Content keys of sweep orbits (SweepDesign.hpp, docs/architecture/PARAMETER_SWEEPS.md "Point store").
// Keys are SHA-256 (first 128 bits) of canonical JSON in which every number is rounded to 12
// significant digits, so grids that reach the same value by different arithmetic share a key.
#include "SweepDesign.hpp"

#include "CampaignDesign.hpp"
#include "SolveSettings.hpp"

#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/workflow/Campaign.hpp>
#include <dynsyslab/workflow/Solve.hpp>
#include <cstdlib>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow::detail {
namespace {

json::Value canonical(const json::Value& value) {
    if (std::holds_alternative<double>(value.storage())) {
        char text[40];
        std::snprintf(text, sizeof(text), "%.12g", value.number());
        const double rounded = std::strtod(text, nullptr);
        return json::Value(rounded == 0.0 ? 0.0 : rounded);  // -0 and +0 alike
    }
    if (const auto* array = std::get_if<json::Value::Array>(&value.storage())) {
        json::Value::Array result;
        for (const auto& item : *array) result.push_back(canonical(item));
        return json::Value(std::move(result));
    }
    if (const auto* object = std::get_if<json::Value::Object>(&value.storage())) {
        json::Value::Object result;
        for (const auto& [key, item] : *object) result[key] = canonical(item);
        return json::Value(std::move(result));
    }
    return value;
}

std::string hashOf(const json::Value& content) {
    return core::sha256Text(json::dump(canonical(content))).substr(0, 32);
}

json::Value pick(const json::Value& source, std::initializer_list<const char*> keys) {
    json::Value::Object result;
    for (const char* key : keys)
        if (!source.at(key).isNull()) result[key] = source.at(key);
    return json::Value(std::move(result));
}

// Everything of one (point) job that shapes an orbit, apart from its start state.
json::Value orbitContent(const json::Value& job, const SweepSettings& settings) {
    json::Value::Object section{{"sampling", settings.mode == core::SectionMode::poincare ? "poincare" : "stroboscopic"},
        {"cycles_per_block", static_cast<double>(settings.cyclesPerBlock)}};
    if (settings.mode == core::SectionMode::poincare)
        section["section"] = json::Value(json::Value::Array{static_cast<double>(settings.sectionComponent),
            settings.sectionValue, static_cast<double>(settings.sectionDirection)});
    // Present only when set, so sweeps without them keep their keys. An adaptive transient ends where
    // each orbit converges; segmented continuation reaches a segment's first point along a coarse path,
    // which may land on another attractor than point-by-point continuation (hysteresis), so neither
    // shares orbits with the plain settings.
    if (settings.transient.enabled) section["transient"] = transientDescription(settings.transient);
    if (settings.segments > 1) section["segments"] = static_cast<double>(settings.segments);
    auto system = job.at("system");
    if (system.at("name").string() == "reddy_szeri")
        system.at("pressure_coupling_revision") = 1.0;
    return json::Value(json::Value::Object{{"system", std::move(system)},
        {"time", pick(job.at("time"), {"start", "transient_cycles", "retained_cycles", "samples_per_cycle",
                                       "coordinate_system"})},
        {"solver", pick(job.at("solver"), {"method", "rtol", "atol", "max_step", "step_size", "state_bounds",
                                           "max_state_magnitude"})},
        {"section", json::Value(std::move(section))}});
}

}  // namespace

std::string sweepHash(const json::Value& content) { return hashOf(content); }

std::string sweepStateHash(const std::vector<double>& state) {
    return core::sha256Text(std::string(reinterpret_cast<const char*>(state.data()), state.size() * sizeof(double)))
        .substr(0, 32);
}

SweepKeyContext sweepKeyContext(const json::Value& job) {
    SweepKeyContext context;
    context.settings = sweepSettings(job);
    const auto& axes = job.at("campaign").at("axes").array();
    context.sizes = campaignAxisSizes(job);
    context.line = context.sizes.front();
    if (context.line > 1)
        context.direction = campaignPointJob(job, 1, "plan", "plan").coordinates.front().number()
            < campaignPointJob(job, 0, "plan", "plan").coordinates.front().number() ? -1 : 1;
    context.startCount = static_cast<std::size_t>(job.at("initial_conditions").at("count").number(1.0));
    // The settings group: the job without its swept values (the axis paths and scales stay).
    json::Value base = job;
    json::Value::Array paths;
    for (const auto& axis : axes) {
        json::setPath(base, axis.at("path").string(), json::Value{});
        paths.emplace_back(json::Value::Array{axis.at("path"), axis.at("scale").number(1.0)});
    }
    auto content = orbitContent(base, context.settings);
    content.at("axes") = json::Value(std::move(paths));
    content.at("initial_conditions") = job.at("initial_conditions");
    context.settingsKey = hashOf(content);
    context.system = job.at("system").at("name").string();
    context.description = json::Value(json::Value::Object{{"system", content.at("system")},
        {"time", content.at("time")}, {"solver", content.at("solver")}, {"section", content.at("section")},
        {"axes", content.at("axes")}, {"initial_conditions", job.at("initial_conditions")}});
    if (context.settings.continuation && axes.front().at("path").string().rfind("system.", 0) != 0)
        throw std::invalid_argument("a continuation sweep's first axis must be a system parameter or driver path");
    return context;
}

std::vector<SweepOrbitPlan> sweepOrbits(const json::Value& job, const SweepKeyContext& context,
                                        std::size_t firstPoint, std::size_t pointCount) {
    const std::size_t total = std::min(campaignPointCount(job), firstPoint + std::min(pointCount, campaignPointCount(job)));
    const auto& origins = job.at("campaign").at("sweep").at("origins").array();
    const std::string firstPath = job.at("campaign").at("axes").array().front().at("path").string();
    // A different grid can change both the coarse seeds and the intermediate
    // states along each segment. Reuse segmented orbits only on the same grid.
    const auto& firstAxis = job.at("campaign").at("axes").array().front();
    const auto gridKey = context.settings.segments > 1 ? hashOf(firstAxis.at("values")) : std::string{};
    std::vector<SweepOrbitPlan> result;
    result.reserve(total * context.startCount);
    std::vector<double> lineStart;  // start states of the current line's first point (continuation seeds)
    double lineCoordinate = 0.0;
    if (firstPoint % context.line != 0) {
        const auto lineFirst = campaignPointJob(job, firstPoint - firstPoint % context.line, "plan", "plan");
        lineStart = resolveOdeInitialConditions(lineFirst.job).values;
        lineCoordinate = lineFirst.coordinates.front().number();
    }
    for (std::size_t point = firstPoint; point < total; ++point) {
        const auto planned = campaignPointJob(job, point, "plan", "plan");
        const auto starts = resolveOdeInitialConditions(planned.job);
        const std::size_t dimension = starts.stateDimension;
        if (starts.trajectoryCount != context.startCount) throw std::invalid_argument("sweep start count changed");
        const auto content = orbitContent(planned.job, context.settings);
        const double coordinate = planned.coordinates.front().number(static_cast<double>(point % context.line));
        const std::size_t line = point / context.line;
        if (point % context.line == 0) { lineStart = starts.values; lineCoordinate = coordinate; }
        json::Value branchContent;
        if (context.settings.continuation) {
            branchContent = content;
            json::setPath(branchContent, firstPath, json::Value{});
            branchContent.at("direction") = static_cast<double>(context.direction);
            if (!gridKey.empty()) branchContent.at("segmented_grid") = gridKey;
            branchContent.at("first_axis") = firstAxis.at("scale").number(1.0);
        }
        for (std::size_t start = 0; start < context.startCount; ++start) {
            SweepOrbitPlan orbit;
            orbit.point = point; orbit.start = start; orbit.coordinate = coordinate;
            orbit.coordinates = planned.coordinates;
            orbit.startState.assign(starts.values.begin() + static_cast<std::ptrdiff_t>(start * dimension),
                                    starts.values.begin() + static_cast<std::ptrdiff_t>((start + 1) * dimension));
            if (context.settings.continuation) {
                // Branch: the settings with the first-axis value removed, the line's seed state and
                // the direction; the orbit: branch, first-axis value and the branch's origin.
                auto branch = branchContent;
                branch.at("seed") = json::Value(json::Value::Array(
                    lineStart.begin() + static_cast<std::ptrdiff_t>(start * dimension),
                    lineStart.begin() + static_cast<std::ptrdiff_t>((start + 1) * dimension)));
                orbit.branchKey = hashOf(branch);
                const auto& lineOrigins = line < origins.size() ? origins[line].array() : json::Value::Array{};
                orbit.origin = start < lineOrigins.size() ? lineOrigins[start].number() : lineCoordinate;
                orbit.orbitKey = hashOf(json::Value(json::Value::Array{"continued", orbit.branchKey, coordinate, orbit.origin}));
            } else {
                orbit.orbitKey = hashOf(json::Value(json::Value::Array{"orbit", content,
                    json::Value(json::Value::Array(orbit.startState.begin(), orbit.startState.end()))}));
            }
            result.push_back(std::move(orbit));
        }
    }
    return result;
}

json::Value resolveSweepOrigins(const json::Value& job, const core::SweepPointIndex& index) {
    const auto context = sweepKeyContext(job);
    if (!context.settings.continuation) return job;
    json::Value result = job;
    result.at("campaign").at("sweep").object().erase("origins");
    const auto orbits = sweepOrbits(result, context);
    const auto close = [](double a, double b) { return std::abs(a - b) <= 1e-12 * std::max({1.0, std::abs(a), std::abs(b)}); };
    json::Value::Array lines;
    for (std::size_t first = 0; first < orbits.size(); first += context.line * context.startCount) {
        json::Value::Array perStart;
        for (std::size_t start = 0; start < context.startCount; ++start) {
            const auto& seed = orbits[first + start];  // the line's first point, this start
            double chosen = seed.coordinate, bestDistance = 0.0;
            bool found = false;
            // Join a known branch of the same family (settings, seed state, direction) that reached this
            // line's first value, or the value nearest upstream of it: the line then continues that
            // branch (from its known orbit there) instead of starting a new one. Ties prefer the
            // branch seeded nearest this value.
            for (const auto& known : index.byBranch(seed.branchKey)) {
                const double upstream = context.direction * (seed.coordinate - known.coordinate);
                if (upstream < 0.0 && !close(known.coordinate, seed.coordinate)) continue;
                const double distance = close(known.coordinate, seed.coordinate) ? 0.0 : upstream;
                if (!found || distance < bestDistance
                    || (distance == bestDistance && std::abs(known.origin - seed.coordinate) < std::abs(chosen - seed.coordinate))) {
                    chosen = known.origin; bestDistance = distance; found = true;
                }
            }
            perStart.emplace_back(chosen);
        }
        lines.emplace_back(std::move(perStart));
    }
    result.at("campaign").at("sweep").at("origins") = json::Value(std::move(lines));
    return result;
}

SweepReuse planSweepReuse(const json::Value& job, core::SweepPointIndex& index, const std::string& sweepId) {
    SweepReuse result;
    result.job = resolveSweepOrigins(job, index);
    const auto context = sweepKeyContext(result.job);
    const auto orbits = sweepOrbits(result.job, context);
    std::vector<std::string> keys;
    keys.reserve(orbits.size());
    for (const auto& orbit : orbits) keys.push_back(orbit.orbitKey);
    const auto known = index.find(keys);
    result.orbits = orbits.size();
    result.pointKnown.assign(campaignPointCount(result.job), true);
    std::vector<core::SweepMember> members;
    members.reserve(orbits.size());
    for (const auto& orbit : orbits) {
        if (known.count(orbit.orbitKey)) ++result.reused;
        else result.pointKnown[orbit.point] = false;
        members.push_back({sweepId, orbit.point, orbit.start, orbit.orbitKey});
    }
    if (!sweepId.empty()) {
        index.recordSettings(context.settingsKey, context.system, json::dump(context.description));
        index.setMembers(sweepId, members);
    }
    return result;
}

}  // namespace dynsyslab::workflow::detail
