#include "SweepWindows.hpp"
#include "SweepPointJob.hpp"
#include "SweepSeeds.hpp"

#include <dynsyslab/core/Settings.hpp>
#include <dynsyslab/core/StableWindows.hpp>
#include <dynsyslab/workflow/Sweep.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow::detail {
namespace {

std::size_t setting(const char* name) { return std::size_t(core::settings::number("sweeps", std::string("coexisting.") + name)); }

}  // namespace

SweepWindowSearch followStableWindows(const std::filesystem::path& root, const std::string& source, double first, double last,
                                      const json::Value& slice, std::size_t points, const json::Value& job) {
    SweepWindowSearch result;
    const auto at = [&](double parameter) {
        json::Value::Object request{{"source", source}, {"parameter", parameter}, {"ordinate", 0.0}};
        if (!slice.isNull()) request.emplace("slice", slice);
        return json::Value(std::move(request));
    };
    SweepPointJob point;
    try { point = sweepPointJob(root, at((first + last) / 2)); } catch (const std::invalid_argument&) { return result; }
    if (!point.stroboscopic || std::abs(point.wrap - 6.283185307179586) > 1e-9) return result;
    const auto family = pointFamily(point);
    const auto member = family((first + last) / 2);
    const auto dimension = member.first->descriptor().stateDimension;
    if (!(member.second.frequencyHz > 0) || point.component >= dimension) return result;

    // The box: a full turn of the angle, and half as much again as the diagram's orbits and the search's own starts reach.
    core::StableWindowOptions options;
    options.low.assign(dimension, 0.0);
    options.high.assign(dimension, 0.0);
    const auto include = [&](std::size_t c, double value) { options.low[c] = std::min(options.low[c], value); options.high[c] = std::max(options.high[c], value); };
    for (const double parameter : {first, (first + last) / 2, last})
        for (const auto& seed : sweepSeeds(root, point, parameter, 0.0, slice, dimension))
            for (std::size_t i = 0; i < seed.samples.size(); ++i) include(i % dimension, seed.samples[i]);
    const auto& ranges = job.at("initial_conditions").at("ranges").array();
    for (std::size_t c = 0; c < std::min(dimension, ranges.size()); ++c) for (const auto& end : ranges[c].array()) include(c, end.number());
    for (std::size_t c = 0; c < dimension; ++c) {
        if (c == point.component) { options.low[c] = -point.wrap / 2; options.high[c] = point.wrap / 2; continue; }
        if (!(options.low[c] < options.high[c])) return result;
        const double more = 0.25 * (options.high[c] - options.low[c]);
        options.low[c] -= more;
        options.high[c] += more;
    }
    options.maxPeriod = setting("longest_period");
    options.values = setting("values");
    options.seeds = setting("seeds");
    options.wrap = point.wrap;
    options.threads = std::max(1u, std::thread::hardware_concurrency() / 2);
    core::StroboscopicSettings map;
    map.angles = {point.component};
    const auto search = core::stableWindows(family, map, first, last, options);
    result.found = search.windows.size();
    result.cycles = search.cycles;

    const double near = core::settings::number("sweeps", "coexisting.shown_distance");
    std::vector<const core::StableWindow*> wanted;
    for (const auto& window : search.windows) {
        const auto seeds = sweepSeeds(root, point, window.startParameter, 0.0, slice, dimension);
        const bool shown = std::any_of(seeds.begin(), seeds.end(), [&](const auto& seed) {
            if (seed.distance > std::abs(window.end - window.birth)) return false;       // of another window, or of none
            return std::all_of(window.start.begin(), window.start.end(), [&](const auto& x) {
                for (std::size_t i = 0; i + dimension <= seed.samples.size(); i += dimension) {
                    double sum = 0;
                    for (std::size_t c = 0; c < dimension; ++c) {
                        const double d = seed.samples[i + c] - x[c];
                        sum += std::pow(c == point.component ? std::remainder(d, point.wrap) : d, 2);
                    }
                    if (sum <= near * near) return true;
                }
                return false;
            });
        });
        if (shown) ++result.shown;
        else if (wanted.size() < setting("most_windows")) wanted.push_back(&window);
        else ++result.left;
    }
    if (wanted.empty()) return result;
    const std::size_t each = std::max(setting("least_points"), points / wanted.size());
    for (const auto* window : wanted) {
        // From just inside the window to where its attractor should vanish, each value starting where the one before it ended.
        const double from = window->startParameter, to = std::clamp(window->lastExpected(), first, last);
        json::Value::Array values;
        for (std::size_t i = 0; i < each; ++i) {
            const double value = from + (to - from) * double(i) / double(each - 1);
            if (values.empty() || value != values.back().number()) values.emplace_back(value);
        }
        if (values.size() < 2) continue;
        auto follow = job;
        follow.at("label") = job.at("label").string() + " \xC2\xB7 period-" + std::to_string(window->period) + " window";
        json::Value::Array state;
        for (const double x : window->start.front()) state.emplace_back(x);
        follow.at("initial_conditions") = json::Value::Object{{"mode", "explicit"}, {"count", 1.0}, {"clusters", 1.0}, {"values", json::Value::Array{std::move(state)}}};
        auto& campaign = follow.at("campaign");
        campaign.at("sweep").at("continuation") = true;
        campaign.object().erase("systems_per_job");
        auto& axis = campaign.at("axes").array().front();
        for (const char* key : {"linspace", "start", "stop", "points", "count"}) axis.object().erase(key);
        axis.at("values") = std::move(values);
        result.sweeps.push_back(submitSweep(root, follow));
    }
    return result;
}

}  // namespace dynsyslab::workflow::detail
