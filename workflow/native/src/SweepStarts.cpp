#include "SweepStarts.hpp"
#include "SweepSeeds.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow::detail {
namespace {

// Whether every point of `a` lies near one of `b`, in every component. A branch before and after a flip is the same place.
bool within(const std::vector<double>& a, const std::vector<double>& b, std::size_t dimension, std::size_t angle, double wrap, double reach) {
    for (std::size_t i = 0; i + dimension <= a.size(); i += dimension) {
        bool found = false;
        for (std::size_t j = 0; j + dimension <= b.size() && !found; j += dimension) {
            double sum = 0;
            for (std::size_t c = 0; c < dimension; ++c) {
                double d = a[i + c] - b[j + c];
                if (c == angle) d = std::remainder(d, wrap);
                sum += d * d;
            }
            found = sum <= reach * reach;
        }
        if (!found) return false;
    }
    return true;
}

}  // namespace

std::size_t addKnownAttractors(const std::filesystem::path& root, const std::string& source, const std::vector<double>& at,
                               const json::Value& slice, json::Value& job) {
    const auto& starts = std::as_const(job).at("initial_conditions");
    if (starts.at("mode").string("default") != "explicit" || !starts.at("cluster_specs").array().empty()) return 0;
    const auto& rows = starts.at("values").array();
    if (rows.empty() || rows.front().array().empty() || double(rows.size()) != starts.at("count").number(1.0)) return 0;
    const auto dimension = rows.front().array().size();
    const auto most = std::size_t(core::settings::number("sweeps", "refinement.known_attractors"));
    const double reach = core::settings::number("sweeps", "refinement.same_attractor");
    std::vector<std::vector<double>> found;      // section samples of the attractors taken so far
    json::Value::Array values = rows;
    for (const double parameter : at) {
        json::Value::Object request{{"source", source}, {"parameter", parameter}, {"ordinate", 0.0}};
        if (!slice.isNull()) request.emplace("slice", slice);
        std::vector<SweepSeed> seeds;
        double wrap = 0;
        std::size_t angle = 0;
        try {
            const auto point = sweepPointJob(root, json::Value(request));
            wrap = point.wrap;
            angle = point.component;
            seeds = sweepSeeds(root, point, parameter, 0.0, slice, dimension);
        } catch (const std::invalid_argument&) { return 0; }   // no wrapped coordinate: its attractors are not told apart
        for (auto& seed : seeds) {
            if (found.size() >= most) break;
            if (std::any_of(found.begin(), found.end(), [&](const auto& other) {
                    return within(seed.samples, other, dimension, angle, wrap, reach) && within(other, seed.samples, dimension, angle, wrap, reach); })) continue;
            // Always the same point of a cycle, rounded: the same range asked for again has the same starts, and its orbits are known.
            const auto angleOf = [&](std::size_t i) { return std::remainder(seed.samples[i + angle], wrap); };
            std::size_t first = 0;
            for (std::size_t i = dimension; i + dimension <= seed.samples.size(); i += dimension) if (angleOf(i) < angleOf(first) - 1e-4) first = i;
            json::Value::Array row;
            for (std::size_t c = 0; c < dimension; ++c)      // the angle within one turn of zero
                row.emplace_back(std::round(1e3 * (c == angle ? angleOf(first) : seed.samples[first + c])) / 1e3);
            values.emplace_back(std::move(row));
            found.push_back(std::move(seed.samples));
        }
    }
    if (found.empty()) return 0;
    auto& changed = job.at("initial_conditions");
    changed.at("count") = double(values.size());
    changed.at("values") = std::move(values);
    changed.object().erase("cluster_sizes");
    return found.size();
}

}  // namespace dynsyslab::workflow::detail
