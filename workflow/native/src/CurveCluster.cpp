#include <dynsyslab/workflow/CurveCluster.hpp>
#include "JobDefaults.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace dynsyslab::workflow {
namespace {

std::array<double, 2> pair(const json::Value& value, std::array<double, 2> fallback, const char* name) {
    if (value.isNull()) return fallback;
    const auto& rows = value.array();
    if (rows.size() != 2) throw std::invalid_argument(std::string("curve IC ") + name + " needs two numbers");
    return {rows[0].number(), rows[1].number()};
}

}  // namespace

json::Value curveClusterJson(const CurveCluster& cluster) {
    const auto& c = cluster.curve;
    json::Value::Array center(cluster.center.begin(), cluster.center.end());
    json::Value::Object out{{"mode", std::string("curve")}, {"shape", std::string(core::curveShapeName(c.shape))}, {"distribution", std::string(core::curveLawName(c.law))},
        {"states", json::Value::Array{double(cluster.states[0]), double(cluster.states[1])}}, {"center", json::Value(std::move(center))},
        {"size", c.size}, {"angle", c.angle}, {"unit", json::Value::Array{c.unit[0], c.unit[1]}}, {"seed", double(cluster.seed)}};
    if (c.shape == core::CurveShape::ellipse) out["aspect"] = c.aspect;
    if (c.law != core::CurveLaw::uniform) { out["mean"] = c.mean; out["spread"] = c.spread; }
    return json::Value(std::move(out));
}

CurveCluster curveCluster(const json::Value& spec, std::size_t dimension) {
    CurveCluster out;
    const auto states = pair(spec.at("states"), {0, 1}, "states");
    for (int k = 0; k < 2; ++k) {
        if (!(states[k] >= 0) || std::floor(states[k]) != states[k] || states[k] >= double(dimension))
            throw std::invalid_argument("curve IC states must be two of the system's states");
        out.states[k] = std::size_t(states[k]);
    }
    if (out.states[0] == out.states[1]) throw std::invalid_argument("curve IC states must differ");
    for (const auto& value : spec.at("center").array()) out.center.push_back(value.number());
    if (out.center.empty()) out.center.assign(dimension, 0.0);
    if (out.center.size() != dimension) throw std::invalid_argument("curve IC center must cover every state");
    auto& c = out.curve;
    c.shape = core::curveShapeFromName(spec.at("shape").string("circle"));
    c.law = core::curveLawFromName(spec.at("distribution").string("uniform"));
    c.center = {out.center[out.states[0]], out.center[out.states[1]]};
    c.unit = pair(spec.at("unit"), {1, 1}, "unit");
    c.size = spec.at("size").number(1);
    c.angle = spec.at("angle").number(0);
    c.aspect = spec.at("aspect").number(jobDefault("curve-cluster.aspect"));
    c.mean = spec.at("mean").number(0);
    c.spread = spec.at("spread").number(1);
    if (!(c.mean >= 0) || !(c.mean <= 1)) throw std::invalid_argument("curve IC mean is a place along the curve from 0 to 1");
    out.seed = std::uint64_t(std::max(0.0, spec.at("seed").number(0)));
    (void)core::CurveDistribution(c);
    return out;
}

std::vector<double> curveClusterValues(const CurveCluster& cluster, std::size_t count) {
    std::vector<double> values;
    values.reserve(count * cluster.center.size());
    for (const auto& point : core::CurveDistribution(cluster.curve).sample(count, cluster.seed)) {
        auto state = cluster.center;
        state[cluster.states[0]] = point[0];
        state[cluster.states[1]] = point[1];
        values.insert(values.end(), state.begin(), state.end());
    }
    return values;
}

std::vector<std::size_t> equalClusterSizes(std::size_t trajectories, std::size_t clusters) {
    clusters = std::clamp<std::size_t>(clusters, 1, std::max<std::size_t>(1, trajectories));
    std::vector<std::size_t> sizes(clusters);
    for (std::size_t t = 0; t < trajectories; ++t) ++sizes[std::min(clusters - 1, t * clusters / trajectories)];
    return sizes;
}

std::vector<std::size_t> clusterSizes(const json::Value& initial, std::size_t trajectories) {
    const auto clusters = std::size_t(std::max(1.0, initial.at("clusters").number(1)));
    const auto& given = initial.at("cluster_sizes").array();
    if (given.empty()) return equalClusterSizes(trajectories, clusters);
    std::vector<std::size_t> sizes;
    for (const auto& value : given) {
        const double size = value.number();
        if (!(size >= 1) || std::floor(size) != size) throw std::invalid_argument("initial_conditions.cluster_sizes must be positive whole numbers");
        sizes.push_back(std::size_t(size));
    }
    if (sizes.size() != clusters || std::accumulate(sizes.begin(), sizes.end(), std::size_t(0)) != trajectories)
        throw std::invalid_argument("initial_conditions.cluster_sizes needs one size per cluster, adding up to the trajectory count");
    return sizes;
}

std::size_t clusterOf(const std::vector<std::size_t>& sizes, std::size_t trajectory) {
    std::size_t cluster = 0, end = sizes.empty() ? 0 : sizes[0];
    while (cluster + 1 < sizes.size() && trajectory >= end) end += sizes[++cluster];
    return cluster;
}

namespace {

json::Value stateRow(const std::vector<double>& state) { return json::Value(json::Value::Array(state.begin(), state.end())); }
struct Draft {                         // an initial_conditions block taken apart
    json::Value& initial;
    std::size_t count;
    std::vector<std::size_t> sizes;
    json::Value::Array specs, rows;    // rows: empty unless every trajectory's state is written out

    explicit Draft(json::Value& block) : initial(block), count(std::size_t(std::max(1.0, std::as_const(block).at("count").number(1)))),
        sizes(clusterSizes(block, count)), specs(std::as_const(block).at("cluster_specs").array()) {
        specs.resize(sizes.size());
        if (std::as_const(block).at("mode").string() == "explicit") rows = std::as_const(block).at("values").array();
        if (rows.size() != count) rows.clear();
    }
    std::size_t first(std::size_t cluster) const { return std::accumulate(sizes.begin(), sizes.begin() + std::ptrdiff_t(cluster), std::size_t(0)); }
    void store() {
        auto& object = initial.object();
        object["count"] = double(std::accumulate(sizes.begin(), sizes.end(), std::size_t(0)));
        object["clusters"] = double(sizes.size());
        json::Value::Array counts;
        for (const auto size : sizes) counts.emplace_back(double(size));
        object["cluster_sizes"] = json::Value(std::move(counts));
        if (std::all_of(specs.begin(), specs.end(), [](const auto& spec) { return spec.isNull(); })) specs.clear();
        object["cluster_specs"] = json::Value(std::move(specs));
        if (!rows.empty()) object["values"] = json::Value(std::move(rows));
    }
};

}  // namespace

void addCurveCluster(json::Value& initial, const std::vector<std::vector<double>>& states, const CurveCluster& cluster, std::size_t count) {
    if (!count) throw std::invalid_argument("a cluster needs at least one trajectory");
    initial.object()["count"] = double(std::max<std::size_t>(1, states.size()));
    Draft draft(initial);
    if (states.empty()) { draft.sizes.clear(); draft.specs.clear(); }
    draft.rows.clear();
    for (const auto& state : states) draft.rows.push_back(stateRow(state));
    const auto values = curveClusterValues(cluster, count);
    const auto dimension = cluster.center.size();
    for (std::size_t k = 0; k < count; ++k) draft.rows.push_back(stateRow({values.begin() + std::ptrdiff_t(k * dimension), values.begin() + std::ptrdiff_t((k + 1) * dimension)}));
    draft.sizes.push_back(count);
    draft.specs.push_back(curveClusterJson(cluster));
    initial.object()["mode"] = std::string("explicit");
    draft.store();
}

void addClusterTrajectory(json::Value& initial, std::size_t cluster) {
    Draft draft(initial);
    if (cluster >= draft.sizes.size()) {   // it starts where the last trajectory does
        if (!draft.rows.empty()) draft.rows.push_back(json::Value(draft.rows.back()));
        draft.sizes.push_back(1);
        draft.specs.emplace_back();
        draft.store();
        return;
    }
    const auto end = draft.first(cluster) + draft.sizes[cluster];
    if (!draft.rows.empty()) {
        auto row = draft.rows[end - 1];
        const auto& spec = std::as_const(draft.specs[cluster]);
        if (spec.at("mode").string() == "curve") {
            const auto dimension = row.array().size();
            const auto values = curveClusterValues(curveCluster(spec, dimension), draft.sizes[cluster] + 1);
            row = stateRow({values.end() - std::ptrdiff_t(dimension), values.end()});
        }
        draft.rows.insert(draft.rows.begin() + std::ptrdiff_t(end), std::move(row));
    }
    ++draft.sizes[cluster];
    draft.store();
}

bool removeCluster(json::Value& initial, std::size_t cluster) {
    Draft draft(initial);
    if (draft.sizes.size() < 2 || cluster >= draft.sizes.size()) return false;
    const auto first = std::ptrdiff_t(draft.first(cluster));
    if (!draft.rows.empty()) draft.rows.erase(draft.rows.begin() + first, draft.rows.begin() + first + std::ptrdiff_t(draft.sizes[cluster]));
    draft.sizes.erase(draft.sizes.begin() + std::ptrdiff_t(cluster));
    draft.specs.erase(draft.specs.begin() + std::ptrdiff_t(cluster));
    draft.store();
    return true;
}

bool removeTrajectory(json::Value& initial, std::size_t trajectory) {
    Draft draft(initial);
    if (draft.count < 2 || trajectory >= draft.count) return false;
    const auto cluster = clusterOf(draft.sizes, trajectory);
    if (draft.sizes[cluster] == 1) return removeCluster(initial, cluster);
    if (!draft.rows.empty()) {
        draft.rows.erase(draft.rows.begin() + std::ptrdiff_t(trajectory));
        draft.specs[cluster] = {};     // its curve would draw the removed state again; the others are written out
    }
    --draft.sizes[cluster];
    draft.store();
    return true;
}

}  // namespace dynsyslab::workflow
