#pragma once
// The initial-condition mode "curve": points on a line, circle, ellipse or star in the plane of two states, spread along it by a
// uniform, Gaussian, exponential or triangular law (core/CurveDistribution.hpp).
//
//   {"mode": "curve", "shape": "circle", "states": [0, 1], "center": [full state], "size": 0.4, "angle": 0, "aspect": 0.5,
//    "unit": [1, 1], "distribution": "gaussian", "mean": 0.25, "spread": 1, "seed": 7}
#include <dynsyslab/workflow/Json.hpp>
#include <dynsyslab/core/CurveDistribution.hpp>

#include <cstdint>
#include <vector>

namespace dynsyslab::workflow {

struct CurveCluster {
    core::CurveSpecification curve;
    std::array<std::size_t, 2> states{0, 1};   // the plane
    std::vector<double> center;                // every state; the two of the plane are also the curve's center
    std::uint64_t seed{};
};

[[nodiscard]] json::Value curveClusterJson(const CurveCluster& cluster);
[[nodiscard]] CurveCluster curveCluster(const json::Value& specification, std::size_t stateDimension);   // throws std::invalid_argument
[[nodiscard]] std::vector<double> curveClusterValues(const CurveCluster& cluster, std::size_t count);    // count x states

// How many trajectories each cluster holds: initial_conditions.cluster_sizes when given (one positive whole number per cluster, adding up to
// `trajectories`), and otherwise as equal as they can be. Clusters hold consecutive trajectories.
[[nodiscard]] std::vector<std::size_t> clusterSizes(const json::Value& initialConditions, std::size_t trajectories);
[[nodiscard]] std::vector<std::size_t> equalClusterSizes(std::size_t trajectories, std::size_t clusters);
[[nodiscard]] std::size_t clusterOf(const std::vector<std::size_t>& sizes, std::size_t trajectory);

// Edits of an initial_conditions block whose clusters have sizes of their own (cluster_sizes), as a person builds it up. The states of
// every trajectory are written out in "values"; a cluster drawn along a curve also keeps its curve in "cluster_specs", so one more
// trajectory in it is one more draw from the same law.
void addCurveCluster(json::Value& initialConditions, const std::vector<std::vector<double>>& states, const CurveCluster& cluster,
                     std::size_t count);                                             // `states`: of the trajectories there already
void addClusterTrajectory(json::Value& initialConditions, std::size_t cluster);      // at its end; `cluster` past the last: a new one
bool removeCluster(json::Value& initialConditions, std::size_t cluster);             // false for the only one
bool removeTrajectory(json::Value& initialConditions, std::size_t trajectory);       // false for the only one; an emptied cluster goes too

}  // namespace dynsyslab::workflow
