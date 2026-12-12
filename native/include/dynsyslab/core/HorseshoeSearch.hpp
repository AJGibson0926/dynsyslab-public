#pragma once
// Numerical search for h-sets of a topological horseshoe of a strongly dissipative planar map f (double precision; the proof
// is CoveringRelations.hpp's job). The method follows the one-dimensional picture of a thin chaotic attractor:
//  1. A saddle fixed point z of f in the attractor (Newton from the attractor's closest return, or from a guess).
//  2. Its unstable manifold W^u(z), grown by iterating a fundamental domain with point insertion (Krauskopf & Osinga 1998,
//     "Growing 1D and quasi-2D unstable manifolds of maps", J. Comput. Phys. 146:404; Hobson 1993, J. Comput. Phys. 104:14),
//     cut at the first fold of each branch: the spine, an arc that spans the attractor (for a unimodal-like map the interval
//     [f^2(c), f(c)]).
//  3. The one-dimensional model: f^k of points of the spine, projected back to the spine by nearest point (the stable
//     foliation is nearly orthogonal to the thin attractor in the projection's error budget).
//  4. A full m-shift of the model: a target arc J and m laps of f^k each with a sub-arc I_l inside J whose image covers J
//     enlarged by a margin on each side; the score log(m)/k is maximized over J and k <= maxIterate.
//  5. h-sets: parallelograms on the chords of the arcs I_l, with the exit direction along the chord, the entry direction the
//     most contracted direction of Df^k at the arc's midpoint, and a width that holds the arc and every image arc crossing it.
// For a map with an angle (anglePeriod = 2 pi in component 0), points are compared modulo the period and the winding of each
// relation is reported.
#include <dynsyslab/core/CoveringRelations.hpp>

#include <array>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

using PlanarPoint = std::array<double, 2>;
using PlanarPointMap = std::function<PlanarPoint(const PlanarPoint&)>;   // f in the lift, double precision

struct HorseshoeSearchOptions {
    std::size_t maxIterate{6};          // k <= maxIterate applications of f
    std::size_t samples{3000};          // points along the spine for the one-dimensional model
    double margin{0.08};
    double maxSheetDistance{0.01};      // image arcs used stay this close to the spine (fraction of its length): thin h-sets                // image arcs overshoot the target by this fraction of its length on each side
    std::size_t targetGrid{40};         // candidate end points of the target arc J
    double manifoldStart{1e-6};         // distance of the first fundamental domain from z
    double manifoldSpacing{2e-3};       // largest gap between manifold points
    double maxArcLength{40};            // per branch
    std::size_t maxManifoldPoints{60000};
    double foldAngle{2.4};              // a branch has folded once its tangent has turned this many radians in total
    double widthFactor{2.0};            // entry half-width = widthFactor * measured half-spread + minHalfWidth
    double minHalfWidth{1e-5};
    std::size_t settle{500};            // iterations onto the attractor before the closest-return search
    std::size_t returnSamples{4000};
};

struct HorseshoeSearchResult {
    bool found{};
    std::string note;
    PlanarPoint saddle{};
    int saddleWinding{};
    double unstableMultiplier{}, stableMultiplier{};
    std::vector<PlanarPoint> spine;
    std::vector<double> spineArc;                 // cumulative arc length
    std::size_t iterate{};                        // k
    std::vector<std::array<double, 2>> arcs;      // [sigma0, sigma1] of each I_l along the spine
    std::array<double, 2> target{};               // J
    std::vector<HSet> sets;
    std::vector<int> windings;                    // m x m, row-major: winding of f^k from set l to set m
    double entropyEstimate{};                     // log(m) / k
    bool precheck{};                              // the double-precision edge test passed
    std::vector<double> modelSigma, modelImage;   // the one-dimensional model f^k on the spine grid (diagnostics)
};

// start: a point in the attractor's basin (settled first), or the saddle itself when saddleIsGiven.
[[nodiscard]] HorseshoeSearchResult searchHorseshoe(const PlanarPointMap& f, const PlanarPoint& start, bool saddleIsGiven,
                                                    double anglePeriod, const HorseshoeSearchOptions& options = {});

// The double-precision edge test of HorseshoeSearch (samples per edge): every relation l -> m with its winding.
[[nodiscard]] bool precheckCoverings(const PlanarPointMap& fk, const std::vector<HSet>& sets, const std::vector<int>& windings,
                                     double anglePeriod, std::size_t samplesPerEdge, std::string* failure = nullptr);

}  // namespace dynsyslab::core
