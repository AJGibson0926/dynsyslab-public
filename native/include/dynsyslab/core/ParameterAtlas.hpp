#pragma once
// Adaptive two-parameter atlas of the attractors of a driven system's period map (TaylorPeriodMap.hpp): a quadtree over
// (p0, p1) that evaluates a coarse grid, then refines only the cells whose attractor class differs from a neighbour's
// (adaptive mesh refinement where the solution is not smooth, Berger & Oliger 1984, J. Comput. Phys. 53:484), for parameter
// planes of attractor types such as those of Barrio, Blesa & Serrano 2009, Physica D 238:1087.
//
// Per cell, at its centre:
//  - adaptive transient: the orbit runs in chunks; after `minSettle` periods each chunk looks for a close return of period
//    p <= maxPeriod and then runs Newton on P^p(x) = x (periodMapCycle). An attracting cycle found this way ends the transient
//    early, also next to a flip or fold where plain iteration converges slowly (multiplier near -1 or +1);
//  - otherwise, after `maxSettle` periods, the largest Lyapunov exponent over `lyapunovPeriods` (Benettin et al. 1980,
//    Meccanica 15:9) separates chaotic attractors from unresolved ones;
//  - starts: `starts` first; only when they end on different attractors (coexistence) are `extraStarts` run too;
//  - mirror twins come free: with the half-period symmetry x(t) -> S x(t + T/2) (HalfPeriodMap.hpp; Swift & Wiesenfeld 1984,
//    Phys. Rev. Lett. 52:705), G(cycle) is a cycle of P, added when it is new.
// The cell's class is the sorted list of its attractors: "P<p>" for a cycle of period p (with "r<w>" when it rotates w turns
// per period), "C" chaotic, "U" unresolved, joined by "+".
// Numerical evidence only.
#include <dynsyslab/core/BifurcationCurves.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct AtlasOptions {
    double p0Low{}, p0High{1}, p1Low{}, p1High{1};
    std::size_t base0{16}, base1{16};          // base grid (cells along p0 and p1)
    std::size_t maxDepth{3};                   // refinement levels below the base
    std::vector<std::vector<double>> starts{{0.0, 0.0}, {3.0, 0.0}};
    std::vector<std::vector<double>> extraStarts{{1.5, 2.0}, {-1.5, -2.0}, {0.0, 4.0}, {0.0, -4.0}, {-2.5, 1.0}, {2.5, -1.0}};
    std::size_t chunk{50}, minSettle{100}, maxSettle{1500}, maxPeriod{32};
    double newtonRadius{2e-2};                 // Newton is tried when a close return is within this distance
    double sameAttractor{1e-4};                // cycle points closer than this are the same attractor
    std::size_t lyapunovPeriods{600};
    double chaosThreshold{5e-3};               // exponent per period above this: chaotic
    bool mirrorTwins{true};
    std::size_t threads{1};
};

struct AtlasAttractor {
    std::string kind;                           // "periodic", "chaotic", "unresolved"
    std::size_t period{};
    int winding{};                              // turns of the angle per period of the cycle
    double lyapunov{};                          // per period (chaotic and unresolved)
    double largestMultiplier{};                 // periodic
    std::vector<double> point;
};

struct AtlasCell {
    double p0{}, p1{};
    std::size_t level{}, i{}, j{};              // index on the grid of its level
    int label{};                                // index into AtlasResult::classes
    std::size_t periods{};                      // periods integrated for this cell
    std::vector<AtlasAttractor> attractors;
};

struct AtlasResult {
    std::size_t n0{}, n1{};                     // final grid (base << maxDepth)
    std::vector<int> labels;                    // n1 rows of n0 (row j: p1 index), class index per final pixel
    std::vector<std::string> classes;
    std::vector<AtlasCell> cells;               // every evaluated cell
    std::vector<std::size_t> evaluatedPerLevel;
    std::size_t periods{};
    double seconds{};
};

// Classifies the attractors at one parameter point.
[[nodiscard]] std::vector<AtlasAttractor> atlasAttractors(const TaylorPeriodMap& map, const AtlasOptions& options,
                                                          const std::vector<std::size_t>& angles, const std::vector<double>& reflection,
                                                          std::size_t* periods = nullptr);

// The adaptive atlas of a Taylor family over the box of `options`.
[[nodiscard]] AtlasResult parameterAtlas(const TaylorFamily& family, const AtlasOptions& options);

}  // namespace dynsyslab::core
