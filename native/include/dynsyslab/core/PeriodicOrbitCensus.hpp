#pragma once
// Periodic orbits of the period map P of a driven system, counted (TaylorPeriodMap.hpp, AttractorCensus.hpp). Numerical:
// the counts are lower bounds, since seeds can miss orbits.
//
//  - Census: Newton on P^n(x) = x for n = 1..maxPeriod from a grid of seeds, from close returns of short transient orbits
//    (they shadow the chaotic saddle) and from given extra seeds (the orbits at the previous parameter of a line: continuation).
//    Each solution is reduced to its minimal period p and its whole orbit, and orbits are deduplicated as orbits, so
//    N(P^n) = sum over p | n of p N_p, with N_p the prime orbits of period p. For a hyperbolic horseshoe the topological entropy
//    is h = lim (1/n) ln N(P^n) (Bowen 1971, Trans. AMS 153:401); ln N(P^n) / n is reported as the crude estimate it is.
//  - Window order: along a parameter line, the periods of the attracting cycles in the order they appear, against the
//    U-sequence of the logistic map (the superstable parameters of f_r(x) = r x (1 - x) past r_inf; Metropolis, Stein & Stein
//    1973, J. Combin. Theory A 15:25): a unimodal-like family shows its windows in that order (Milnor & Thurston 1988).
// Ports orbits2.py, orbsearch.py, c8_dense.py (research/pendulum-atlas/runs/numerics-2026-12-19) and windows/mss_scan.py
// (research/koopman-renormalization).
#include <dynsyslab/core/AttractorCensus.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace dynsyslab::core {

struct OrbitCensusOptions {
    std::size_t maxPeriod{6};
    std::vector<double> low, high;        // the seed box (also the bound: orbits leaving 3x the box in a non-angle component fail)
    std::size_t grid{40};                 // seeds per axis of the box (planar boxes; higher dimensions use random seeds)
    std::size_t gridSamples{0};           // when > 0, a random subset of the grid seeds per n (orbits2.py: 600 for n > 2)
    std::size_t transientStarts{400};     // starts of the transient orbits for close returns (0: none)
    std::size_t transientLength{60};
    double closeReturn{0.25};
    std::size_t maxCloseReturns{1500};
    double dedupe{1e-5};
    CycleOptions newton{25, 1e-11, 1e-12, 0.5, 1e6};
    std::uint64_t seed{1};
    // Trial states run Newton's method on a coarse copy of the map (degree screenOrder, screenSteps per period; 0: the map
    // itself); only the cycles not met before are then refined on the map.
    std::size_t screenOrder{10}, screenSteps{24};
    std::size_t threads{1};               // 0: half of the processor's; the result does not depend on it
};
struct PrimeOrbit {
    std::size_t period{};
    std::vector<std::vector<double>> points;
    double largestMultiplier{};
};
struct OrbitCensus {
    std::vector<PrimeOrbit> orbits;
    std::vector<std::size_t> prime, saddles, fixedPoints;   // index n - 1: N_n, saddles (|mu| > 1) among them, N(P^n)
    std::vector<double> entropyEstimate;                    // ln max(N(P^n), 1) / n
    std::size_t seeds{};
};
[[nodiscard]] OrbitCensus periodicOrbitCensus(const TaylorPeriodMap& map, const OrbitCensusOptions& options,
                                              const std::vector<std::vector<double>>& extraSeeds = {});

// The attracting period at each parameter (0 when none <= maxPeriod is found from `start` after `settle` periods), and the
// windows: maximal runs of one period, in parameter order.
struct Window { std::size_t period{}; double from{}, to{}; };
[[nodiscard]] std::vector<Window> windowsFromPeriods(const std::vector<double>& parameters, const std::vector<std::size_t>& periods);
// Superstable parameters of the logistic map past r_inf = 3.5699456718709 with minimal period <= maxPeriod, sorted: the
// U-sequence. Found as sign changes of f_r^p(1/2) - 1/2 on a grid of `grid` points refined by bisection.
[[nodiscard]] std::vector<Window> logisticUSequence(std::size_t maxPeriod, std::size_t grid = 200000);
// True when the window periods (consecutive repeats merged, periods > maxPeriod and 0 dropped) occur in the U-sequence's order.
[[nodiscard]] bool followsUSequence(const std::vector<Window>& windows, const std::vector<Window>& uSequence, std::size_t maxPeriod);

}  // namespace dynsyslab::core
