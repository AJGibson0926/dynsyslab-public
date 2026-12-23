#pragma once
// Attractors of the period map P of a driven system and their basins (TaylorPeriodMap.hpp). Numerical evidence only.
//
//  - Census: each start state is settled, then a period p <= maxPeriod is detected by a close return and refined by Newton on
//    P^p(x) = x, so slow linear convergence near a flip is not mistaken for chaos; an attracting cycle (all multipliers inside
//    the unit circle) is reported with its minimal period and multipliers, anything else as a chaotic attractor sampled by its
//    orbit. Duplicates (the same cycle from another point, or a chaotic set near an earlier one) are dropped.
//  - Entry times: the first period after which an orbit stays `hold` periods within `radius` of an attractor's points; the
//    label is that attractor (-1 when it does not settle in maxPeriods). The survival P(T > k) of a chaotic saddle decays as
//    exp(-kappa k), the escape rate (Kantz & Grassberger 1985, Physica D 17:75).
//  - Uncertainty exponent: the fraction f(eps) of random states whose final attractor changes under a shift of +-eps in one
//    component scales as eps^alpha; alpha < 1 means a fractal basin boundary of box dimension D - alpha (Grebogi, McDonald, Ott &
//    Yorke 1983, Phys. Lett. A 99:415; McDonald, Grebogi, Ott & Yorke 1985, Physica D 17:125).
//  - Transient lifetimes past a crisis: entry times from points of the former chaotic attractor; their mean scales as
//    |p - p_c|^(-chi) (Grebogi, Ott & Yorke 1983, Physica D 7:181; Grebogi, Ott, Romeiras & Yorke 1987, Phys. Rev. A 36:5365).
// Ports census.py, basin.c, basins2.py, unc2.py and crisis2.py (research/pendulum-atlas/runs/numerics-2026-12-19).
#include <dynsyslab/core/TaylorPeriodMap.hpp>

#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Newton on P^p(x) = x (angles compared modulo 2 pi). Converged when |P^p(x) - x| < tolerance, or when the Newton step falls
// below stepTolerance and the residual is below 1e-7 (the residual of a strongly unstable saddle is ~1e-14 |mu|; orbits2.py).
// stepCap > 0 damps the step to that length; states beyond `bound` in any non-angle component fail.
struct CycleOptions {
    std::size_t maxIterations{30};
    double tolerance{1e-11}, stepTolerance{1e-12}, stepCap{0}, bound{1e6};
    bool stateOnly{};          // stop at the refined state: points holds it alone, `period` is the one asked for, no multipliers
};
struct PeriodMapCycle {
    bool converged{};
    std::size_t period{};                         // minimal period (divides the period asked for)
    std::vector<std::vector<double>> points;      // the orbit, points[0] the refined state
    std::vector<double> monodromy;                // DP^period at points[0], row-major
    std::vector<std::complex<double>> multipliers;
    double largestMultiplier{};                   // max |mu|
    double residual{};
    std::size_t iterations{};
};
[[nodiscard]] PeriodMapCycle periodMapCycle(const TaylorPeriodMap& map, std::vector<double> x, std::size_t period,
                                            const CycleOptions& options = {});

struct CensusOptions {
    std::size_t settle{4000};
    std::size_t maxPeriod{64};
    double closeReturn{1e-3};
    std::size_t chaoticSamples{4096};
    double chaoticMerge{0.05};    // a chaotic set within this distance of an earlier one is the same attractor
};
struct Attractor {
    std::string kind;             // "periodic" or "chaotic"
    std::size_t period{};
    std::vector<std::vector<double>> points;      // the cycle, or the chaotic samples
    std::vector<std::complex<double>> multipliers;
    double largestMultiplier{};
};
[[nodiscard]] std::vector<Attractor> attractorCensus(const TaylorPeriodMap& map, const std::vector<std::vector<double>>& starts,
                                                     const CensusOptions& options);

struct EntryOptions {
    double radius{0.05};
    std::size_t maxPeriods{4000};
    std::size_t hold{3};
    std::size_t threads{1};
};
struct EntryTimes {
    std::vector<long long> time;  // -1 when unresolved
    std::vector<int> label;       // attractor index, -1 when unresolved
};
[[nodiscard]] EntryTimes attractorEntryTimes(const TaylorPeriodMap& map, const std::vector<Attractor>& attractors,
                                             const std::vector<std::vector<double>>& starts, const EntryOptions& options);

struct EscapeRate {
    std::vector<double> survival;  // P(T > k), k = 0 .. max T
    std::optional<double> kappa;   // fit of ln P on the tail lowFraction < P < highFraction (at least 6 points)
    double mean{}, maximum{};
    std::size_t resolved{}, unresolved{};
};
[[nodiscard]] EscapeRate escapeRate(const std::vector<long long>& times, double lowFraction = 3e-4, double highFraction = 0.1);

struct UncertaintyOptions {
    std::size_t samples{1500};
    std::vector<double> shifts;           // eps values; default 1e-1 .. 1e-6, two per decade
    std::size_t component{0};
    std::vector<double> low, high;        // the box of random states
    std::uint64_t seed{11};
    std::size_t minCount{10};             // shifts with fewer uncertain states are not fitted
    EntryOptions entry;
};
struct Uncertainty {
    std::vector<double> shifts, fractions;
    std::vector<std::size_t> uncertain;
    std::optional<double> exponent, standardError;   // alpha (weighted fit, weights = counts) and its standard error
    std::size_t pointsUsed{};
};
[[nodiscard]] Uncertainty basinUncertainty(const TaylorPeriodMap& map, const std::vector<Attractor>& attractors,
                                           const UncertaintyOptions& options);

struct Lifetimes {
    double mean{}, median{}, standardError{};
    std::size_t finished{}, unfinished{};
};
[[nodiscard]] Lifetimes transientLifetimes(const EntryTimes& entries);

// Uniform random states in a box (a fixed-seed generator, so results repeat).
[[nodiscard]] std::vector<std::vector<double>> randomStates(const std::vector<double>& low, const std::vector<double>& high,
                                                            std::size_t count, std::uint64_t seed);

}  // namespace dynsyslab::core
