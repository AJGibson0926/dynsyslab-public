#pragma once
// Long-time statistics of the period map P of a driven system (TaylorPeriodMap.hpp). Numerical evidence, not certificates.
//
//  - Largest Lyapunov exponent per forcing period by a renormalized tangent vector (Benettin, Galgani, Giorgilli & Strelcyn 1980,
//    Meccanica 15:9), after a transient, in blocks: the block means give a standard error (batch means; Flyvbjerg & Petersen
//    1989, J. Chem. Phys. 91:461). The mean log-determinant per period (Liouville's formula in the same series) gives the sum of
//    the exponents, so for a planar map the second exponent and the Kaplan-Yorke dimension 1 + lambda_1 / |lambda_2| (Kaplan &
//    Yorke 1979) come at no cost. Replaces the 256-period exponent of the sweep labels where precision matters (gap G1):
//    near a cascade's accumulation point the exponent is ~1e-3 per period and needs ~1e6 periods.
//  - Band count of a stroboscopic record: the attractor has 2^k bands when the classes of the strobe index modulo 2^k are
//    pairwise separated. Each level is tested on its own sample size (a fixed count per class), against each class's own
//    spacing (a high quantile of its nearest-neighbour distances), with a margin: the research detector compared all levels
//    on one record with the median spacing, which at depth 7 left 1024 points per class and placed merges early. A precise
//    merge is a tangency of invariant manifolds (HomoclinicTangency.hpp); bandMergeBracket only brackets it.
//  - Phase slips past the merge of two bands (a two-state label flips relative to the index parity) and the alternating
//    autocorrelation of an observable, whose decay rate is the Koopman resonance near -1 (Grebogi, Ott, Romeiras & Yorke 1987,
//    Phys. Rev. A 36:5365; research/koopman-renormalization THEORY section F).
#include <dynsyslab/core/TaylorPeriodMap.hpp>

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

namespace dynsyslab::core {

struct PeriodMapLyapunovOptions {
    std::size_t transient{30000};    // periods discarded (the tangent vector is renormalized during them too)
    std::size_t blocks{20};
    std::size_t blockLength{10000};  // periods per block; the exponent uses blocks * blockLength periods
    std::size_t strobeSamples{0};    // the last strobe points kept (for band counts), at most blocks * blockLength
};
struct PeriodMapLyapunov {
    double exponent{};               // largest Lyapunov exponent per forcing period
    double standardError{};          // of the block means
    double logDeterminant{};         // mean ln |det DP| per period: the sum of the exponents
    std::vector<double> blockMeans;
    std::vector<double> finalState;
    std::vector<double> strobe;      // row-major, strobeSamples x n (angles wrapped)
    std::size_t periods{};
};
[[nodiscard]] PeriodMapLyapunov periodMapLyapunov(const TaylorPeriodMap& map, std::vector<double> start,
                                                  const PeriodMapLyapunovOptions& options);

// P^count samples after `transient` periods (angles wrapped), row-major count x n.
[[nodiscard]] std::vector<double> periodMapOrbit(const TaylorPeriodMap& map, std::vector<double> start, std::size_t transient,
                                                 std::size_t count);

struct BandLevel {
    std::size_t level{};             // k: classes n mod 2^k
    std::size_t perClass{};          // points per class used
    double ratio{};                  // the smallest over paired classes of gap / own spacing
    bool separated{};
};
struct BandCountOptions {
    std::size_t maxLevel{8};
    std::size_t perClass{1 << 12};   // points per class at every level (the record needed grows as 2^k perClass)
    double margin{3.0};              // separated when gap > margin * spacing
    double quantile{0.99};           // the spacing: this quantile of the class's nearest-neighbour distances
};
struct BandCount {
    std::size_t bands{1};            // 2^k for the largest k with every level <= k separated
    std::vector<BandLevel> levels;
};
// Band count of the attractor through `start` (settled for `transient` periods); each level iterates its own record.
[[nodiscard]] BandCount periodMapBandCount(const TaylorPeriodMap& map, std::vector<double> start, std::size_t transient,
                                           const BandCountOptions& options);
// The same test on a given record (row-major count x dimension); levels without enough points per class are not tested.
[[nodiscard]] BandCount stroboscopicBandCount(const std::vector<double>& points, std::size_t dimension,
                                              const std::vector<std::size_t>& angles, const BandCountOptions& options);

// Bisection in a parameter for the merge of 2^k bands into 2^(k-1): `separated(parameter)` must be true at `inside` and false
// at `outside`. Returns the final bracket (geometric midpoints when both ends have one sign, else arithmetic).
[[nodiscard]] std::pair<double, double> bandMergeBracket(const std::function<bool(double)>& separated, double inside,
                                                         double outside, std::size_t steps);

struct PhaseSlips {
    std::size_t returns{}, slips{};
    double rate{};                   // slips per return; 1 - |lambda| = 2 rate for a two-state chain
    double balance{};                // fraction of label 1
    std::optional<std::size_t> firstSlip;
};
// labels: 0/1 band labels per return; a slip is a change of label xor (n mod 2) that persists for `persist` returns.
[[nodiscard]] PhaseSlips phaseSlips(const std::vector<int>& labels, std::size_t persist);
// The threshold on one component that best separates even from odd returns of a two-band record: {component, threshold, gap}.
struct BandThreshold { std::size_t component{}; double threshold{}, gap{}; };
[[nodiscard]] BandThreshold calibrateBandThreshold(const std::vector<double>& points, std::size_t dimension);

struct AlternatingDecay {
    double modulus{};                // |lambda| from the fit of ln((-1)^n C(n)) on n in [first, last]
    std::size_t first{}, last{};
    std::vector<double> correlation; // (-1)^n C(n), n = 0 .. maxLag
};
[[nodiscard]] AlternatingDecay alternatingCorrelationDecay(const std::vector<double>& values, std::size_t maxLag,
                                                           std::size_t firstLag = 10, double floor = 0.02);

}  // namespace dynsyslab::core
