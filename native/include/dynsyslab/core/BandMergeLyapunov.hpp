#pragma once
// Band merges of a driven planar oscillator past its cascade's accumulation point, located precisely, and the Lyapunov exponent
// at each merge (TaylorPeriodMap.hpp, HomoclinicTangency.hpp, PeriodMapStatistics.hpp). Numerical evidence.
//
// Merge k, of 2^k chaotic bands into 2^(k-1), is the crisis in which the bands touch the saddle Q of period q = 2^(k-1) that flip
// k left behind (Grebogi, Ott & Yorke 1983, Physica D 7:181). It is located as a homoclinic tangency of W^u(Q) and W^s(Q),
// which is the merge to O(b_k), b_k the Jacobian of the level map; the exact planar merge is the heteroclinic tangency of
// W^u(P_k) with W^s(Q) (heteroclinicTangency, HomoclinicTangency.hpp), below the reported precision here. For each level:
//   1. Q is found as the attracting period-q cycle at a parameter a_k - s (a_k - a_(k-1)) before flip k (settled from the
//      previous level's state, refined by Newton);
//   2. the merge is the tangency (homoclinicTangency), continued from there and started at the merge predicted from the flips
//      (predictMerges: Collet-Eckmann-Koch scaling with the second renormalization eigenvalue). W^u(Q) has tangencies with
//      W^s(Q) besides the first contact with the attractor, and which one the search finds depends on the orbit point used as
//      the base of the fundamental domain; the points are tried in turn and the tangency nearest the prediction is kept. The
//      ratio (a_inf - a_k) / (m_k - a_inf), which tends to delta / rho_inf = 5.32441 (Theorem T of
//      research/theory-compendium/PROOFS-2026-12-19.md), and rho_k = (m_k - a_inf) / (a_inf - a_(k+1)) -> 0.8769428 are
//      reported as cross-checks;
//   3. the largest Lyapunov exponent at the merge (periodMapLyapunov) gives 2^k Lambda_k, which tends to a universal constant
//      Lambda_* (research/koopman-renormalization; Huberman & Rudnick 1980, Phys. Rev. Lett. 45:154, for the scaling);
//   4. optionally, the band count just below and just above the merge (periodMapBandCount, a fixed count per class) checks it,
//      and the statistical detector alone can bracket the merge by bisection (the research method, kept for comparison).
// The tangency replaces the research detector (merge_refine.py), which tested the separation of 2^k index classes of one
// 2^17-point record against the median spacing: at depth 7 each class had 1024 points, narrow gaps went unresolved and the
// merges were placed early, so 2^k Lambda drifted low at deep levels.
#include <dynsyslab/core/HomoclinicTangency.hpp>
#include <dynsyslab/core/PeriodMapStatistics.hpp>

#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct BandMergeLevelOptions {
    std::size_t levels{3};                    // merges k = 1 .. levels (needs flips 1 .. levels, and at least four flips)
    std::vector<double> flips;                // a_1, a_2, ... (driver amplitudes)
    std::vector<double> start;                // a state on the cascade attractor at a_1 - s (a_2 - a_1)
    double before{0.3};                       // s: where the cycle of flip k is settled and refined
    std::size_t settle{4000};
    HomoclinicTangencyOptions tangency;       // segment (at level 1; divided by 2.5029^(k-1) at level k), samples, maxImages,
                                              // continuationSteps, tolerance (the rest is set here)
    bool lyapunov{true};
    PeriodMapLyapunovOptions lyapunovOptions;
    std::vector<std::vector<double>> lyapunovStarts;   // default: the settled state of the level
    bool bandCheck{false};
    double checkOffset{0.02};                 // band counts at a_inf + (1 -+ offset) (m_k - a_inf)
    BandCountOptions bandOptions;
    std::size_t saddlePoints{8};              // points of the saddle orbit tried as the base of the fundamental domain
    double acceptance{1e-5};                  // stop trying once a tangency is this close (relative) to the prediction
    bool statistical{false};                  // also bracket the merge with the band-count detector alone (initial bracket
                                              // a_inf + [0.8, 1.25] (a_inf - a_k) / 5.32441, from Theorem T)
    std::size_t bisectionSteps{14};
};
struct BandMergeLevel {
    std::size_t level{}, saddlePeriod{};
    double predicted{};                       // from the flips
    double theoremPrediction{};               // a_inf + (a_inf - a_k) / 5.32441 (Theorem T)
    double merge{}, refinement{};             // the tangency and its change from one more image
    std::size_t candidates{};                 // tangencies found from the saddle points tried
    double flipMergeRatio{};                  // (a_inf - a_k) / (m_k - a_inf): tends to 5.32441 (Theorem T)
    double rho{};                             // (m_k - a_inf) / (a_inf - a_(k+1)): tends to rho_inf = 0.8769428 (0 without flip k+1)
    std::vector<double> saddle;
    double unstable{}, stable{};
    std::string error;                        // when the tangency failed (the rest of the level is skipped)
    std::vector<double> lyapunov, standardError;   // per start
    double scaledLyapunov{};                  // 2^k times the mean exponent
    std::size_t bandsBelow{}, bandsAbove{};   // band check (0 when not run)
    double statisticalLow{}, statisticalHigh{};    // statistical bracket (0 when not run)
};
struct BandMergeLevels {
    double accumulation{};
    std::vector<BandMergeLevel> levels;
    std::vector<double> mergeRatios;          // (m_(k-1) - m_k) / (m_k - m_(k+1)) -> delta
};
// The map's amplitude is changed (and left at the last value used).
[[nodiscard]] BandMergeLevels bandMergeLevels(TaylorPeriodMap& map, const BandMergeLevelOptions& options);

}  // namespace dynsyslab::core
