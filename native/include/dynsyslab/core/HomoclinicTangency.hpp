#pragma once
// Band merges and crises of a one-parameter family of planar diffeomorphisms F_a, located as tangencies of invariant manifolds.
//
// When 2^k chaotic bands merge into 2^(k-1), the attractor touches the saddle Q = Q_(k-1) of period 2^(k-1) left behind by
// flip k (Grebogi, Ott & Yorke 1983, Physica D 7:181). For a map of the interval this is the Misiurewicz condition
// f^(3q)(c) = p solved by mapCascade (MapCascade.hpp); here the map is a genuine diffeomorphism: the stroboscopic map of a
// driven oscillator, its half-period map (whose first merge is the crisis in which mirror-image attractors fuse), or the
// Henon map. In the plane the exact merge is the first contact of the 2^k-band attractor, the closure of W^u(P_k) with
// P_k the saddle of period 2^k, with W^s(Q): generically a quadratic HETEROCLINIC tangency of W^u(P_k) with W^s(Q). It is the
// parameter a** of the level map F^(2^k), whose boundary saddle is a point of Q and interior saddle a point of P_k (Takahasi
// 2012, Comm. Math. Phys. 312:37, introduction and Figure 2: a sentence there, not a theorem). Homoclinic tangencies of Q
// accumulate on it from the merged side; the first-generation one (Takahasi's a*) lies within O(b_k) of the merge, b_k the
// Jacobian of the level map, and both tend to the one-dimensional Misiurewicz parameter as b_k -> 0. "Merges are homoclinic
// tangencies" is therefore exact only in one dimension (research/theory-compendium/REFEREE-CLOSURE2.md, Part C).
//
// homoclinicTangency locates a homoclinic tangency of Q, so a merge to O(b_k); heteroclinicTangency locates the tangency of
// W^u(P) with W^s(Q), the exact merge. Several folds can meet W^s(Q) near the merge (on the Henon map the next one lies
// 0.7957 b_1 inside): `contacts` folds are followed and the tangency met first coming from the unmerged side is kept.
// Let v, l be the right and left eigenvectors at a saddle for the unstable multiplier, l.v = 1. The image
//     u_n(s) = l_Q . (F^(Ln)(P + s v_P) - Q),      s in [s0, m^2 s0],
// sweeps one fundamental domain of W^u(P) (P = Q in the homoclinic case; L the least common multiple of the two periods,
// m the unstable multiplier of DF^L at P). A fold is a zero of du_n/ds and W^s(Q) is u = 0 to first order in the distance
// along W^s, which contracts by the stable multiplier per image, so h(a) = u_n(s*(a)) / mu^n (mu the unstable multiplier of
// DF^L at Q) vanishes at the tangency as n grows; the parameter is refined for successive n and their difference is reported.
// Scanning for the gap between sampled bands instead is biased, because the attractor's edge is visited rarely (the bias was
// up to 1e-3 of the ratio rho).
//
// Beyond the crisis the mean time between switches scales as epsilon^-chi. With x = ln|mu| / |ln|nu|| for the mediating
// saddle Q, nu its stable multiplier, Grebogi, Ott, Romeiras & Yorke (1987, Phys. Rev. A 36:5365) give chi = 1/2 + x for a
// heteroclinic tangency crisis, the case of an exact planar merge, and 1 / (2 (1 - x)) for a homoclinic one; both are
// reported. Both tend to 1/2 as x -> 0, and x_k -> 0 like 2^-k along the cascade. The two formulas are as recorded here
// before; they were not re-checked against the 1987 paper, of which no free copy could be fetched. The measurements at
// small x in docs/reports/koopman-renormalization-2026-12/REPORT.md, section 5, lie nearer the homoclinic value, so which
// formula the merges obey is open. Numerical evidence only: no enclosures.
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Replaces state (x, y) by F_a(x, y) and fills the row-major Jacobian (4 entries) when it is not null.
using PlanarFamily = std::function<void(double parameter, double* state, double* jacobian)>;

struct HomoclinicTangencyOptions {
    std::size_t period{1};             // q: the period of the saddle Q
    double saddleParameter{};          // a parameter where `saddleGuess` is close to Q; Q is continued from here to the start
    std::vector<double> saddleGuess;   // two components
    double start{}, second{};          // two parameters near the tangency (a predicted merge and a small step from it)
    double segment{0.02};              // s0, the distance from Q at which the fundamental domain starts
    std::size_t samples{400};          // points of the fundamental domain in the search for folds
    std::size_t maxImages{24};         // largest n tried
    std::size_t continuationSteps{30};
    std::vector<std::size_t> angles;   // components taken modulo 2 pi relative to Q
    double tolerance{1e-13};           // on the parameter, relative
    std::size_t contacts{1};           // candidate folds followed; the tangency met first coming from start, away from second, is kept
};

struct HomoclinicTangency {
    double parameter{};                // the tangency, from the largest n used
    double refinement{};               // its change when n was increased by one: the truncation error of W^s(Q) = {u = 0}
    std::vector<double> saddle;        // Q at the tangency
    double unstable{}, stable{};       // multipliers of DF^q at Q
    double fold{};                     // s*, the position of the tangent fold on the fundamental domain
    std::size_t images{};              // n
    double residual{};                 // |h| at the solution
    double homoclinicExponent{}, heteroclinicExponent{};
    std::vector<double> contacts;      // the tangency of each candidate fold that converged, in the order searched
};

// Throws std::runtime_error when Q is lost, is not a saddle, or no fold comes near W^s(Q).
[[nodiscard]] HomoclinicTangency homoclinicTangency(const PlanarFamily& family, const HomoclinicTangencyOptions& options);

// W^u(P) against W^s(Q): `target` describes Q exactly as for homoclinicTangency (period, guess, parameters, search settings);
// P, of period `sourcePeriod`, is continued from `sourceGuess` at `sourceParameter` (default target.saddleParameter).
// Images are of F^L, L = lcm of the two periods. For band merge k: Q of period 2^(k-1), P of period 2^k, L = 2^k.
// Throws as homoclinicTangency does, also when P is lost or is not a saddle.
struct HeteroclinicTangencyOptions {
    HomoclinicTangencyOptions target;
    std::size_t sourcePeriod{0};
    std::vector<double> sourceGuess;   // two components, at sourceParameter
    double sourceParameter{std::numeric_limits<double>::quiet_NaN()};   // default (NaN): target.saddleParameter
    std::size_t targetPoint{static_cast<std::size_t>(-1)};   // index along Q's orbit from its continued guess; default: nearest P
};
struct HeteroclinicTangency {
    HomoclinicTangency tangency;       // the parameter, refinement and fold; saddle and multipliers are Q's (of DF^period)
    std::vector<double> source;        // P at the tangency
    std::size_t sourcePeriod{}, targetPoint{}, step{};
    double sourceUnstable{}, sourceStable{};   // multipliers of DF^sourcePeriod at P
};
[[nodiscard]] HeteroclinicTangency heteroclinicTangency(const PlanarFamily& family, const HeteroclinicTangencyOptions& options);

// Merges predicted from period-doubling parameters alone. With D_k = a_inf - a_k = C delta^-k (1 + A delta^-k + B lambda^k),
// lambda = -0.1236527 the second eigenvalue of the renormalization fixed point, the merges satisfy the same law with
//     C' = C r,  A' = A r,  B' = 2.951007 B,   r = -rho / delta,  rho = 0.8769427859
// (m_k - a_inf replaces -D_k). The ratios of C and A follow from rho; the ratio of B was measured in seven families of
// unimodal maps, where it agrees to eight digits. The last four flips given determine a_inf, C, A and B.
// Flips known to double precision are best given up to level 6 or 7: beyond that, rounding swamps the A and B terms.
struct MergePrediction {
    double accumulation{};
    double scale{}, curvature{}, irrelevant{};   // C, A, B
    std::vector<double> merges;                  // m_k for k = 1 .. count
};
[[nodiscard]] MergePrediction predictMerges(const std::vector<double>& flips, std::size_t count);

}  // namespace dynsyslab::core
