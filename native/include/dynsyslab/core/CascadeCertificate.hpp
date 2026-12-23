#pragma once
// Certificate of an infinite period-doubling cascade for a given one-parameter family of driven, damped oscillators.
//
// Theorem (docs/reports/koopman-renormalization-2026-12/INFINITE_CASCADE.md). Let P_g, g in [a, b], be the period map; it is a
// diffeomorphism with 0 < det DP < 1. Let D be a rectangle such that
//   (1) isolation: for every g in [a, b] no periodic orbit in D, and no limit of periodic orbits, touches the edge of D;
//   (2) start: at g = a the only periodic orbit in D is one attracting fixed point;
//   (3) end: at g = b no attracting periodic orbit in D has period 1, 2, 4, 8, ...
// Then for every m there is a g_m in (a, b) at which an orbit of least period 2^m in D has a multiplier equal to -1.
// The proof follows the oriented path of orbits of generic families (Mallet-Paret & Yorke 1982, J. Differential Equations
// 43:419; Yorke & Alligood 1983, Bull. AMS 9:319; Sander & Yorke 2011, Ergodic Theory Dynam. Systems 31:1249) and passes to the
// limit; no genericity is assumed of the family itself, and no renormalization is used.
//
// Horseshoe route. Orbits of least period q 2^m, q odd, with a multiplier -1 exist for every m when (1) holds and
//   (2') at one end of [a, b] no periodic orbit lies in D, and
//   (3') at the other end all of them are saddles, and one of period q has a multiplier larger than 1.
// The path is then followed from that saddle: it cannot come back as an attractor and cannot reach the empty end. So the
// creation of a horseshoe in an isolated set forces an infinite cascade. D can be small (patches around a periodic window, from
// before its saddle-node to past its crisis), so this route is cheap and works at other dampings; osc.beta may be an interval.
//
// The three conditions are checked with interval arithmetic on a grid of boxes of D: a directed graph that contains every
// transition of the map (Dellnitz & Junge 2002; Kalies, Mischaikow & VanderVorst 2005, Found. Comput. Math. 5:409), whose
// strongly connected components contain every periodic orbit and every limit of periodic orbits (the chain-recurrent set), not
// every invariant set; the theorem uses only periodic orbits. A component is
//   - "saddles" when a field of cones, one per box, is mapped strictly into itself and stretched along every cycle of the graph
//     (Alekseev's cone criterion), so that each of its periodic orbits is a saddle;
//   - "attracting_orbit" when the map contracts on its convex hull and an interval Newton step (Krawczyk) gives a fixed point;
//   - otherwise "undecided". Its cyclic period d still divides the period of every periodic orbit in it.
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct InvariantGraphOptions {
    std::size_t initialGrid{64};     // cells per side
    std::size_t refinements{3};      // times the grid is halved, keeping only boxes on cycles
    unsigned threads{2};
    std::size_t derivativeSplit{1};  // the kept boxes are cut this many times per side to bound DP, which tightens the bound
    // DP on the kept boxes by its own mean-value form, DP(c) + D^2P(X)(X - c) (secondOrderDerivative); replaces the split for the
    // pendulum's force (sine, no bias), and the split is used otherwise.
    bool secondOrderDerivative{false};
    // When given, D is the union of these rectangles (small boxes around the points of one periodic orbit), each with its own grid.
    // An orbit near the edge of any of them counts as near the edge of D.
    std::vector<numerics::IVec2> patches{};
    bool angular{false};   // x is an angle: an image is compared with D modulo 2 pi, so rotating orbits count as periodic
};

struct InvariantComponent {
    std::size_t boxes{}, edges{};
    numerics::IVec2 hull{};
    int cyclicPeriod{1};
    std::string kind{"undecided"};
    double expansion{};              // saddles: proved expansion per period; attracting orbit: proved contraction factor
    // No attracting orbit of period 2^j lies in it.
    [[nodiscard]] bool excludesPowerOfTwoSinks() const;
};

struct InvariantSetReport {
    std::size_t grid{}, keptBoxes{};
    std::vector<InvariantComponent> components;
};

struct IsolationTile {
    double lo{}, hi{};
    std::size_t grid{}, keptBoxes{}, margin{};   // margin: boxes between the invariant part and the edge of D
    bool proved{};
    std::size_t enclosures{};   // integrations of the period map done for this tile (a failed attempt counts with its first half)
    double seconds{};
};

struct IsolationOptions {
    std::size_t maxDepth{7};          // a tile that fails is halved at most this many times
    // Consecutive tiles that share one family enclosure per box (the amplitude as a coordinate); 0 encloses every box per tile.
    std::size_t tilesPerEnclosure{8};
    // For each cell the batch is bisected until the error term of the family enclosure is below this many cell widths.
    double familyTolerance{1.0};
    bool seedHalves{true};            // the halves of a failing tile start from its boxes on cycles, not from the coarse grid
    std::function<bool(std::size_t tile)> skip;   // tiles decided earlier (resume)
    std::function<void(std::size_t tile, const std::vector<IsolationTile>& pieces)> finished;   // called as each tile is decided
};

// DP over the box X by the mean-value form of DP itself: for x in X, DP(x) = DP(c) + D^2P(xi)(x - c) with xi on the segment from
// the centre c (X is convex), so DP(X) is in DP(c) + D^2P(X)(X - c). DP(c) and D^2P(X) come from the second-order variational
// jets carried in Lohner's QR form (OscillatorJets.hpp; the C^1- and C^r-Lohner algorithms of Zgliczynski 2002, Found. Comput.
// Math. 2:429, and Wilczak & Zgliczynski 2011, Schedae Informaticae 20:9). The wrapping of the first-order enclosure, which
// evaluates every step's Jacobian over the axis-aligned hull of the set, then enters only multiplied by the box radius. The
// result is intersected with `first`, an enclosure of DP over X, so it is never wider. Pendulum force (sine, no bias) only.
[[nodiscard]] numerics::IMat2 secondOrderDerivative(const DrivenSineOscillator& osc, const numerics::IVec2& box, const numerics::IMat2& first);
// The components of every invariant set of the period map in `domain`, for every amplitude in osc.amplitude.
[[nodiscard]] InvariantSetReport classifyInvariantSet(const DrivenSineOscillator& osc, const numerics::IVec2& domain,
                                                      const InvariantGraphOptions& options);
// An orbit of least period `period` (odd) in D with a multiplier larger than 1, by Newton's method from seeds in the first patch
// (or the domain) and a Krawczyk step for P^period; true when one is proved to exist. det(I - DP^period) < 0 gives the multiplier.
[[nodiscard]] bool certifyRegularSaddle(const DrivenSineOscillator& osc, const numerics::IVec2& domain,
                                        const InvariantGraphOptions& options, std::size_t period, std::size_t seedsPerSide = 12);
// Condition (1) over one amplitude interval, split in halves up to maxDepth times where it is not proved at once. The reference
// method: every box is enclosed per tile, and every tile and half is built from the coarse grid.
[[nodiscard]] std::vector<IsolationTile> certifyIsolation(const DrivenSineOscillator& osc, const numerics::IVec2& domain,
                                                          double lo, double hi, const InvariantGraphOptions& options,
                                                          std::size_t maxDepth = 7);
// Condition (1) over [lo, hi] cut into `tiles` equal tiles, each split in halves where needed (CascadeIsolation.cpp). Each box is
// enclosed once per batch of tiles with the amplitude as a coordinate, P(X, A) in P(X, c) + [dP/dA](A - c), and the halves of a
// failing tile start from its boxes on cycles. Same statement as certifyIsolation, tile by tile.
[[nodiscard]] std::vector<IsolationTile> certifyIsolationTiles(const DrivenSineOscillator& osc, const numerics::IVec2& domain,
                                                               double lo, double hi, std::size_t tiles,
                                                               const InvariantGraphOptions& options, const IsolationOptions& isolation);

}  // namespace dynsyslab::core
