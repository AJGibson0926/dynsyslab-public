#pragma once
// Time-sliced outer cell-graph cover of the half-period map Q = S phi_{0 -> T/2} of the driven pendulum
//     x'' + beta x' + a sin x = kappa A cos(omega t + phase),     S = -I   (Swift and Wiesenfeld 1984, Phys. Rev. Lett. 52:705),
// for conditions (W1) and (W2) of the Palis programme (docs/architecture/OUTER_COVER.md, "The sliced cover"). It replaces the
// one-cell-per-step front end of HalfPeriodCover.hpp, whose images over a whole half period wrap by factors of 10 to 200:
//  (a) the half period is cut into K slices and the graph is layered, as in the Morse-Smale certificate (Dellnitz and Hohmann
//      1997, Numer. Math. 75:293; Arai et al. 2009, SIAM J. Appl. Dyn. Syst. 8:757). Layer k holds the cells at the start of slice
//      k inside the absorbing band of that time, and a slice's image of a cell is a Lohner set (Lohner 1987; Zgliczynski 2002,
//      Found. Comput. Math. 2:429), whose own frame rejects the cells it only touches by its bounding box;
//  (b) the cone field is not one constant cone: layer k has the cone |v_eta| <= kappa |v_xi| in the frame M_k pushed along the orbit
//      of the saddle (the fixed point of Q), so each slice's frame Jacobian M_(k+1)^-1 D phi_k M_k has its unstable cone invariant
//      (Newhouse 2004, Cone-fields, domination, and hyperbolicity). The weight of an edge is the inverse of the certified
//      expansion of |v_xi|;
//  (c) the sink blocks (Q(D) in int D with a contraction in the frame; sliced sink block of MorseSmaleSlices.cpp) are removed from the
//      cover: a cell inside one is dropped, and an image inside one has no successor. Their cells are not in the traced set,
//      and need no expansion rate.
// The cover is refined by subdivision of the cells that survive pruning, as in the Morse-Smale graph. Perron bounds per strongly
// connected component are certified by Collatz-Wielandt (OuterCover.hpp). A layered graph with K layers has per-Q radius
// rho^K for each weight (the radius of a block-cyclic matrix to the power K is that of the product of its blocks).
//
// The stable trace is the cover of Q^-1, conjugated by T(x, v) = (-x, v) to S phi_rev, the half-period map of the time-reversed
// oscillator (beta -> -beta, phase -> pi - phase), so one code covers both. Condition (W2) needs rho_1 < 1 and Lambda^2 rho_2 < 1
// for some Lambda in (1, 4): Lambda is the free threshold of Lemma C4-Bd of research/palis/PALIS-PROGRAMME.md, not a derivative
// bound, so (W2) holds exactly when rho_1 < 1 and rho_2 < 1 (it then picks Lambda).
#include <dynsyslab/numerics/Interval.hpp>

#include <array>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct SlicedCoverSettings {
    double a{2.25}, kappa{2.25}, omega{1}, phase{};
    numerics::Interval beta{}, amplitude{};     // the parameter box; one cover for every parameter in it
    std::size_t stepsPerPeriod{48}, order{14};  // raised by the adaptive rule of the Morse-Smale oscillator when the band is fast
    int slices{4};                              // K: slices of the half period (each image is propagated slice by slice as a Lohner set)
    int layers{1};                              // L: graph layers, dividing K; cells are snapped to the grid every K/L slices (L = K: the layered graph of
                                                // the Morse-Smale proof; L = 1: only at the end of the half period, the least over-count)
    int coarseTheta{32}, coarseOmega{4};        // cells per layer at depth 0
    int maxDepth{4};                            // subdivisions: (coarse << depth) cells per layer
    double gridShift{0.377};                    // the angle grid is shifted by this fraction of a coarse cell, off the seam theta = pi
    int iterate{1};                             // m: cover Q^m (cells snapped only after m half periods; needs layers = 1); results are per half period
    bool backward{false};                       // cover Q^-1 (the stable trace)
    bool excludeSinks{true};
    double sinkRadius{0.4};
    double targetDimension{0.25};               // refinement stops at the first depth that is certified with d, rho_1 < 1, rho_2 < 1 within this
    int maxCellsPerLayer{4000000};              // refinement stops when the alive children exceed this
    // Cross-mask (docs/architecture/OUTER_COVER.md, "Masking one cover by the other"): the traced set K is a compact invariant set of Q
    // and of Q^-1. If `keep` holds boxes {theta_lo, theta_hi, omega_lo, omega_hi} (half-open, angle modulo 2 pi) of layer 0 that
    // contain K, then a layer-0 cell that meets none of them contains no point of K and is dropped before the graph is built.
    // Typical use: the alive layer-0 cells (`SlicedCoverReport::aliveBoxes`) of the forward cover, handed to the backward cover with
    // `keepMirrored` (the backward cover lives in the coordinates T(x, v) = (-x, v)). Sound because K is in the alive cells of each.
    std::vector<std::array<double, 4>> keep;
    bool keepMirrored{false};
};

struct SlicedComponent {
    int nodes{}, cellsLayer0{};          // layered nodes, and those in layer 0
    double rhoCount{}, rho1{}, rho2{};   // certified radii of A_0 (of Q^m), and of A_1, A_2 per half period (the m-th roots)
    double lambda{};                     // certified log of the expansion of |v_xi| per half period (0: cone test failed)
    double dimension{};                  // d <= log rhoCount / (m lambda) (0 when rhoCount <= 1)
    double coneAspect{};
    double thetaLo{}, thetaHi{}, omegaLo{}, omegaHi{};   // hull of its layer-0 cells (theta is not wrapped)
    bool certified{};                    // every node passed the cone test (or rhoCount <= 1, which needs no rate)
};

struct SlicedCoverReport {
    int depth{-1}, slices{};
    bool budgetExhausted{};   // a ProgressSink budget stopped the run (core/Progress.hpp): not certified
    std::size_t images{}, alive{}, jacobians{}, divergedImages{};   // divergedImages: of the last depth (each is an over-count: all cells successors)
    std::vector<SlicedComponent> components;
    std::vector<std::array<double, 4>> aliveBoxes;   // layer-0 cells alive at the last depth: {theta_lo, theta_hi, omega_lo, omega_hi}; they contain K
    int sinkBlocks{};                    // proved and used
    bool sinkProved{false};
    bool certified{};                    // every nontrivial component certified, no diverged enclosure
    double dimension{}, rho1{}, rho2{};  // the largest over the components
    double seconds{};
    std::string note;
    std::vector<std::string> log;        // one line per depth
};
[[nodiscard]] SlicedCoverReport slicedCover(const SlicedCoverSettings& settings);

// (W1) d_u + d_s < 1 and (W2) rho_1 < 1, Lambda^2 rho_2 < 1 for Lambda = min(2, rho_2^(-1/4)) in (1, 4) (any Lambda > 1 works
// when rho_2 < 1).
struct SlicedVerdict {
    double dUnstable{}, dStable{}, sum{}, margin{};
    bool w1Certified{};
    double rho1{}, rho2{}, Lambda{}, lambdaSquaredRho2{};
    bool w2Certified{};
};
[[nodiscard]] SlicedVerdict slicedVerdict(const SlicedCoverReport& forward, const SlicedCoverReport& backward);

}  // namespace dynsyslab::core
