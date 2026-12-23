#pragma once
// Computer-assisted proof that the period map P of the driven sine oscillator
//     x'' + beta x' + a sin x = kappa A cos(omega t + phase)      (the damped driven pendulum; x on the circle)
// is Morse-Smale for EVERY (beta, A) in a parameter box Pi, with the number and type of its periodic points, and, near a
// fold (saddle-node) curve, that the parameters of the box where P is not Morse-Smale form one analytic curve.
// The theory is research/pendulum-atlas/MORSE-SMALE.md (the certified Morse-Smale box theorem and the certified fold box
// theorem); docs/architecture/MORSE_SMALE_CERTIFICATE.md documents the tool.
//
// One box is proved by four checks, all with the validated period map of ValidatedOscillator.hpp over the whole box:
//  1. Absorbing annulus (analytic): with z = x' - w(t), w the response of w' = -beta w + kappa A cos(omega t + phase),
//     z' = -beta z - a sin x, so every orbit enters { |z| <= W } for W > a / beta and stays.
//  2. Sink blocks D_i (parallelograms in the eigenframe): P(D_i) inside int D_i and DP a contraction on D_i in the frame's
//     sup norm (one fixed point, attracting D_i).
//  3. Saddle blocks B_j: cone conditions (an expanded unstable cone, a backward-expanded stable cone; Newhouse 2004,
//     "Cone-fields, domination, and hyperbolicity", in Modern Dynamical Systems and Applications, Cambridge, 419-432) give
//     at most one point whose whole orbit stays in B_j, a hyperbolic saddle; the covering relation B_j => B_j (Zgliczynski
//     & Gidea 2004, J. Differential Equations 202:32; CoveringRelations.hpp) proves that it exists.
//  4. Global outer approximation (Dellnitz & Hohmann 1997, Numer. Math. 75:293; the Morse graph of Arai, Kalies, Kokubu,
//     Mischaikow, Oka & Pilarczyk 2009, SIAM J. Appl. Dyn. Syst. 8:757): a cover of the annulus minus the sink blocks by cells,
//     an edge c -> c' when the enclosure of P(c) over Pi meets c', pruned to cells with a successor and a predecessor and
//     refined by subdivision, until every cycle of the graph lies in the cells of one saddle block and no path joins two
//     saddle blocks or leaves one and returns. Then every orbit avoiding the sinks' blocks is a saddle (MORSE-SMALE.md).
// Fold blocks (center blocks) replace a sink and a saddle near a +1 curve: a backward-expanded strong stable cone, an
// order-preserving center direction, and an interval Newton reduction to the scalar g(xi) of Lyapunov-Schmidt with
// g'' != 0 and d g / d A != 0 on the block (OscillatorJets.hpp gives the second derivatives).
// Rigour rests on outward-rounded interval arithmetic and the sin/cos/exp accuracy assumption of numerics/Interval.hpp.
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <array>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct MorseSmaleSettings {
    double a{2.25}, kappa{2.25}, omega{1}, phase{};
    std::size_t stepsPerPeriod{48}, order{14};   // validated integrator for cell images and blocks
    int coarseTheta{32}, coarseOmega{4}, maxDepth{4};   // cells: (coarse * 2^depth) over the circle and the annulus height
    double sinkRadius{0.4}, saddleRadius{0.2}, foldRadius{0.1};   // largest block half-widths tried (frame coordinates)
    int windings{2};                              // census: fixed points with P(x) = x + 2 pi k, |k| <= windings
    double hyperbolicMargin{0.1};                 // census: a multiplier within this of 1 (or -1) asks for a fold block
    bool foldBlocks{true};                        // try a fold block when the census finds a nearly degenerate pair
    int slices{4};                                // time slices of the period for saddle blocks and the cell graph (1: none)
    double maxStepAngle{0.8};                     // adaptive steps per period: at most this many radians of x per step
    // Certify the half-period map G = S o phi_{T/2}, S(x, v) = (-x, -v), instead of P (valid for this drive, u(t + T/2) = -u(t)). Every
    // check of the certificate is then a statement about G: G-fixed points (census windings: G(x) = x + 2 pi k), blocks, cell graph.
    // Fold and pitchfork blocks are not built (their theory is for the multiplier +1 of P); no claim about P follows from a proved
    // G box here (docs/architecture/MORSE_SMALE_CERTIFICATE.md, "Half-period map").
    bool halfPeriod{false};
};

struct FixedPointGuess {
    std::array<double, 2> x{};
    int winding{};
    double mu1{}, mu2{};
    bool complex{};
    numerics::Mat2 frame{};
    double beta{}, amplitude{};   // the parameters the census was taken at
};

// Fixed points of P (with windings) at one parameter, by Newton's method from a grid on the absorbing annulus; double precision.
[[nodiscard]] std::vector<FixedPointGuess> periodOneCensus(const MorseSmaleSettings& s, double beta, double amplitude);

struct MorseSmaleBlock {
    std::string kind;                      // "sink", "saddle", "fold" or "pitchfork"
    std::array<double, 2> center{};        // c; the block is c + frame [-r0, r0] x [-r1, r1]
    numerics::Mat2 frame{1, 0, 0, 1};      // columns: unstable/center and stable directions (sinks: eigen or real Jordan frame)
    std::array<double, 2> radius{};
    int winding{};
    bool proved{};
    double contraction{};                  // sinks: sup norm of the frame Jacobian; saddles: the cone aspect used
    numerics::Interval unstable{}, stable{};   // enclosures of the multipliers (saddles: from the cones' rates)
    std::string note;
};

struct MorseSmaleBoxResult {
    numerics::Interval beta{}, amplitude{};
    bool proved{};                     // Morse-Smale for every parameter of the box (hyperbolic box)
    bool foldProved{};                 // fold box: Morse-Smale off one analytic curve in the box
    bool halfPeriod{};                 // the box was certified for G = S o phi_{T/2}, not P
    std::string failure;               // why not, when not
    std::vector<MorseSmaleBlock> blocks;
    int sinks{}, saddles{}, depth{-1};
    std::size_t cells{}, images{};
    double omegaLow{}, omegaHigh{}, seconds{};
};

[[nodiscard]] MorseSmaleBoxResult certifyMorseSmaleBox(const MorseSmaleSettings& s, numerics::Interval beta,
                                                       numerics::Interval amplitude);

namespace detail {
// The oscillator over the box, with the settings' integrator.
[[nodiscard]] DrivenSineOscillator morseSmaleOscillator(const MorseSmaleSettings& s, numerics::Interval beta,
                                                        numerics::Interval amplitude);
// Block proofs (MorseSmaleBlocks.cpp).
[[nodiscard]] MorseSmaleBlock proveSink(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius);
[[nodiscard]] MorseSmaleBlock proveSaddle(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius);
// Sink block centred on the validated fixed-point curve over the parameter box (MorseSmaleMovingSink.cpp): parametric
// Krawczyk box X for x*(p), contraction of M^-1 DP M in the sink's frame over X + M [-r, r]^2; radius is r - (X's frame radius).
[[nodiscard]] MorseSmaleBlock proveSinkMoving(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int slices);
[[nodiscard]] MorseSmaleBlock proveSinkSliced(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int slices);
[[nodiscard]] MorseSmaleBlock proveSaddleSliced(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int slices);
// Center block (MorseSmaleCenter.cpp) around 2 or 3 nearly degenerate fixed points; order 2 (fold) or 3 (pitchfork).
[[nodiscard]] MorseSmaleBlock proveCenter(const DrivenSineOscillator& osc, const MorseSmaleSettings& s,
                                          const std::vector<FixedPointGuess>& points, double radius, int order);
// The annulus band [lo, hi] in x' that absorbs every orbit for every parameter in the box.
[[nodiscard]] std::array<double, 2> absorbingBand(const MorseSmaleSettings& s, numerics::Interval beta, numerics::Interval amplitude);
// The same band at the start of time slice k of K (MorseSmaleSlices.cpp).
[[nodiscard]] std::array<double, 2> absorbingBandAt(const MorseSmaleSettings& s, numerics::Interval beta, numerics::Interval amplitude,
                                                   int k, int K);
// Whether a closed axis-aligned cell (lifted by 2 pi k in x, k = -1, 0, 1) lies inside the block's open interior (strict) or
// inside the closed block.
[[nodiscard]] bool cellInBlock(const MorseSmaleBlock& b, const numerics::IVec2& cell, bool strict);
// A validated enclosure of P(set) over the parameter box: the family form (amplitude as a Lohner coordinate), or the
// C^1 jet's image (OscillatorJets.hpp) when the family form is wider; the narrower of the two in area.
[[nodiscard]] LohnerSet periodImage(const DrivenSineOscillator& osc, const LohnerSet& set);
}  // namespace detail

}  // namespace dynsyslab::core
