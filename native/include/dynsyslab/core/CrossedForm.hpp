#pragma once
// Crossed-form (Conley-Moser cone) constants of a horseshoe proved by covering relations (CoveringRelations.hpp), for the Lean
// theorem DynLib.CrossedForm.full_shift (research/koopman-renormalization/lean/DynLib/CrossedForm.lean).
//
// In h-set coordinates (u, s) in [-1,1]^2 (u exit/unstable, s entry/stable), a relation N_a => N_b is the map
// f_c(u, s) = (u', s') with Jacobian [[A, B], [C, D]] = M_b^{-1} Df M_a. Where A has one sign on the part of N_a that f maps
// into N_b, u is determined by (u', s): the step is in crossed form (Moser 1973, Stable and Random Motions in Dynamical
// Systems, ch. III; Zgliczynski 2009, J. Differential Equations 246:1774, "Covering relations, cone conditions and the
// stable manifold theorem")
//     u = P(u', s),   s' = Q(u', s),
// with dP = (1/A, -B/A) and dQ = (C/A, D - BC/A). By the mean-value theorem along segments of [-1,1]^2 (whose preimage path
// stays in the covered part), P and Q are Lipschitz in the max metric with constants
//     lip_P = sup |1/A| + |B/A|,   lip_Q = sup |C/A| + |D - BC/A|,
// suprema over every piece of N_a whose image meets N_b. With lambda = max over the relations of (lip_P, lip_Q) < 1 these are
// the hypotheses hlam0, hlam1, hP and hQ of DynLib.CrossedForm.Crossed (X = Y = [-1,1], D = 2); the covering relation of
// degree +-1 (the exit edges on opposite sides) gives existence of u for every (u', s) and the cap condition gives
// |s'| <= 1, so p in N_a, f(p) in N_b holds exactly when the crossed equations hold: the hypothesis hF of full_shift.
// Every Jacobian is an interval enclosure (Lohner 1987 for the flow, ValidatedOscillator.hpp), so the constants are proved
// under the library's sin/cos/exp accuracy assumption (numerics/Interval.hpp).
#include <dynsyslab/core/CoveringRelations.hpp>

#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

// A validated map with its Jacobian: the image of a set and an enclosure of Df over it.
struct JacobianEnclosure { LohnerSet image; numerics::IMat2 jacobian{}; };
using ValidatedJacobianMap = std::function<JacobianEnclosure(const LohnerSet&)>;

[[nodiscard]] ValidatedJacobianMap henonJacobianMap(numerics::Interval a, numerics::Interval b, std::size_t iterate);
[[nodiscard]] ValidatedJacobianMap oscillatorJacobianMap(const DrivenSineOscillator& osc, std::size_t iterate);

struct CrossedFormOptions {
    std::size_t gridU{16};           // pieces along u (the expanding direction) of each source h-set
    std::size_t gridS{2};            // pieces along s
    std::size_t maxDepth{9};         // bisections of a piece whose bounds fail
    bool splitS{false};              // bisect s too (default: u only; the stable width barely matters and a
                                     // 2-D bisection costs twice as much per level)
    std::size_t maxPieces{40000};    // per source h-set
    // Fail fast (it only ever gives up earlier on a relation that would fail; a proved relation and all its numbers are unchanged):
    bool failFast{true};             // when a piece first throws or fails its bounds, enclose the finest piece at its centre
                                     // (one enclosure); if that fails the same way the relation is abandoned at once. A relation
                                     // that fails at a leaf is abandoned at once too, and a source with no live relation stops.
    bool worstFirst{true};           // process the sources by a one-enclosure float score, worst first
    bool stopOnFailure{false};       // after the first source with a failed relation, the rest are "not attempted"
};

struct CrossedEdge {
    std::size_t from{}, to{}; int winding{};
    double lipP{}, lipQ{};           // upper bounds
    int signA{};                     // +1 or -1 when A keeps one sign, 0 otherwise
    double minAbsA{};                // lower bound of |A|
    std::size_t pieces{};            // pieces whose image meets the target
    bool proved{};
    std::string failure;
};

struct CrossedFormCertificate {
    bool proved{};                   // a full shift on at least 2 symbols with lambda < 1 on its relations
    bool allEdges{};                 // every given relation proved in crossed form
    double lambda{};                 // max of (lip_P, lip_Q) over the relations of the full shift
    std::vector<CrossedEdge> edges;
    std::vector<int> transition;     // proved crossed edges, n x n row-major (the symbols of full_shift with this graph)
    SpectralBounds spectral;         // of `transition`
    std::vector<std::size_t> fullShift;   // largest alphabet with one proved crossed relation for every ordered pair
    std::size_t enclosures{};        // of the piece loop (the probes of failFast and worstFirst are counted in `probes`)
    std::size_t probes{};
    bool budgetExhausted{};          // a ProgressSink budget (core/Progress.hpp) stopped the run: the rest is unproved
    std::size_t notAttempted{};      // relations skipped by stopOnFailure or the budget
};

// A relation whose bounds fail at the finest piece is dropped. full_shift needs a crossed form for every ordered pair of
// symbols, so the certificate also picks the largest set of h-sets with exactly one proved relation for every ordered pair,
// self-relations included: `fullShift`, the alphabet sigma of DynLib.CrossedForm.full_shift, and h_top >= log |sigma| per
// application of the base map.
// The constants for the given relations (from, to, winding) among the h-sets (component 0 an angle when anglePeriod > 0).
[[nodiscard]] CrossedFormCertificate certifyCrossedForm(const ValidatedJacobianMap& f, const std::vector<HSet>& sets,
                                                        const std::vector<HorseshoeEdge>& edges, double anglePeriod,
                                                        const CrossedFormOptions& options = {});

}  // namespace dynsyslab::core
