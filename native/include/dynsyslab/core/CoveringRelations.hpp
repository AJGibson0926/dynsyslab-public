#pragma once
// Covering relations of h-sets in the plane, checked with interval enclosures of a map (Zgliczynski & Gidea 2004, "Covering
// relations for multidimensional dynamical systems", J. Differential Equations 202:32-58), and the topological horseshoes
// and entropy bounds they prove (Galias & Zgliczynski 2001, "Abundance of homoclinic and heteroclinic orbits and rigorous
// bounds for the topological entropy for the Henon map", Nonlinearity 14:909-932).
//
// h-set. N = c + M [-1,1]^2 with M = frame (row-major 2x2, invertible): column 0 is the exit (unstable) direction u, column 1
// the entry (stable) direction s. Exit set N^- = {|u| = 1} (the left edge L: u = -1, the right edge R: u = +1); entry set
// N^+ = {|s| = 1} (bottom B: s = -1, top T: s = +1). u(N) = s(N) = 1.
//
// Test. f: N1 -> R^2 is continuous and injective on N1 (a homeomorphism onto its image: a period map of an ODE, a Henon map).
// In the coordinates of N2, f_c = M2^{-1} (f(c1 + M1 .) - c2), assume
//   (1) f_c(L) lies in {u < -1} and f_c(R) in {u > 1} (degree +1), or the reverse (degree -1);
//   (2) f_c(bd N1) misses the caps C = {|u| <= 1, |s| >= 1}.
// Then N1 =f=> N2 is a covering relation in the sense of Zgliczynski-Gidea, of degree +1 or -1. Proof sketch (docs/architecture/
// COVERING_RELATIONS.md): f(N1) is the closed region bounded by the Jordan curve f(bd N1); each component of C is connected,
// unbounded and misses that curve, so it misses f(N1). Hence (2) holds on all of N1, and the homotopy that first scales the
// s-coordinate of f_c to 0, then collapses the domain onto s = 0, then deforms u -> f_u(u, 0) linearly to the map u -> 2 deg u,
// never meets N2^+ and keeps N1^- outside N2.
// Only the four edges are enclosed. Each edge is cut into pieces; each piece is a thin Lohner set mapped by the validated map;
// a piece that is undecided for some target is bisected, down to a minimum size.
//
// Consequences (ZG 2004; GZ 2001; docs): for a graph of covering relations among pairwise disjoint h-sets, every admissible
// sequence is realized by an orbit and every periodic one by a periodic orbit; the coding of the orbits that stay in the
// h-sets is a semiconjugacy onto the subshift of finite type of the graph's transition matrix A (edges counted with their
// windings), so h_top(f) >= log rho(A). For f = P^k, h_top(P) >= log rho(A) / k.
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <array>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct HSet {
    std::array<double, 2> center{};
    numerics::Mat2 frame{1, 0, 0, 1};   // row-major; column 0 = u (exit), column 1 = s (entry), half-lengths included
};

// A validated map of sets: returns a Lohner set containing f(x) for every x in the input set and every parameter the map
// carries. It may throw std::runtime_error when it cannot enclose (the piece is then bisected).
using ValidatedSetMap = std::function<LohnerSet(const LohnerSet&)>;

struct CoveringOptions {
    std::size_t initialPieces{4};      // per edge
    std::size_t maxPieces{20000};      // enclosures per source h-set (all edges, all bisections)
    double minPieceFraction{1e-6};     // smallest piece, relative to the edge's parameter range [-1, 1]
};

struct CoveringOutcome {
    bool proved{};
    int degree{};          // +1 or -1 when proved
    std::string reason;    // why not proved
};

struct SourceCoverings {
    std::vector<CoveringOutcome> outcomes;   // one per target
    std::size_t enclosures{};                // pieces mapped
    std::size_t smallestPieceLevel{};        // deepest bisection used
    bool budgetExhausted{};                  // a ProgressSink budget (core/Progress.hpp) stopped the run: unfinished targets are unproved
};

// Checks source =f=> targets[t] + (angleShifts[t], 0) for every target at once (each edge piece is mapped once). The shift is
// an interval so that a deck transformation 2 pi w is enclosed exactly; angleShifts may be empty (no shifts).
[[nodiscard]] SourceCoverings checkCoverings(const ValidatedSetMap& f, const HSet& source, const std::vector<HSet>& targets,
                                             const std::vector<numerics::Interval>& angleShifts = {},
                                             const CoveringOptions& options = {});

// Enclosure of M^{-1}(x - c - (shift, 0)) over the points x of a Lohner set: the set in the coordinates of a (shifted) h-set.
[[nodiscard]] numerics::IVec2 targetCoordinates(const HSet& target, const LohnerSet& set,
                                                numerics::Interval shift = numerics::Interval(0));

// The h-sets are pairwise disjoint, also after translations by multiples of anglePeriod in component 0 (0: no angle), and
// each is narrower than anglePeriod in that component (so it embeds in the cylinder). Separating-axis test in intervals.
[[nodiscard]] bool hsetsDisjoint(const std::vector<HSet>& sets, double anglePeriod);

// Rigorous bounds on the spectral radius of a nonnegative integer matrix (row-major, n x n): the Collatz-Wielandt bounds
// min_i (Av)_i / v_i <= rho(A) <= max_i (Av)_i / v_i over the support of a numerical Perron vector v, rounded outward.
// The lower bound holds for any v >= 0, v != 0 (lower is 0 when A is nilpotent on every attempt).
struct SpectralBounds { double lower{}, upper{}; };
[[nodiscard]] SpectralBounds spectralRadiusBounds(const std::vector<int>& matrix, std::size_t n);

// Validated maps.
// The Henon map H(x, y) = (1 + y - a x^2, b x) (Henon 1976), with a and b intervals, applied `iterate` times.
[[nodiscard]] ValidatedSetMap henonSetMap(numerics::Interval a, numerics::Interval b, std::size_t iterate = 1);
// The period map P of the driven sine oscillator (ValidatedOscillator.hpp), applied `iterate` times, for every amplitude and
// damping in osc's intervals. The angle is not reduced (the lift to R^2).
[[nodiscard]] ValidatedSetMap oscillatorSetMap(const DrivenSineOscillator& osc, std::size_t iterate);

// A graph of covering relations among h-sets, proved.
struct HorseshoeEdge { std::size_t from{}, to{}; int winding{}; int degree{}; };
struct HorseshoeCertificate {
    bool disjoint{};                          // h-sets pairwise disjoint (mod anglePeriod) and embedded
    std::vector<HorseshoeEdge> edges;         // proved relations
    std::vector<int> transition;              // n x n, row-major: number of proved edges i -> j (over windings)
    SpectralBounds spectral;                  // of `transition`
    double entropyLowerBound{};               // log(spectral.lower) / mapIterate when disjoint, else 0
    std::size_t enclosures{};
    bool budgetExhausted{};                   // a ProgressSink budget stopped the run (core/Progress.hpp): the rest is unproved
    std::vector<std::string> failures;        // one line per relation tried and not proved
};

struct HorseshoeRequest {
    std::vector<HSet> sets;
    struct Candidate { std::size_t from{}, to{}; int winding{}; };
    std::vector<Candidate> candidates;        // relations to try; empty: every pair with winding 0
    double anglePeriod{};                     // 2 pi for an angle in component 0, else 0
    double mapIterate{1};                     // how many applications of the base map f is (entropy per application)
    CoveringOptions options;
};
[[nodiscard]] HorseshoeCertificate certifyHorseshoe(const ValidatedSetMap& f, const HorseshoeRequest& request);

}  // namespace dynsyslab::core
