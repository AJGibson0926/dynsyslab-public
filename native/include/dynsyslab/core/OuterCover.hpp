#pragma once
// Certified outer cell-graph cover of a hyperbolic invariant set, with certified weighted Perron bounds.
//
// This is the cover that conditions (W1) and (W2) of the Palis programme need (docs/architecture/OUTER_COVER.md): a finite
// directed graph whose nodes are cells of a grid and whose edges are the cells that an enclosed image of each cell meets
// (Dellnitz and Hohmann 1997, Numer. Math. 75:293, subdivision algorithm; Arai, Kalies, Kokubu, Mischaikow, Oka and Pilarczyk
// 2009, SIAM J. Appl. Dyn. Syst. 8:757, outer approximations and Morse graphs). Each edge carries an upper bound on the
// contraction of its inverse branch. Nonnegative-matrix bounds are certified by the Collatz-Wielandt inequality (Collatz 1942,
// Math. Z. 48:221; Wielandt 1950, Math. Z. 52:642): any v > 0 with A v <= rho v gives rho(A) <= rho, checked in outward
// interval arithmetic (Moore, Kearfott and Cloud 2009), so the power iteration that finds v needs no proof. Box counting from
// the graph follows Falconer (2014, Fractal Geometry, ch. 3) and Bowen (1975, Equilibrium States, ch. 3, Markov covers).
// The strongly connected components are Tarjan's (1972, SIAM J. Comput. 1:146).
#include <dynsyslab/numerics/Interval.hpp>

#include <functional>
#include <vector>

namespace dynsyslab::core {

// ---------------------------------------------------------------- graph and components

// One edge of the cover: the target cell and an upper bound on the contraction of the inverse branch that it represents
// (the factor by which the branch from the source cell onto its image shrinks distances along the unstable leaves, inverted).
struct CoverEdge { int to{}; double contraction{1.0}; };

struct OuterCover {
    std::vector<std::vector<CoverEdge>> out;   // edges; parallel edges are distinct branches and are kept
    [[nodiscard]] int size() const { return int(out.size()); }
};

// Tarjan's strongly connected components (iterative); returns the component of each node and the count.
[[nodiscard]] std::vector<int> stronglyConnectedComponents(const std::vector<std::vector<int>>& adjacency, int& count);

// Drops, repeatedly, the nodes with no live successor or no live predecessor (both hold on any invariant set), and the edges
// that end at a dropped node. Returns the number of nodes kept; `alive` (resized to the node count) marks them.
int pruneCover(OuterCover& cover, std::vector<char>& alive);

// ---------------------------------------------------------------- grid builder

// A uniform grid of nx by ny half-open cells on [x0, x1) x [y0, y1); x may be periodic (an angle). Node id = i * ny + j.
struct CellGrid {
    numerics::Interval xRange, yRange;
    int nx{}, ny{};
    bool periodicX{false};
    [[nodiscard]] int cells() const { return nx * ny; }
    [[nodiscard]] numerics::IVec2 cell(int id) const;                          // closed enclosure of the cell
    // Ids of the cells that meet the box (a closed enclosure); cells outside the grid are dropped (the image escapes there).
    void cellsMeeting(const numerics::IVec2& box, std::vector<int>& out) const;
};

// One branch of the image of a cell: an enclosure of the image, and the contraction bound of its inverse branch.
struct CoverBranch { numerics::IVec2 image; double contraction{1.0}; };
// All branches of the cell's image (empty: the whole cell leaves the domain). The cell is a closed enclosure.
using CellBranches = std::function<std::vector<CoverBranch>(const numerics::IVec2& cell)>;

// The outer cover: an edge for every branch and every cell its image meets. Not pruned (call pruneCover).
[[nodiscard]] OuterCover buildOuterCover(const CellGrid& grid, const CellBranches& branches);

// ---------------------------------------------------------------- certified Perron bounds

// The weighted matrix A_t has entry (i, j) = the sum over the edges i -> j of contraction^t (rounded up). t = 0 counts branches.
struct ComponentBound {
    std::vector<int> nodes;     // the nodes of the strongly connected component
    double rho{0.0};            // certified: rho(A_t restricted to the component) <= rho
    std::vector<double> v;      // the positive vector with A v <= rho v, in the order of `nodes`
    double sumOverMin{1.0};     // C_A = sum(v) / min(v), rounded up
    bool trivial{false};        // a single node with no self-edge: rho = 0
};
struct WeightedSpectralBound {
    double t{0.0};
    double rho{0.0};                         // certified bound for the whole cover: the largest over the components
    std::vector<ComponentBound> components;  // the nontrivial strongly connected components only
};
// The bound for the pruned cover (or any cover). The spectral radius of a block triangular matrix is the largest over its
// diagonal blocks, so the whole cover is bounded by the largest component bound.
[[nodiscard]] WeightedSpectralBound weightedSpectralBound(const OuterCover& cover, double t);

// ---------------------------------------------------------------- consequences used by the programme

// Upper box dimension of the traced set from its outer cover: d <= log(rho) / lambda, where rho bounds the counting matrix
// (t = 0) and lambda > 0 is a lower bound on the cone expansion rate along the leaves. Zero when rho <= 1.
[[nodiscard]] double boxDimensionBound(double countingRho, double lambda);

// Cylinder count: N(r) <= 2 C_A rho (l0 / r)^d for r <= l0, d = boxDimensionBound, summed over the components.
[[nodiscard]] double boxCountBound(const WeightedSpectralBound& counting, double lambda, double cellWidth, double r);

// Condition (W1): d_u + d_s < 1, with the margin 1 - d_u - d_s (negative when it fails).
struct DimensionSumResult { double sum{}, margin{}; bool holds{}; };
[[nodiscard]] DimensionSumResult dimensionSumCondition(double dUnstable, double dStable);

// Condition (W2): rho_1^ex < 1 and Lambda^2 rho_2^ex < 1 for the cover of the full trace, excursions included.
struct MomentConditions { double rho1{}, rho2{}, lambdaSquaredRho2{}; bool holds{}; };
[[nodiscard]] MomentConditions momentConditions(const OuterCover& cover, double lambda);

// ---------------------------------------------------------------- the cover of the m-th iterate

// The cover of f^m by the cell graph (OuterCoverIterate.cpp). One step of a cell graph over-counts, because the window of a cell
// meets about (lambda + 1) cells; the over-count of f^m is a factor of fixed size, so its m-th root tends to the true growth rate
// as m grows (docs/architecture/OUTER_COVER.md, "The iterate"). The seeds are the cells that survive pruning of the one-step cover
// (an invariant set lies in them), and the targets are those cells too. The branches of f^m are the chains of m branches of f,
// the image box of one step passed unclipped to the next; the contraction of a chain is the rounded-up product of its factors.
// An image box whose x is periodic is shifted by whole periods to the base copy first. Throws when the chains of one cell
// exceed `maxChains`. The result is not pruned. With m = 1 and no `seeds` it is buildOuterCover. A front end that knows the
// surviving cells passes them as `seeds` (nonzero = alive) and learns which seed each chain belongs to from `onSeed`.
struct IterateOptions {
    std::size_t maxChains{200000};
    const std::vector<char>* seeds{nullptr};
    std::function<void(int)> onSeed;
};
[[nodiscard]] OuterCover buildIteratedCover(const CellGrid& grid, const CellBranches& branches, int m, const IterateOptions& options = {});
// rho^(1/m), rounded up: the per-step growth rate certified by an iterate's bound rho.
[[nodiscard]] double iterateRootBound(double rhoIterate, int m);
// Upper box dimension from the cover of f^m: d <= log(rho_m) / (m lambda) where lambda is the per-step cone rate.
[[nodiscard]] double boxDimensionBoundIterate(double countingRhoIterate, double lambda, int m);
// (W2) from the cover of f^m: the per-step bounds are the m-th roots of rho(A_1) and rho(A_2) of the iterate's weighted matrices.
[[nodiscard]] MomentConditions momentConditionsIterate(const OuterCover& iterateCover, double lambda, int m);

}  // namespace dynsyslab::core
