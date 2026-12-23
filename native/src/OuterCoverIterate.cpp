// The cover of the m-th iterate of a map by the cell graph of core/OuterCover.hpp. The chains of m branches are enumerated from
// every seed cell with the image box passed unclipped from one step to the next, so a window of width lambda^m h meets
// lambda^m + 1 cells instead of m windows of lambda + 1; the m-th root of the bound then tends to the true radius (Perron-Frobenius
// bound by Collatz 1942, Math. Z. 48:221 and Wielandt 1950, Math. Z. 52:642, in OuterCoverBounds.cpp; cell graphs after Dellnitz
// and Hohmann 1997, Numer. Math. 75:293). Theory: docs/architecture/OUTER_COVER.md.
#include <dynsyslab/core/OuterCover.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
using numerics::Interval;
using numerics::IVec2;

namespace {
struct Walker {
    const CellGrid& grid;
    const CellBranches& branches;
    const std::vector<char>& alive;
    int m;
    std::size_t maxChains, chains{0};
    std::vector<CoverEdge>* edges{nullptr};
    std::vector<int> hit;

    IVec2 normalised(IVec2 box) const {
        if (!grid.periodicX) return box;
        const double period = grid.xRange.hi - grid.xRange.lo;
        const double k = std::floor((box[0].mid() - grid.xRange.lo) / period);
        if (k != 0.0 && std::isfinite(k)) box[0] = box[0] - Interval(k) * (Interval(grid.xRange.hi) - Interval(grid.xRange.lo));
        return box;
    }
    void walk(const IVec2& box, double c, int depth) {
        for (const auto& b : branches(box)) {
            if (!(b.contraction >= 0)) throw std::invalid_argument("outer cover: negative contraction bound");
            const double cc = (Interval(c) * Interval(b.contraction)).hi;
            if (depth + 1 == m) {
                if (++chains > maxChains) throw std::runtime_error("outer cover: too many chains for one cell (lower m or refine less)");
                grid.cellsMeeting(b.image, hit);
                for (const int t : hit)
                    if (alive[std::size_t(t)]) edges->push_back({t, cc});
            } else {
                walk(normalised(b.image), cc, depth + 1);
            }
        }
    }
};
}  // namespace

OuterCover buildIteratedCover(const CellGrid& grid, const CellBranches& branches, int m, const IterateOptions& options) {
    if (m < 1) throw std::invalid_argument("outer cover: the iterate order must be at least 1");
    std::vector<char> alive;
    if (options.seeds) {
        alive = *options.seeds;
        if (int(alive.size()) != grid.cells()) throw std::invalid_argument("outer cover: one seed flag per cell");
    } else {
        OuterCover first = buildOuterCover(grid, branches);
        if (m == 1) return first;
        pruneCover(first, alive);
    }
    OuterCover cover;
    cover.out.resize(std::size_t(grid.cells()));
    Walker w{grid, branches, alive, m, options.maxChains};
    for (int id = 0; id < grid.cells(); ++id) {
        if (!alive[std::size_t(id)]) continue;
        w.chains = 0;
        if (options.onSeed) options.onSeed(id);
        w.edges = &cover.out[std::size_t(id)];
        w.walk(grid.cell(id), 1.0, 0);
    }
    return cover;
}

double iterateRootBound(double rhoIterate, int m) {
    if (m < 1) throw std::invalid_argument("outer cover: the iterate order must be at least 1");
    if (!(rhoIterate > 0)) return 0.0;
    return numerics::exp(numerics::log(Interval(rhoIterate)) / Interval(double(m))).hi;
}

double boxDimensionBoundIterate(double countingRhoIterate, double lambda, int m) {
    if (!(lambda > 0)) throw std::invalid_argument("box dimension bound: the cone rate must be positive");
    if (m < 1) throw std::invalid_argument("outer cover: the iterate order must be at least 1");
    if (countingRhoIterate <= 1.0) return 0.0;
    return (numerics::log(Interval(countingRhoIterate)) / (Interval(lambda) * Interval(double(m)))).hi;
}

MomentConditions momentConditionsIterate(const OuterCover& iterateCover, double lambda, int m) {
    MomentConditions r;
    r.rho1 = iterateRootBound(weightedSpectralBound(iterateCover, 1.0).rho, m);
    r.rho2 = iterateRootBound(weightedSpectralBound(iterateCover, 2.0).rho, m);
    r.lambdaSquaredRho2 = (Interval(lambda) * Interval(lambda) * Interval(r.rho2)).hi;
    r.holds = r.rho1 < 1.0 && r.lambdaSquaredRho2 < 1.0;
    return r;
}

}  // namespace dynsyslab::core
