#pragma once
// Sparse cell grid of the time-sliced cover (core/SlicedCover.hpp): a cell is addressed by (layer, i, j) on that layer's grid, and
// only the alive cells are stored, so a refinement to depth 12 (2^31 cells per layer) costs what the alive cells cost.
// Images are Lohner sets (Lohner 1987; Zgliczynski 2002, Found. Comput. Math. 2:429): the hull gives candidate cells, and the set's
// own frame rejects the cells that the bounding box meets but the parallelogram does not (as in MorseSmaleGraph.cpp).
#include <dynsyslab/core/SlicedCover.hpp>

#include "MorseSmaleInternal.hpp"
#include "SlicedCoverInternal.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <vector>

namespace dynsyslab::core::detail::sc {

struct Grid {
    int nT{}, nW{};
    double x0{-kPi}, lo{}, hi{}, hT{}, hW{};   // the angle grid starts at x0 (shifted off the seam theta = pi, where the saddle sits)
    [[nodiscard]] IVec2 cell(long long i, long long j) const {
        return {Interval(x0 + double(i) * hT, x0 + double(i + 1) * hT), Interval(lo + double(j) * hW, lo + double(j + 1) * hW)};
    }
};

struct Node { int k{}; int i{}, j{}; };
[[nodiscard]] inline long long keyOf(int k, int i, int j) { return ((long long)k << 48) | ((long long)i << 24) | (long long)j; }

// Does the Lohner set meet the cell (i unwrapped: the angle cell i of the periodic grid is also i +- nT)?
[[nodiscard]] inline bool hitsCell(const Grid& g, const LohnerSet& img, long long iUnwrapped, int j) {
    const IMat2 QT{Interval(img.basis[0]), Interval(img.basis[2]), Interval(img.basis[1]), Interval(img.basis[3])};
    const IVec2 c{Interval(g.x0 + double(iUnwrapped) * g.hT, g.x0 + double(iUnwrapped + 1) * g.hT) - Interval(img.center[0]),
                  Interval(g.lo + j * g.hW, g.lo + (j + 1) * g.hW) - Interval(img.center[1])};
    const IVec2 y = numerics::multiply(QT, c);   // the basis is orthonormal up to rounding: the slack covers it
    const double slack = 1e-12 * (1 + std::abs(y[0].lo) + std::abs(y[1].lo));
    return !(y[0].hi < img.radius[0].lo - slack || y[0].lo > img.radius[0].hi + slack || y[1].hi < img.radius[1].lo - slack ||
             y[1].lo > img.radius[1].hi + slack);
}

// The alive cells of one layer, looked up by (i, j) and listed.
struct LayerCells {
    std::unordered_map<long long, int> index;   // keyOf -> node index
    std::vector<int> list;                      // node indices
};

// The indices of the alive cells of the layer that the Lohner set meets. Small windows enumerate the grid cells they span; large ones
// (an expanding image) test the alive cells instead, so the cost is the smaller of the two.
inline void targetsSparse(const Grid& g, int layer, const LohnerSet& img, const LayerCells& cells, const std::vector<Node>& nodes, std::vector<int>& out) {
    out.clear();
    const IVec2 h = img.hull();
    const long long j0 = std::max(0LL, (long long)std::floor((h[1].lo - g.lo) / g.hW)), j1 = std::min((long long)g.nW - 1, (long long)std::floor((h[1].hi - g.lo) / g.hW));
    if (j0 > j1) return;
    long long i0 = (long long)std::floor((h[0].lo - g.x0) / g.hT), i1 = (long long)std::floor((h[0].hi - g.x0) / g.hT);
    const bool all = i1 - i0 + 1 >= g.nT;
    if (all) { i0 = 0; i1 = g.nT - 1; }
    const double span = double(i1 - i0 + 1) * double(j1 - j0 + 1);
    if (span <= 4.0 * double(cells.list.size()) + 16) {
        for (long long k = i0; k <= i1; ++k) {
            const int i = int(((k % g.nT) + g.nT) % g.nT);
            for (long long j = j0; j <= j1; ++j) {
                const auto it = cells.index.find(keyOf(layer, i, int(j)));
                if (it != cells.index.end() && (all || hitsCell(g, img, k, int(j)))) out.push_back(it->second);
            }
        }
    } else {
        for (const int v : cells.list) {
            const Node& nd = nodes[std::size_t(v)];
            if (nd.j < j0 || nd.j > j1) continue;
            bool hit = false;
            if (all) hit = true;
            else for (long long k = i0 + (((nd.i - i0) % g.nT) + g.nT) % g.nT; k <= i1 && !hit; k += g.nT) hit = hitsCell(g, img, k, nd.j);
            if (hit) out.push_back(v);
        }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}

// Does the layer-0 cell meet one of the kept boxes (angle modulo 2 pi)? Closed overlap with a slack of 1e-9, so a shared edge counts
// as meeting: the half-open cells and the mirrored boxes then never lose a point (at worst a neighbouring cell is kept).
[[nodiscard]] inline bool meetsKept(const SlicedCoverSettings& s, const IVec2& c) {
    const double ct = c[0].mid(), ht = 0.5 * (c[0].hi - c[0].lo), cw = c[1].mid(), hw = 0.5 * (c[1].hi - c[1].lo), eps = 1e-9;
    for (const auto& b : s.keep) {
        const double lo = s.keepMirrored ? -b[1] : b[0], hi = s.keepMirrored ? -b[0] : b[1];
        if (std::abs(cw - 0.5 * (b[2] + b[3])) > hw + 0.5 * (b[3] - b[2]) + eps) continue;
        if (std::abs(std::remainder(ct - 0.5 * (lo + hi), 2 * kPi)) <= ht + 0.5 * (hi - lo) + eps) return true;
    }
    return false;
}
}  // namespace dynsyslab::core::detail::sc
