// The graph half of the outer cover (core/OuterCover.hpp): components, pruning and the grid builder. The bounds are in
// OuterCoverBounds.cpp. Theory: docs/architecture/OUTER_COVER.md. Tarjan 1972, SIAM J. Comput. 1:146; Dellnitz and Hohmann
// 1997, Numer. Math. 75:293; Arai et al. 2009, SIAM J. Appl. Dyn. Syst. 8:757.
#include <dynsyslab/core/OuterCover.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
using numerics::Interval;
using numerics::IVec2;

std::vector<int> stronglyConnectedComponents(const std::vector<std::vector<int>>& adj, int& count) {
    const int n = int(adj.size());
    std::vector<int> index(std::size_t(n), -1), low(std::size_t(n), 0), comp(std::size_t(n), -1), stack;
    std::vector<char> on(std::size_t(n), 0);
    std::vector<std::pair<int, std::size_t>> call;
    int next = 0;
    count = 0;
    for (int s = 0; s < n; ++s) {
        if (index[std::size_t(s)] >= 0) continue;
        call.push_back({s, 0});
        index[std::size_t(s)] = low[std::size_t(s)] = next++;
        stack.push_back(s);
        on[std::size_t(s)] = 1;
        while (!call.empty()) {
            auto& [v, e] = call.back();
            if (e < adj[std::size_t(v)].size()) {
                const int w = adj[std::size_t(v)][e++];
                if (index[std::size_t(w)] < 0) {
                    index[std::size_t(w)] = low[std::size_t(w)] = next++;
                    stack.push_back(w);
                    on[std::size_t(w)] = 1;
                    call.push_back({w, 0});
                } else if (on[std::size_t(w)]) low[std::size_t(v)] = std::min(low[std::size_t(v)], index[std::size_t(w)]);
            } else {
                const int vv = v;
                call.pop_back();
                if (!call.empty()) low[std::size_t(call.back().first)] = std::min(low[std::size_t(call.back().first)], low[std::size_t(vv)]);
                if (low[std::size_t(vv)] == index[std::size_t(vv)]) {
                    int w;
                    do {
                        w = stack.back();
                        stack.pop_back();
                        on[std::size_t(w)] = 0;
                        comp[std::size_t(w)] = count;
                    } while (w != vv);
                    ++count;
                }
            }
        }
    }
    return comp;
}

int pruneCover(OuterCover& cover, std::vector<char>& alive) {
    const int n = cover.size();
    alive.assign(std::size_t(n), 1);
    for (bool changed = true; changed;) {
        changed = false;
        std::vector<int> preds(std::size_t(n), 0);
        for (int v = 0; v < n; ++v)
            if (alive[std::size_t(v)])
                for (const auto& e : cover.out[std::size_t(v)])
                    if (alive[std::size_t(e.to)]) ++preds[std::size_t(e.to)];
        for (int v = 0; v < n; ++v) {
            if (!alive[std::size_t(v)]) continue;
            bool hasSucc = false;
            for (const auto& e : cover.out[std::size_t(v)]) hasSucc = hasSucc || alive[std::size_t(e.to)];
            if (!hasSucc || preds[std::size_t(v)] == 0) { alive[std::size_t(v)] = 0; changed = true; }
        }
    }
    int kept = 0;
    for (int v = 0; v < n; ++v) {
        auto& edges = cover.out[std::size_t(v)];
        if (!alive[std::size_t(v)]) { edges.clear(); continue; }
        ++kept;
        edges.erase(std::remove_if(edges.begin(), edges.end(), [&](const CoverEdge& e) { return !alive[std::size_t(e.to)]; }), edges.end());
    }
    return kept;
}

IVec2 CellGrid::cell(int id) const {
    const int i = id / ny, j = id % ny;
    const Interval hx = Interval(xRange.hi) - Interval(xRange.lo), hy = Interval(yRange.hi) - Interval(yRange.lo);
    return {Interval(xRange.lo) + Interval(double(i), double(i + 1)) * hx / Interval(double(nx)),
            Interval(yRange.lo) + Interval(double(j), double(j + 1)) * hy / Interval(double(ny))};
}

namespace {
// Index range [i0, i1] of the half-open cells that a closed interval can meet (outward in the rounding).
bool indexRange(const Interval& v, const Interval& range, int n, bool periodic, long long& i0, long long& i1) {
    const Interval idx = (v - Interval(range.lo)) * Interval(double(n)) / (Interval(range.hi) - Interval(range.lo));
    if (!periodic && (idx.hi < 0 || idx.lo > n)) return false;
    i0 = (long long)std::floor(idx.lo);
    i1 = (long long)std::floor(idx.hi);
    if (!periodic) { i0 = std::max<long long>(i0, 0); i1 = std::min<long long>(i1, n - 1); }
    return i0 <= i1;
}
}  // namespace

void CellGrid::cellsMeeting(const IVec2& box, std::vector<int>& out) const {
    out.clear();
    long long a0, a1, b0, b1;
    if (!indexRange(box[0], xRange, nx, periodicX, a0, a1) || !indexRange(box[1], yRange, ny, false, b0, b1)) return;
    if (a1 - a0 + 1 >= nx) { a0 = 0; a1 = nx - 1; }
    for (long long k = a0; k <= a1; ++k) {
        const int i = int(((k % nx) + nx) % nx);
        for (long long j = b0; j <= b1; ++j) out.push_back(i * ny + int(j));
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}

OuterCover buildOuterCover(const CellGrid& grid, const CellBranches& branches) {
    if (grid.nx < 1 || grid.ny < 1 || !(grid.xRange.hi > grid.xRange.lo) || !(grid.yRange.hi > grid.yRange.lo))
        throw std::invalid_argument("outer cover: empty grid");
    OuterCover cover;
    cover.out.resize(static_cast<std::size_t>(grid.cells()));
    std::vector<int> hit;
    for (int id = 0; id < grid.cells(); ++id)
        for (const auto& b : branches(grid.cell(id))) {
            if (!(b.contraction >= 0)) throw std::invalid_argument("outer cover: negative contraction bound");
            grid.cellsMeeting(b.image, hit);
            for (const int t : hit) cover.out[std::size_t(id)].push_back({t, b.contraction});
        }
    return cover;
}

}  // namespace dynsyslab::core
