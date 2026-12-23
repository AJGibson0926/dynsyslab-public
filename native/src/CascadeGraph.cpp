// Box graph of the cascade certificate (CascadeGraph.hpp).
#include "CascadeGraph.hpp"

#include <unordered_map>

namespace dynsyslab::core::cascade {
using numerics::Interval;

Grid::Grid(const DrivenSineOscillator& osc, const numerics::IVec2& domain, const InvariantGraphOptions& options)
    : patches(options.patches.empty() ? std::vector<numerics::IVec2>{domain} : options.patches), n(long(options.initialGrid)),
      angular(options.angular) {
    if (n < 2 || patches.size() > 64) throw std::invalid_argument("cascade certificate: at least 2 cells per side, at most 64 patches");
    // x modulo 2 pi needs P(x + 2 pi, v) = P(x, v) + (2 pi, 0): a force 2 pi-periodic in x (sine and bias only).
    if (angular && (osc.linear != 0 || osc.cubic != 0))
        throw std::invalid_argument("cascade certificate: the angular mode needs a force that is 2 pi-periodic in x (linear and cubic 0)");
}

std::vector<Cell> Grid::cells() const {
    std::vector<Cell> c;
    for (int q = 0; q < int(patches.size()); ++q) for (long i = 0; i < n; ++i) for (long j = 0; j < n; ++j) c.push_back({i, j, q});
    return c;
}

std::array<long, 2> Grid::turns(const numerics::IVec2& p, const Interval& x) const {
    if (!angular) return {0, 0};
    const double full = 6.283185307179586;
    if (!(x.hi - x.lo < 100)) throw std::runtime_error("cascade certificate: an image wraps the circle many times");
    return {long(std::floor((x.lo - p[0].hi) / full - 1e-9)), long(std::ceil((x.hi - p[0].lo) / full + 1e-9))};
}

bool Grid::contains(const numerics::IVec2& whole) const {
    return std::any_of(patches.begin(), patches.end(), [&](const auto& p) {
        auto b = whole;
        if (angular) b[0] = b[0] - turnsOf(std::lround((b[0].mid() - p[0].mid()) / 6.283185307179586));
        return b[0].lo > p[0].lo && b[0].hi < p[0].hi && b[1].lo > p[1].lo && b[1].hi < p[1].hi; });
}

LohnerSet Grid::everywhere() const {
    numerics::IVec2 all = patches.front();
    for (const auto& p : patches) for (int axis = 0; axis < 2; ++axis) all[axis] = numerics::hull(all[axis], p[axis]);
    return LohnerSet::box(all);
}

std::vector<Node> transitions(const DrivenSineOscillator& osc, const Grid& grid, const std::vector<Cell>& cells, unsigned threads) {
    std::vector<Node> nodes(cells.size());
    parallel(cells.size(), threads, [&](std::size_t k) {
        nodes[k].cell = cells[k];
        try {
            const auto e = enclosePeriod(osc, grid.box(cells[k]));
            nodes[k].derivative = e.derivative;
            nodes[k].image = e.image;
        } catch (const std::exception&) {
            // The box is too large to enclose: it may go anywhere in the domain, and a derivative around 0 proves no expansion.
            nodes[k].derivative = {Interval(-1, 1), Interval(-1, 1), Interval(-1, 1), Interval(-1, 1)};
            nodes[k].image = grid.everywhere();
        }
    });
    connect(grid, nodes, threads);
    return nodes;
}

void connect(const Grid& grid, std::vector<Node>& nodes, unsigned threads) {
    std::unordered_map<long long, int> at;
    at.reserve(2 * nodes.size());
    for (std::size_t k = 0; k < nodes.size(); ++k) at[key(nodes[k].cell)] = int(k);
    parallel(nodes.size(), threads, [&](std::size_t k) {
        const auto& image = nodes[k].image;
        const auto hull = image.hull();
        const auto inverse = numerics::inverseEnclosure(image.basis);
        nodes[k].next.clear();
        for (int q = 0; q < int(grid.patches.size()); ++q) {
            const auto& patch = grid.patches[std::size_t(q)];
            const auto turn = grid.turns(patch, hull[0]);
            for (long m = turn[0]; m <= turn[1]; ++m) {
                const Interval moved = m == 0 ? Interval(0) : turnsOf(m);
                std::array<long, 2> first, last;
                for (int axis = 0; axis < 2; ++axis) {
                    const double width = (patch[axis].hi - patch[axis].lo) / double(grid.n);
                    const double shift = axis == 0 ? moved.mid() : 0;
                    const double lo = std::floor((hull[axis].lo - shift - patch[axis].lo) / width - 1e-6);
                    const double hi = std::floor((hull[axis].hi - shift - patch[axis].lo) / width + 1e-6);
                    first[axis] = long(std::clamp(lo, 0.0, double(grid.n)));
                    last[axis] = long(std::clamp(hi, -1.0, double(grid.n - 1)));
                }
                for (long i = first[0]; i <= last[0]; ++i)
                    for (long j = first[1]; j <= last[1]; ++j) {
                        const auto found = at.find(key({i, j, q}));
                        if (found == at.end()) continue;
                        auto box = grid.box({i, j, q});
                        if (m != 0) box[0] = box[0] + moved;
                        const auto r = numerics::multiply(inverse, numerics::IVec2{box[0] - Interval(image.center[0]), box[1] - Interval(image.center[1])});
                        bool apart = false;
                        for (int c = 0; c < 2; ++c) apart |= r[c].lo > image.radius[c].hi + 1e-12 || r[c].hi < image.radius[c].lo - 1e-12;
                        if (!apart) nodes[k].next.push_back(found->second);
                    }
            }
        }
    });
}

int components(std::vector<Node>& v) {
    const int n = int(v.size());
    int index = 0, count = 0;
    std::vector<int> number(n, -1), low(n), stack, call;
    std::vector<std::size_t> position(n, 0);
    std::vector<char> on(n, 0);
    for (auto& x : v) x.component = -1;
    for (int root = 0; root < n; ++root) {
        if (number[root] >= 0) continue;
        call.push_back(root);
        while (!call.empty()) {
            const int x = call.back();
            if (position[x] == 0 && number[x] < 0) { number[x] = low[x] = index++; stack.push_back(x); on[x] = 1; }
            bool down = false;
            while (position[x] < v[x].next.size()) {
                const int y = v[x].next[position[x]++];
                if (number[y] < 0) { call.push_back(y); down = true; break; }
                if (on[y]) low[x] = std::min(low[x], number[y]);
            }
            if (down) continue;
            call.pop_back();
            if (!call.empty()) low[call.back()] = std::min(low[call.back()], low[x]);
            if (low[x] != number[x]) continue;
            std::vector<int> members;
            int y;
            do { y = stack.back(); stack.pop_back(); on[y] = 0; members.push_back(y); } while (y != x);
            bool cycle = members.size() > 1;
            if (!cycle) cycle = std::find(v[x].next.begin(), v[x].next.end(), x) != v[x].next.end();
            if (cycle) { for (const int z : members) v[z].component = count; ++count; }
        }
    }
    return count;
}

std::vector<Cell> refine(const std::vector<Node>& nodes) {
    std::vector<Cell> cells;
    for (const auto& x : nodes)
        if (x.component >= 0)
            for (long a = 0; a < 2; ++a) for (long d = 0; d < 2; ++d) cells.push_back({2 * x.cell.i + a, 2 * x.cell.j + d, x.cell.patch});
    return cells;
}

}  // namespace dynsyslab::core::cascade
