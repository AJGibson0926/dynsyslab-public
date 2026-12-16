// Certificate of an infinite period-doubling cascade (CascadeCertificate.hpp).
#include <dynsyslab/core/CascadeCertificate.hpp>

#include "CascadeTurns.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <unordered_map>
#include <utility>

namespace dynsyslab::core {
namespace {
using numerics::Interval;

Interval turnsOf(long m) { return Interval(double(2 * m)) * numerics::piInterval(); }

struct Cell { long i{}, j{}; int patch{}; };
struct Node {
    Cell cell;
    numerics::IMat2 derivative{};
    LohnerSet image;
    std::vector<int> next;
    int component{-1};
    std::array<double, 2> direction{1, 0};   // approximate unstable direction, of unit length
};
long long key(const Cell& c) { return (static_cast<long long>(c.patch) << 56) | (static_cast<long long>(c.i) << 28) | static_cast<long long>(c.j); }
double magnitude(Interval z) { return std::max(std::abs(z.lo), std::abs(z.hi)); }
double up(double z) { return z * (1 + 1e-12); }

struct Grid {   // D is one rectangle or several patches, each divided into n x n cells
    std::vector<numerics::IVec2> patches;
    long n{};
    bool angular{};
    Grid(const DrivenSineOscillator& osc, const numerics::IVec2& domain, const InvariantGraphOptions& options)
        : patches(options.patches.empty() ? std::vector<numerics::IVec2>{domain} : options.patches), n(long(options.initialGrid)), angular(options.angular) {
        if (n < 2 || patches.size() > 64) throw std::invalid_argument("cascade certificate: at least 2 cells per side, at most 64 patches");
        // x modulo 2 pi needs P(x + 2 pi, v) = P(x, v) + (2 pi, 0): a force 2 pi-periodic in x (sine and bias only).
        if (angular && (osc.linear != 0 || osc.cubic != 0))
            throw std::invalid_argument("cascade certificate: the angular mode needs a force that is 2 pi-periodic in x (linear and cubic 0)");
    }
    [[nodiscard]] double edge(const numerics::IVec2& p, int axis, long k) const {
        return k == n ? p[axis].hi : p[axis].lo + (p[axis].hi - p[axis].lo) * double(k) / double(n);
    }
    [[nodiscard]] numerics::IVec2 box(const Cell& c) const {
        const auto& p = patches[std::size_t(c.patch)];
        return {Interval(edge(p, 0, c.i), edge(p, 0, c.i + 1)), Interval(edge(p, 1, c.j), edge(p, 1, c.j + 1))};
    }
    [[nodiscard]] std::vector<Cell> cells() const {
        std::vector<Cell> c;
        for (int q = 0; q < int(patches.size()); ++q) for (long i = 0; i < n; ++i) for (long j = 0; j < n; ++j) c.push_back({i, j, q});
        return c;
    }
    // Numbers of full turns by which a patch may have to be moved to meet the set [lo, hi] in x.
    [[nodiscard]] std::array<long, 2> turns(const numerics::IVec2& p, const Interval& x) const {
        if (!angular) return {0, 0};
        const double full = 6.283185307179586;
        if (!(x.hi - x.lo < 100)) throw std::runtime_error("cascade certificate: an image wraps the circle many times");
        return {long(std::floor((x.lo - p[0].hi) / full - 1e-9)), long(std::ceil((x.hi - p[0].lo) / full + 1e-9))};
    }
    [[nodiscard]] bool contains(const numerics::IVec2& whole) const {
        return std::any_of(patches.begin(), patches.end(), [&](const auto& p) {
            auto b = whole;
            if (angular) b[0] = b[0] - turnsOf(std::lround((b[0].mid() - p[0].mid()) / 6.283185307179586));
            return b[0].lo > p[0].lo && b[0].hi < p[0].hi && b[1].lo > p[1].lo && b[1].hi < p[1].hi; });
    }
};

template <class F>
void parallel(std::size_t count, unsigned threads, F work) {
    std::atomic<std::size_t> next{0};
    std::mutex guard;
    std::string failure;
    auto run = [&] {
        try {
            for (;;) {
                const auto first = next.fetch_add(16);
                if (first >= count) return;
                for (auto k = first; k < std::min(count, first + 16); ++k) work(k);
            }
        } catch (const std::exception& error) {
            next = count;
            const std::lock_guard<std::mutex> lock(guard);
            failure = error.what();
        }
    };
    std::vector<std::thread> pool;
    for (unsigned t = 1; t < std::max(1u, threads); ++t) pool.emplace_back(run);
    run();
    for (auto& t : pool) t.join();
    if (!failure.empty()) throw std::runtime_error("cascade certificate: " + failure);
}

// Every transition of the map between the given cells, over-approximated.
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
            numerics::IVec2 all = grid.patches.front();
            for (const auto& p : grid.patches) for (int axis = 0; axis < 2; ++axis) all[axis] = numerics::hull(all[axis], p[axis]);
            nodes[k].image = LohnerSet::box(all);
        }
    });
    std::unordered_map<long long, int> at;
    at.reserve(2 * cells.size());
    for (std::size_t k = 0; k < cells.size(); ++k) at[key(cells[k])] = int(k);
    parallel(cells.size(), threads, [&](std::size_t k) {
        const auto& image = nodes[k].image;
        const auto hull = image.hull();
        const auto inverse = numerics::inverseEnclosure(image.basis);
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
    return nodes;
}

// Strongly connected components with at least one cycle (Tarjan 1972, SIAM J. Comput. 1:146), without recursion.
int components(std::vector<Node>& v) {
    const int n = int(v.size());
    int index = 0, count = 0;
    std::vector<int> number(n, -1), low(n), stack, call;
    std::vector<std::size_t> position(n, 0);
    std::vector<char> on(n, 0);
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
// DP over every box on a cycle as the hull over its sub-boxes: the wrapping of one long step falls with the box size.
void sharpenDerivatives(const DrivenSineOscillator& osc, const Grid& grid, std::vector<Node>& nodes, std::size_t split, unsigned threads) {
    if (split < 2) return;
    parallel(nodes.size(), threads, [&](std::size_t k) {
        if (nodes[k].component < 0) return;
        const auto whole = grid.box(nodes[k].cell);
        const auto part = [&](int axis, std::size_t i) {
            const auto cut = [&](std::size_t m) { return m == split ? whole[axis].hi : whole[axis].lo + (whole[axis].hi - whole[axis].lo) * double(m) / double(split); };
            return Interval(cut(i), cut(i + 1));
        };
        numerics::IMat2 sharp{};
        for (std::size_t i = 0; i < split; ++i)
            for (std::size_t j = 0; j < split; ++j) {
                const auto d = enclosePeriod(osc, numerics::IVec2{part(0, i), part(1, j)}).derivative;
                for (int e = 0; e < 4; ++e) sharp[e] = i + j == 0 ? d[e] : numerics::hull(sharp[e], d[e]);
            }
        nodes[k].derivative = sharp;
    });
}
// The direction each component is stretched in: images of the directions of the boxes that lead to a box, averaged.
void alignDirections(std::vector<Node>& v) {
    for (int sweep = 0; sweep < 6; ++sweep) {
        std::vector<std::array<double, 2>> sum(v.size(), {0, 0});
        for (const auto& x : v) {
            if (x.component < 0) continue;
            const auto m = numerics::midpoint(x.derivative);
            double p = m[0] * x.direction[0] + m[1] * x.direction[1], q = m[2] * x.direction[0] + m[3] * x.direction[1];
            const double r = std::hypot(p, q);
            if (r < 1e-12) continue;
            p /= r; q /= r;
            for (const int y : x.next)
                if (v[y].component == x.component) {
                    auto& a = sum[y];
                    const double s = a[0] * p + a[1] * q < 0 ? -1 : 1;
                    a[0] += s * p; a[1] += s * q;
                }
        }
        for (std::size_t k = 0; k < v.size(); ++k) {
            const double r = std::hypot(sum[k][0], sum[k][1]);
            if (r > 1e-9) v[k].direction = {sum[k][0] / r, sum[k][1] / r};
        }
    }
}

// The other choice of frame: the direction a box stretches most, so that the normal is the direction it contracts. The images of
// neighbouring boxes turn quickly where the unstable manifold folds, but the contracted directions turn slowly, and a wide cone
// costs nothing when its normal part is contracted away. This proves hyperbolicity on much coarser grids when |det DP| is small.
void stretchDirections(std::vector<Node>& v) {
    for (auto& x : v) {
        const auto m = numerics::midpoint(x.derivative);   // top eigenvector of m^T m
        const double p = m[0] * m[0] + m[2] * m[2], q = m[0] * m[1] + m[2] * m[3], r = m[1] * m[1] + m[3] * m[3];
        const double angle = 0.5 * std::atan2(2 * q, p - r);
        x.direction = {std::cos(angle), std::sin(angle)};
    }
}

struct Edge { int from, to; double a, b, c, d, growth; };   // |entries| of DP in the frames (direction, normal)

std::vector<Edge> edgesOf(const std::vector<Node>& v, const std::vector<int>& members) {
    std::vector<Edge> edges;
    for (const int k : members)
        for (const int y : v[k].next) {
            if (v[y].component != v[k].component) continue;
            const auto &p = v[k].direction, &q = v[y].direction;
            const numerics::IMat2 from{Interval(p[0]), Interval(-p[1]), Interval(p[1]), Interval(p[0])};
            const numerics::Mat2 to{q[0], -q[1], q[1], q[0]};
            const auto m = numerics::multiply(numerics::inverseEnclosure(to), numerics::multiply(v[k].derivative, from));
            edges.push_back({k, y, m[0].lo > 0 ? m[0].lo : m[0].hi < 0 ? -m[0].hi : 0, magnitude(m[1]), magnitude(m[2]), magnitude(m[3]), 0});
        }
    return edges;
}

// Cones |normal part| <= K_i |direction part|: the smallest family that the derivative maps into itself, then its least
// expansion along cycles. 0 when no expansion is proved.
double provedExpansion(std::vector<Edge>& edges, std::size_t nodeCount, std::size_t memberCount) {
    std::vector<double> cone(nodeCount, 0);
    for (int sweep = 0; sweep < 500; ++sweep) {
        bool changed = false;
        auto wider = cone;
        for (const auto& e : edges) {
            const double stretch = e.a - cone[e.from] * e.b;
            if (!(stretch > 0)) return 0;
            const double need = 1.02 * (e.c + cone[e.from] * e.d) / stretch + 1e-12;
            if (need > wider[e.to] * (1 + 1e-6)) { wider[e.to] = need; changed = true; }
        }
        cone.swap(wider);
        if (!changed) break;
    }
    for (auto& e : edges) {   // the family found above is checked, with every rounding outwards
        const double stretch = e.a * (1 - 1e-12) - up(cone[e.from] * e.b);
        if (!(stretch > 0) || up(up(e.c + up(cone[e.from] * e.d)) / stretch) >= cone[e.to]) return 0;
        e.growth = std::log(stretch) - 1e-9;
    }
    // Growth is at least eps per step along every cycle when potentials h exist with h_to <= h_from + growth - eps.
    const auto feasible = [&](double eps) {
        std::vector<double> h(nodeCount, 0);
        for (std::size_t sweep = 0; sweep < std::min<std::size_t>(memberCount + 2, 20000); ++sweep) {
            bool changed = false;
            double least = 0;
            for (const auto& e : edges)
                if (h[e.from] + e.growth - eps < h[e.to] - 1e-12) { h[e.to] = h[e.from] + e.growth - eps; least = std::min(least, h[e.to]); changed = true; }
            if (!changed) return std::all_of(edges.begin(), edges.end(), [&](const Edge& e) { return e.growth - eps + h[e.from] - h[e.to] >= -1e-9; });
            if (least < -200) return false;
        }
        return false;
    };
    double lo = 1e-3, hi = 2;
    if (!feasible(lo)) return 0;
    for (int k = 0; k < 10; ++k) { const double mid = 0.5 * (lo + hi); (feasible(mid) ? lo : hi) = mid; }
    return std::exp(lo - 1e-8);
}

// Krawczyk: K = c - C F(c) + (I - C DF(box)) (box - c), F(x) = x - P(x), C ~ DF^-1. True when the box holds one fixed point.
// With turns m the equation is P(x) = x + (2 pi m, 0).
bool provedFixedPoint(const DrivenSineOscillator& osc, const numerics::IVec2& box, const numerics::IMat2& J, long turns = 0) {
    const auto m = numerics::midpoint(J);
    const auto mid = numerics::midpoint(numerics::inverseEnclosure(numerics::Mat2{1 - m[0], -m[1], -m[2], 1 - m[3]}));
    const numerics::IMat2 C{Interval(mid[0]), Interval(mid[1]), Interval(mid[2]), Interval(mid[3])};
    const std::array<double, 2> c{box[0].mid(), box[1].mid()};
    auto image = enclosePeriod(osc, numerics::IVec2{Interval(c[0]), Interval(c[1])}).image.hull();
    if (turns != 0) image[0] = image[0] - turnsOf(turns);
    const auto shift = numerics::multiply(C, numerics::IVec2{Interval(c[0]) - image[0], Interval(c[1]) - image[1]});
    const auto CF = numerics::multiply(C, numerics::IMat2{Interval(1) - J[0], Interval(0) - J[1], Interval(0) - J[2], Interval(1) - J[3]});
    const auto rest = numerics::multiply(numerics::IMat2{Interval(1) - CF[0], Interval(0) - CF[1], Interval(0) - CF[2], Interval(1) - CF[3]},
                                         numerics::IVec2{box[0] - Interval(c[0]), box[1] - Interval(c[1])});
    for (int k = 0; k < 2; ++k) {
        const auto K = Interval(c[k]) - shift[k] + rest[k];
        if (!(K.lo > box[k].lo && K.hi < box[k].hi)) return false;
    }
    return true;
}

// Contraction factor when the map contracts on the box and has a fixed point in it; 0 otherwise. The box is convex, so two
// periodic orbits that stay in it would approach each other: the fixed point is then its only periodic orbit. In the angular
// mode an orbit on the cylinder could also return to the box after m != 0 turns, which contraction of the lift does not exclude;
// the image of the box must then miss every box + (2 pi m, 0), m != 0 (CascadeTurns.hpp).
double provedSink(const DrivenSineOscillator& osc, const numerics::IVec2& box, bool angular) {
    const auto whole = enclosePeriod(osc, box);
    if (angular && !cascade::returnsWithoutTurning(box, whole.image.hull())) return 0;
    const auto m = numerics::midpoint(whole.derivative);
    const double half = 0.5 * (m[0] + m[3]), disc = half * half - (m[0] * m[3] - m[1] * m[2]);
    numerics::Mat2 frame{1, 0, 0, 1};
    if (std::abs(m[1]) > 1e-12) {   // eigenvectors, or the real and imaginary part of one
        const double r = std::sqrt(std::abs(disc));
        if (disc > 1e-12) frame = {m[1], m[1], half + r - m[0], half - r - m[0]};
        else if (disc < -1e-12) frame = {m[1], 0, half - m[0], r};
        for (int c = 0; c < 2; ++c) { const double n = std::hypot(frame[c], frame[2 + c]); frame[c] /= n; frame[2 + c] /= n; }
    }
    const numerics::IMat2 iframe{Interval(frame[0]), Interval(frame[1]), Interval(frame[2]), Interval(frame[3])};
    const auto d = numerics::multiply(numerics::inverseEnclosure(frame), numerics::multiply(whole.derivative, iframe));
    const double factor = up(std::max(magnitude(d[0]) + magnitude(d[1]), magnitude(d[2]) + magnitude(d[3])));
    if (!(factor < 1)) return 0;
    return provedFixedPoint(osc, box, whole.derivative) ? factor : 0;
}

int cyclicPeriod(const std::vector<Node>& v, int first) {
    std::vector<int> level(v.size(), -1), queue{first};
    level[first] = 0;
    int period = 0;
    for (std::size_t h = 0; h < queue.size(); ++h)
        for (const int y : v[queue[h]].next) {
            if (v[y].component != v[first].component) continue;
            if (level[y] < 0) { level[y] = level[queue[h]] + 1; queue.push_back(y); }
            else period = std::gcd(period, std::abs(level[queue[h]] + 1 - level[y]));
        }
    return period;
}
}  // namespace

bool InvariantComponent::excludesPowerOfTwoSinks() const {
    return kind == "saddles" || (cyclicPeriod & (cyclicPeriod - 1)) != 0;
}

InvariantSetReport classifyInvariantSet(const DrivenSineOscillator& osc, const numerics::IVec2& domain, const InvariantGraphOptions& options) {
    Grid grid(osc, domain, options);
    auto cells = grid.cells();
    std::vector<Node> nodes;
    int count = 0;
    for (std::size_t level = 0;; ++level) {
        nodes = transitions(osc, grid, cells, options.threads);
        count = components(nodes);
        if (level == options.refinements) break;
        cells = refine(nodes);
        grid.n *= 2;
    }
    sharpenDerivatives(osc, grid, nodes, options.derivativeSplit, options.threads);
    alignDirections(nodes);
    auto stretched = nodes;
    stretchDirections(stretched);
    InvariantSetReport report;
    report.grid = std::size_t(grid.n);
    for (int q = 0; q < count; ++q) {
        std::vector<int> members;
        for (std::size_t k = 0; k < nodes.size(); ++k) if (nodes[k].component == q) members.push_back(int(k));
        InvariantComponent c;
        c.boxes = members.size();
        report.keptBoxes += members.size();
        c.hull = grid.box(nodes[members[0]].cell);
        for (const int k : members) {
            const auto b = grid.box(nodes[k].cell);
            for (int axis = 0; axis < 2; ++axis) c.hull[axis] = Interval(std::min(c.hull[axis].lo, b[axis].lo), std::max(c.hull[axis].hi, b[axis].hi));
        }
        auto edges = edgesOf(nodes, members);
        c.edges = edges.size();
        c.cyclicPeriod = cyclicPeriod(nodes, members[0]);
        double e = provedExpansion(edges, nodes.size(), members.size());
        if (!(e > 1)) { edges = edgesOf(stretched, members); e = provedExpansion(edges, nodes.size(), members.size()); }
        if (e > 1) { c.kind = "saddles"; c.expansion = e; }
        else {
            try {
                if (const double s = provedSink(osc, c.hull, options.angular); s > 0) { c.kind = "attracting_orbit"; c.expansion = s; }
            } catch (const std::exception&) {}   // the hull is too large to enclose: undecided
        }
        report.components.push_back(c);
    }
    return report;
}

bool certifyRegularSaddle(const DrivenSineOscillator& oscillator, const numerics::IVec2& whole, const InvariantGraphOptions& options,
                          std::size_t period, std::size_t seeds) {
    if (period % 2 == 0) throw std::invalid_argument("cascade certificate: the period of the saddle must be odd");
    auto fine = oscillator;   // one orbit only, so a fine integration costs little
    fine.stepsPerPeriod = std::max<std::size_t>(fine.stepsPerPeriod, 96);
    fine.order = std::max<std::size_t>(fine.order, 12);
    auto osc = fine;
    osc.periods = period;
    const Grid grid(oscillator, whole, options);
    const numerics::IVec2 domain = grid.patches.front();
    const double width[2]{domain[0].hi - domain[0].lo, domain[1].hi - domain[1].lo};
    for (std::size_t seed = 0; seed < seeds * seeds; ++seed) {
        double x = domain[0].lo + width[0] * (double(seed % seeds) + 0.5) / double(seeds);
        double y = domain[1].lo + width[1] * (double(seed / seeds) + 0.5) / double(seeds);
        try {
            double moved = 1;
            long turns = 0;
            for (int it = 0; it < 40 && moved > 1e-12; ++it) {
                const auto e = enclosePeriod(osc, numerics::IVec2{Interval(x), Interval(y)});
                const auto m = numerics::midpoint(e.derivative);
                if (options.angular) turns = std::lround((e.image.center[0] - x) / 6.283185307179586);
                const double fx = e.image.center[0] - x - 6.283185307179586 * double(turns), fy = e.image.center[1] - y, a = 1 - m[0], d = 1 - m[3], det = a * d - m[1] * m[2];
                const double dx = (d * fx + m[1] * fy) / det, dy = (m[2] * fx + a * fy) / det;
                moved = std::max(std::abs(dx) / width[0], std::abs(dy) / width[1]);
                if (!(moved < 1)) break;
                x += dx; y += dy;
                if (!(x > domain[0].lo && x < domain[0].hi && y > domain[1].lo && y < domain[1].hi)) { moved = 1; break; }
            }
            if (!(moved <= 1e-9)) continue;
            for (double r = 1e-8; r < 0.1; r *= 4) {
                const numerics::IVec2 box{Interval(x - r * width[0], x + r * width[0]), Interval(y - r * width[1], y + r * width[1])};
                if (!(box[0].lo > domain[0].lo && box[0].hi < domain[0].hi && box[1].lo > domain[1].lo && box[1].hi < domain[1].hi)) break;
                const auto J = enclosePeriod(osc, box).derivative;
                if (!(((Interval(1) - J[0]) * (Interval(1) - J[3]) - J[1] * J[2]).hi < 0)) break;
                if (!provedFixedPoint(osc, box, J, turns)) continue;
                // The orbit stays in D, and no earlier iterate returns to the box: the period is the least one.
                bool good = grid.contains(box);
                LohnerSet s = LohnerSet::box(box);
                for (std::size_t k = 1; k < period && good; ++k) {
                    s = enclosePeriod(fine, s, false).image;
                    auto h = s.hull();
                    if (options.angular) h[0] = h[0] - turnsOf(std::lround((h[0].mid() - box[0].mid()) / 6.283185307179586));
                    good = grid.contains(h) && (h[0].lo > box[0].hi || h[0].hi < box[0].lo || h[1].lo > box[1].hi || h[1].hi < box[1].lo);
                }
                if (good) return true;
                break;
            }
        } catch (const std::exception&) {}   // the seed left the region that can be enclosed
    }
    return false;
}

std::vector<IsolationTile> certifyIsolation(const DrivenSineOscillator& oscillator, const numerics::IVec2& domain, double lo, double hi,
                                            const InvariantGraphOptions& options, std::size_t maxDepth) {
    auto osc = oscillator;
    osc.amplitude = Interval(lo, hi);
    Grid grid(osc, domain, options);
    auto cells = grid.cells();
    IsolationTile tile{lo, hi};
    try {
        for (std::size_t level = 0; level <= options.refinements && !tile.proved; ++level) {
            if (level) { grid.n *= 2; }
            auto nodes = transitions(osc, grid, cells, options.threads);
            components(nodes);
            long margin = grid.n;
            tile.keptBoxes = 0;
            for (const auto& x : nodes)
                if (x.component >= 0) {
                    ++tile.keptBoxes;
                    margin = std::min({margin, x.cell.i, x.cell.j, grid.n - 1 - x.cell.i, grid.n - 1 - x.cell.j});
                }
            tile.grid = std::size_t(grid.n);
            tile.margin = std::size_t(margin);
            tile.proved = margin >= 1;
            cells = refine(nodes);
        }
    } catch (const std::runtime_error&) {}   // no a priori enclosure over so wide a range: split it
    if (tile.proved || maxDepth == 0) return {tile};
    const double mid = 0.5 * (lo + hi);
    auto first = certifyIsolation(osc, domain, lo, mid, options, maxDepth - 1);
    const auto second = certifyIsolation(osc, domain, mid, hi, options, maxDepth - 1);
    first.insert(first.end(), second.begin(), second.end());
    return first;
}

}  // namespace dynsyslab::core
