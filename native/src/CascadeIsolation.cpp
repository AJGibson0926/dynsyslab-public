// Isolation part of the cascade certificate (CascadeCertificate.hpp): for every amplitude of a range, no periodic orbit in D, and
// no limit of periodic orbits, touches the edge of D.
//
// Two methods, which prove the same statement.
//  - certifyIsolation: one amplitude tile at a time; every box is enclosed with the amplitude as an interval, and the graph is
//    built from the coarse grid. A tile that fails is halved and both halves are built again.
//  - certifyIsolationTiles: the amplitude is a coordinate. For a range R of consecutive tiles with centre c, each box X is
//    enclosed once for all of them, with A carried as a third Lohner coordinate (A' = 0):
//        P(x, A) in c' + Q ([r] + [g] (A - c))   for every x in X and A in R      (enclosePeriodFamily, ValidatedOscillator.hpp;
//                                                  Lohner 1987; the parameter as a Lohner coordinate, Zgliczynski 2002)
//    and a tile T inside R gets the Lohner set c' + Q ([r] + [g] (T - c)) without integration. The width of [g] grows with R
//    (second derivatives in A and wrapping), so for each cell the batch is bisected by tile index down to the widest range whose
//    error term width([g]) |R| / 2 stays below `familyTolerance` cell widths; a single tile is always accepted, and a box with no
//    family enclosure over its tile is enclosed directly.
//    The halves of a failing tile start from its own boxes on cycles at its last level instead of from the coarse grid. This is
//    rigorous: the halves' amplitudes lie in the tile's, so every periodic orbit of a half is an orbit for the tile's amplitudes
//    too; its sequence of cells is a cycle of the tile's graph (whose images enclose the true ones for every amplitude of the
//    tile), so all its cells are among the tile's boxes on cycles, and it is a cycle of the half's graph built on them.
#include "CascadeGraph.hpp"

#include <chrono>
#include <functional>
#include <unordered_map>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using cascade::Cell;
using cascade::Grid;
using cascade::Node;

struct Verdict {   // the margin of the boxes on cycles, from the edge of D, in boxes
    std::size_t kept{};
    long margin{};
};
Verdict marginOf(const std::vector<Node>& nodes, long n) {
    Verdict v{0, n};
    for (const auto& x : nodes)
        if (x.component >= 0) {
            ++v.kept;
            v.margin = std::min({v.margin, x.cell.i, x.cell.j, n - 1 - x.cell.i, n - 1 - x.cell.j});
        }
    return v;
}

// Family enclosures of one batch of tiles [first, last), per grid size and cell, computed on demand. A family over a range R of
// tiles is P(X, c) and dP/dA over X x R. Its error term Q^-1 [dP/dA] (A - c) has a width that grows with R (the second
// derivatives and the wrapping of the amplitude column), so for each cell the batch is bisected, by tile index, down to the
// widest range whose error term stays below `tolerance` cell widths; a single tile is always accepted. A box with no family
// enclosure over a single tile is enclosed directly with the tile's amplitudes.
class FamilyCache {
public:
    FamilyCache(const DrivenSineOscillator& osc, std::function<double(std::size_t)> edge, std::size_t first, std::size_t last,
                bool family, double tolerance)
        : osc_(osc), edge_(std::move(edge)), first_(first), last_(last), family_(family), tolerance_(tolerance) {}
    // The images of the cells for every amplitude in `tile`, a part of tile number k of the batch.
    std::vector<Node> nodes(const Grid& grid, const std::vector<Cell>& cells, Interval tile, std::size_t k, unsigned threads,
                            std::size_t& integrations) {
        if (!(first_ <= k && k < last_ && edge_(k) <= tile.lo && tile.hi <= edge_(k + 1)))
            throw std::logic_error("cascade isolation: a tile outside its batch");
        auto& level = entries_[grid.n];
        std::vector<Node> out(cells.size());
        std::vector<char> pending(cells.size(), family_ ? 1 : 0);
        std::size_t a = first_, b = last_;
        // Walk down the bisection of [first, last) towards tile k, all cells at once; a cell stops at the first range it accepts.
        // A cell starts at the depth its parent cell (one level coarser) accepted, so ranges that are certainly too wide are not
        // integrated again at every level.
        auto& depth = depths_[grid.n];
        const auto& parent = depths_[grid.n / 2];
        std::vector<int> start(cells.size(), 0);
        for (std::size_t c = 0; c < cells.size(); ++c)
            if (const auto p = parent.find(cascade::key({cells[c].i / 2, cells[c].j / 2, cells[c].patch})); p != parent.end()) start[c] = p->second;
        for (int d = 0; family_; ++d) {
            const auto waiting = [&](std::size_t c) { return start[c] > d && b - a > 1; };
            std::vector<std::size_t> missing;
            for (std::size_t c = 0; c < cells.size(); ++c)
                if (pending[c] && !waiting(c) && !level.count(Range{cascade::key(cells[c]), a, b})) missing.push_back(c);
            std::vector<Entry> fresh(missing.size());
            auto over = osc_;
            const Interval range(edge_(a), edge_(b));
            over.amplitude = range;
            cascade::parallel(missing.size(), threads, [&](std::size_t m) {
                const auto box = grid.box(cells[missing[m]]);
                auto& e = fresh[m];
                try {
                    e.family = enclosePeriodFamily(over, box, range.mid());
                    const auto& moved = e.family.column;
                    const double size = std::min(box[0].hi - box[0].lo, box[1].hi - box[1].lo);
                    e.excess = std::max(moved[0].width(), moved[1].width()) * 0.5 * (range.hi - range.lo) / size;
                    e.ok = std::isfinite(e.excess);
                } catch (const std::exception&) { e.ok = false; }   // no enclosure over the whole range: bisect it
            });
            integrations += missing.size();
            for (std::size_t m = 0; m < missing.size(); ++m) level.emplace(Range{cascade::key(cells[missing[m]]), a, b}, fresh[m]);
            bool any = false;
            for (std::size_t c = 0; c < cells.size(); ++c) {
                if (!pending[c]) continue;
                if (waiting(c)) { any = true; continue; }
                const auto& e = level.at(Range{cascade::key(cells[c]), a, b});
                if (e.ok && (e.excess <= tolerance_ || b - a == 1)) {
                    out[c].cell = cells[c];
                    out[c].image = e.family.at(tile);
                    pending[c] = 0;
                    depth[cascade::key(cells[c])] = d;
                } else if (b - a == 1) pending[c] = 2;   // per tile below
                else {
                    // The error term grows like the range to a power between 1 and 2: go down as far as that predicts at once.
                    any = true;
                    if (e.ok) start[c] = std::max(start[c], d + std::max(1, int(std::ceil(std::log2(e.excess / tolerance_) / 1.5))));
                }
            }
            if (!any || b - a == 1) break;
            const std::size_t mid = a + (b - a) / 2;
            (k < mid ? b : a) = mid;
        }
        auto tileOsc = osc_;
        tileOsc.amplitude = tile;
        std::atomic<std::size_t> direct{0};
        cascade::parallel(cells.size(), threads, [&](std::size_t c) {
            if (family_ && !pending[c]) return;
            out[c].cell = cells[c];
            ++direct;
            try { out[c].image = enclosePeriod(tileOsc, LohnerSet::box(grid.box(cells[c])), false).image; }
            catch (const std::exception&) { out[c].image = grid.everywhere(); }
        });
        integrations += direct;
        return out;
    }

private:
    struct Entry { FamilyEnclosure family; double excess{}; bool ok{}; };
    struct Range {
        long long cell; std::size_t a, b;
        bool operator==(const Range& o) const { return cell == o.cell && a == o.a && b == o.b; }
    };
    struct Hash { std::size_t operator()(const Range& r) const { return std::hash<long long>()(r.cell) ^ (r.a * 0x9E3779B97F4A7C15ull) ^ (r.b << 17); } };
    DrivenSineOscillator osc_;
    std::function<double(std::size_t)> edge_;
    std::size_t first_, last_;
    bool family_;
    double tolerance_;
    std::unordered_map<long, std::unordered_map<Range, Entry, Hash>> entries_;
    std::unordered_map<long, std::unordered_map<long long, int>> depths_;   // the depth each cell accepted last
};

struct Seed { long n{}; std::size_t level{}; std::vector<Cell> cells; };

std::vector<IsolationTile> decide(FamilyCache& cache, std::size_t index, const DrivenSineOscillator& osc, const numerics::IVec2& domain, double lo, double hi,
                                  const InvariantGraphOptions& options, const IsolationOptions& iso, std::size_t depth, const Seed* seed) {
    const auto started = std::chrono::steady_clock::now();
    Grid grid(osc, domain, options);
    std::vector<Cell> cells = seed ? seed->cells : grid.cells();
    std::size_t level = seed ? seed->level : 0;
    if (seed) grid.n = seed->n;
    IsolationTile tile{lo, hi};
    Seed mine;
    bool seeded = false;
    try {
        for (;; ++level) {
            auto nodes = cache.nodes(grid, cells, Interval(lo, hi), index, options.threads, tile.enclosures);
            cascade::connect(grid, nodes, options.threads);
            cascade::components(nodes);
            const auto v = marginOf(nodes, grid.n);
            tile.grid = std::size_t(grid.n);
            tile.keptBoxes = v.kept;
            tile.margin = std::size_t(v.margin);
            tile.proved = v.margin >= 1;
            if (tile.proved || level >= options.refinements) {
                mine = {grid.n, level, {}};
                for (const auto& x : nodes) if (x.component >= 0) mine.cells.push_back(x.cell);
                seeded = true;
                break;
            }
            cells = cascade::refine(nodes);
            grid.n *= 2;
        }
    } catch (const std::runtime_error&) {}   // no enclosure over so wide a range: split it, from the coarse grid
    tile.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    if (tile.proved || depth == 0) return {tile};
    const double mid = 0.5 * (lo + hi);
    const Seed* next = seeded && iso.seedHalves ? &mine : nullptr;
    auto first = decide(cache, index, osc, domain, lo, mid, options, iso, depth - 1, next);
    const auto second = decide(cache, index, osc, domain, mid, hi, options, iso, depth - 1, next);
    first.insert(first.end(), second.begin(), second.end());
    first.front().enclosures += tile.enclosures;   // the failed attempt's work is counted with the first piece
    first.front().seconds += tile.seconds;
    return first;
}
}  // namespace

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
            auto nodes = cascade::transitions(osc, grid, cells, options.threads);
            tile.enclosures += cells.size();
            cascade::components(nodes);
            const auto v = marginOf(nodes, grid.n);
            tile.keptBoxes = v.kept;
            tile.grid = std::size_t(grid.n);
            tile.margin = std::size_t(v.margin);
            tile.proved = v.margin >= 1;
            cells = cascade::refine(nodes);
        }
    } catch (const std::runtime_error&) {}   // no a priori enclosure over so wide a range: split it
    if (tile.proved || maxDepth == 0) return {tile};
    const double mid = 0.5 * (lo + hi);
    auto first = certifyIsolation(osc, domain, lo, mid, options, maxDepth - 1);
    const auto second = certifyIsolation(osc, domain, mid, hi, options, maxDepth - 1);
    first.insert(first.end(), second.begin(), second.end());
    return first;
}

std::vector<IsolationTile> certifyIsolationTiles(const DrivenSineOscillator& osc, const numerics::IVec2& domain, double lo, double hi,
                                                 std::size_t tiles, const InvariantGraphOptions& options, const IsolationOptions& iso) {
    if (tiles == 0 || !(lo < hi)) throw std::invalid_argument("cascade isolation: at least one tile over a nonempty range");
    const auto edge = [&](std::size_t k) { return k == tiles ? hi : lo + (hi - lo) * double(k) / double(tiles); };
    const std::size_t batch = std::max<std::size_t>(1, iso.tilesPerEnclosure);
    std::vector<IsolationTile> all;
    for (std::size_t first = 0; first < tiles; first += batch) {
        const std::size_t last = std::min(tiles, first + batch);
        bool any = false;
        for (std::size_t k = first; k < last; ++k) any = any || !(iso.skip && iso.skip(k));
        if (!any) continue;
        FamilyCache cache(osc, edge, first, last, iso.tilesPerEnclosure > 0, iso.familyTolerance);
        for (std::size_t k = first; k < last; ++k) {
            if (iso.skip && iso.skip(k)) continue;
            auto pieces = decide(cache, k, osc, domain, edge(k), edge(k + 1), options, iso, iso.maxDepth, nullptr);
            if (iso.finished) iso.finished(k, pieces);
            all.insert(all.end(), pieces.begin(), pieces.end());
        }
    }
    return all;
}

}  // namespace dynsyslab::core
