// The global part of the Morse-Smale certificate (MorseSmaleCertificate.hpp): an outer approximation of the period map on
// cells of the absorbing annulus over a whole parameter box (Dellnitz & Hohmann 1997, Numer. Math. 75:293, subdivision
// algorithm; Arai, Kalies, Kokubu, Mischaikow, Oka & Pilarczyk 2009, SIAM J. Appl. Dyn. Syst. 8:757, Morse graphs over
// parameter boxes), and the box driver. The graph criterion and its proof: research/pendulum-atlas/MORSE-SMALE.md, section 3.
#include <dynsyslab/core/MorseSmaleCertificate.hpp>
#include <dynsyslab/core/OuterCover.hpp>
#include <dynsyslab/core/Progress.hpp>
#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <chrono>
#include <cmath>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IVec2;
constexpr double kPi = 3.141592653589793;

struct Grid {
    int nT{}, nW{};
    double lo{}, hi{}, hT{}, hW{};
    [[nodiscard]] IVec2 cell(int id) const {
        const int i = id / nW, j = id % nW;
        return {Interval(-kPi + i * hT, -kPi + (i + 1) * hT), Interval(lo + j * hW, lo + (j + 1) * hW)};
    }
};

// Cells met by a Lohner set: the hull picks candidates (with the angle unwrapped), the set's own frame rejects the cells it
// separates (an outer enclosure of the cell in the frame coordinates disjoint from the radius box).
void targets(const Grid& g, const LohnerSet& img, std::vector<int>& out) {
    out.clear();
    const IVec2 h = img.hull();
    const int j0 = std::max(0, int(std::floor((h[1].lo - g.lo) / g.hW))), j1 = std::min(g.nW - 1, int(std::floor((h[1].hi - g.lo) / g.hW)));
    if (j0 > j1) return;
    long long i0 = (long long)std::floor((h[0].lo + kPi) / g.hT), i1 = (long long)std::floor((h[0].hi + kPi) / g.hT);
    const bool all = i1 - i0 + 1 >= g.nT;
    if (all) { i0 = 0; i1 = g.nT - 1; }
    const numerics::IMat2 QT{Interval(img.basis[0]), Interval(img.basis[2]), Interval(img.basis[1]), Interval(img.basis[3])};
    for (long long k = i0; k <= i1; ++k) {
        const int i = int(((k % g.nT) + g.nT) % g.nT);
        for (int j = j0; j <= j1; ++j) {
            bool hit = all;
            if (!all) {
                const IVec2 c{Interval(-kPi + double(k) * g.hT, -kPi + double(k + 1) * g.hT) - Interval(img.center[0]),
                              Interval(g.lo + j * g.hW, g.lo + (j + 1) * g.hW) - Interval(img.center[1])};
                const IVec2 y = numerics::multiply(QT, c);   // Q orthonormal: Q^-1 = Q^T (up to rounding; QT is a point matrix)
                // Allow for Q being orthonormal only up to rounding: inflate the comparison slightly.
                const double slack = 1e-12 * (1 + std::abs(y[0].lo) + std::abs(y[1].lo));
                hit = !(y[0].hi < img.radius[0].lo - slack || y[0].lo > img.radius[0].hi + slack ||
                        y[1].hi < img.radius[1].lo - slack || y[1].lo > img.radius[1].hi + slack);
            }
            if (hit) out.push_back(i * g.nW + j);
        }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
}

struct GraphOutcome { bool proved{}, enclosureFailed{}, budgetExhausted{}; std::size_t alive{}, images{}; int badCycles{}, badPaths{}; };

// One depth of the layered graph: layer k holds the cells at the start of time slice k, and slice k maps layer k into layer
// k + 1 (mod K). After pruning, the criterion of MORSE-SMALE.md (section 3, graph form (G')): every nontrivial strongly
// connected component has all its layer-0 cells inside one isolating block, and no path joins two distinct nontrivial
// components. (An orbit with its whole orbit in N then has its forward and backward tails in nontrivial components, which
// must coincide, so the whole orbit stays in one block.)
GraphOutcome checkDepth(const DrivenSineOscillator& osc, const std::vector<Grid>& grids, std::vector<char>& alive,
                        const std::vector<MorseSmaleBlock>& isolating, const std::vector<const MorseSmaleBlock*>& sinks) {
    GraphOutcome out;
    const int K = int(grids.size()), m = grids[0].nT * grids[0].nW, n = K * m;
    std::vector<std::vector<int>> succ(static_cast<std::size_t>(n));
    std::vector<int> buf;
    std::vector<OscillatorBox> boxes;
    for (int k = 0; k < K; ++k) boxes.push_back(detail::ms::sliceBox(osc, k, K));
    for (int v = 0; v < n; ++v) {
        if (!alive[std::size_t(v)]) continue;
        if ((v & 255) == 0 && !ProgressSink::get().poll("morse_smale", out.images, std::size_t(n - v), -1, std::size_t(n), 256)) {
            out.budgetExhausted = true;
            return out;
        }
        const int k = v / m, id = v % m, next = (k + 1) % K;
        try {
            const LohnerSet image = detail::ms::sliceImage(boxes[std::size_t(k)], LohnerSet::box(grids[std::size_t(k)].cell(id)));
            // An image inside the interior of a sink block has no successor in N = A \ int(sinks) (sinks live in layer 0).
            bool inSink = false;
            if (next == 0) {
                const auto h = image.hull();
                for (const auto* b : sinks) {
                    const double w = std::round((h[0].mid() - b->center[0]) / (2 * kPi));
                    inSink = inSink || detail::cellInBlock(*b, {h[0] - Interval(2 * w) * numerics::piInterval(), h[1]}, true);
                }
            }
            if (inSink) buf.clear();
            else targets(grids[std::size_t(next)], image, buf);
        } catch (const std::exception&) { out.enclosureFailed = true; return out; }
        ++out.images;
        for (const int t : buf)
            if (alive[std::size_t(next * m + t)]) succ[std::size_t(v)].push_back(next * m + t);
    }
    // Prune to cells with a live successor and a live predecessor (both hold on the invariant set).
    for (bool changed = true; changed;) {
        changed = false;
        std::vector<int> preds(std::size_t(n), 0);
        for (int v = 0; v < n; ++v)
            if (alive[std::size_t(v)])
                for (const int t : succ[std::size_t(v)])
                    if (alive[std::size_t(t)]) ++preds[std::size_t(t)];
        for (int v = 0; v < n; ++v) {
            if (!alive[std::size_t(v)]) continue;
            bool hasSucc = false;
            for (const int t : succ[std::size_t(v)]) hasSucc = hasSucc || alive[std::size_t(t)];
            if (!hasSucc || preds[std::size_t(v)] == 0) { alive[std::size_t(v)] = 0; changed = true; }
        }
    }
    std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
    for (int v = 0; v < n; ++v) {
        if (!alive[std::size_t(v)]) continue;
        ++out.alive;
        for (const int t : succ[std::size_t(v)])
            if (alive[std::size_t(t)]) adj[std::size_t(v)].push_back(t);
    }
    int count = 0;
    const auto comp = stronglyConnectedComponents(adj, count);   // core/OuterCover.hpp
    std::vector<int> size(std::size_t(count), 0), block(std::size_t(count), -1);
    std::vector<char> nontrivial(std::size_t(count), 0), bad(std::size_t(count), 0);
    for (int v = 0; v < n; ++v) {
        if (!alive[std::size_t(v)]) continue;
        const int c = comp[std::size_t(v)];
        ++size[std::size_t(c)];
        for (const int t : adj[std::size_t(v)]) if (t == v) nontrivial[std::size_t(c)] = 1;
    }
    for (int c = 0; c < count; ++c) if (size[std::size_t(c)] > 1) nontrivial[std::size_t(c)] = 1;
    for (int v = 0; v < m; ++v) {   // layer-0 cells
        if (!alive[std::size_t(v)]) continue;
        const int c = comp[std::size_t(v)];
        if (!nontrivial[std::size_t(c)]) continue;
        int found = -1;
        for (std::size_t b = 0; b < isolating.size() && found < 0; ++b)
            if (detail::cellInBlock(isolating[b], grids[0].cell(v), false)) found = int(b);
        if (found < 0 || (block[std::size_t(c)] >= 0 && block[std::size_t(c)] != found)) bad[std::size_t(c)] = 1;
        else block[std::size_t(c)] = found;
    }
    for (int c = 0; c < count; ++c)
        if (nontrivial[std::size_t(c)] && (bad[std::size_t(c)] || block[std::size_t(c)] < 0)) {
            ++out.badCycles;
            if (std::getenv("MS_DEBUG")) {   // where the stray component lies: its cells per layer, and the hull of layer 0
                std::vector<int> perLayer(std::size_t(K), 0);
                double t0 = 1e300, t1 = -1e300, w0 = 1e300, w1 = -1e300;
                for (int v = 0; v < n; ++v) {
                    if (!alive[std::size_t(v)] || comp[std::size_t(v)] != c) continue;
                    ++perLayer[std::size_t(v / m)];
                    if (v < m) {
                        const IVec2 cl = grids[0].cell(v);
                        std::fprintf(stderr, "stray %d layer-0 cell [%g,%g]x[%g,%g]\n", c, cl[0].lo, cl[0].hi, cl[1].lo, cl[1].hi);
                        t0 = std::min(t0, cl[0].lo); t1 = std::max(t1, cl[0].hi); w0 = std::min(w0, cl[1].lo); w1 = std::max(w1, cl[1].hi);
                    }
                }
                std::fprintf(stderr, "stray component %d: cells per layer", c);
                for (const int q : perLayer) std::fprintf(stderr, " %d", q);
                std::fprintf(stderr, "; layer-0 hull [%g,%g]x[%g,%g]\n", t0, t1, w0, w1);
            }
        }
    // No path between two distinct nontrivial components, except inside one isolating block. Two nontrivial components with
    // all their layer-0 cells in the same block b, joined by a path whose cells all lie in b (layer 0), are one recurrent piece
    // of that block: the graph of the first release contracted the cells of b to one node, so such a path was never a
    // connection. A path that leaves b, or reaches another block or a stray component, is a connection and counts.
    // (With slices, a cell of a later layer is never taken as inside b, so the check stays at its strict form there.)
    auto inBlock = [&](int v, int b) { return b >= 0 && v < m && detail::cellInBlock(isolating[std::size_t(b)], grids[0].cell(v), false); };
    for (int c = 0; c < count; ++c) {
        if (!nontrivial[std::size_t(c)]) continue;
        const int b = block[std::size_t(c)];
        std::vector<unsigned char> seen(std::size_t(n), 0);   // bit 1: reached inside b, bit 2: reached after leaving b
        std::vector<std::pair<int, bool>> todo;               // (cell, has left b)
        for (int v = 0; v < n; ++v)
            if (alive[std::size_t(v)] && comp[std::size_t(v)] == c) todo.push_back({v, false});
        bool bad = false;
        while (!todo.empty() && !bad) {
            const auto [v, left] = todo.back();
            todo.pop_back();
            for (const int t : adj[std::size_t(v)]) {
                const int ct = comp[std::size_t(t)];
                const bool tLeft = left || !(ct == c || nontrivial[std::size_t(ct)] ? block[std::size_t(ct)] == b && b >= 0 : inBlock(t, b));
                if (ct == c && !tLeft) continue;
                if (ct != c && nontrivial[std::size_t(ct)] && (tLeft || b < 0 || block[std::size_t(ct)] != b)) { bad = true; break; }
                if (ct == c) { bad = true; break; }   // back into c after leaving b: a cycle outside the block
                const unsigned char bit = tLeft ? 2 : 1;
                if (seen[std::size_t(t)] & bit) continue;
                seen[std::size_t(t)] |= bit;
                todo.push_back({t, tLeft});
            }
        }
        if (bad) ++out.badPaths;
    }
    out.proved = out.badCycles == 0 && out.badPaths == 0;
    return out;
}

bool hyperbolicGuess(const FixedPointGuess& g, double m) {
    if (g.complex) return std::hypot(g.mu1, g.mu2) < 1 - m;
    return std::abs(std::abs(g.mu1) - 1) > m && std::abs(std::abs(g.mu2) - 1) > m;
}
bool sinkGuess(const FixedPointGuess& g) { return g.complex || (std::abs(g.mu1) < 1 && std::abs(g.mu2) < 1); }

// Blocks for one census; a nearly degenerate pair becomes one fold block.
bool buildBlocks(const MorseSmaleSettings& s, const DrivenSineOscillator& osc, const std::vector<FixedPointGuess>& census,
                 std::vector<MorseSmaleBlock>& blocks, std::string& failure) {
    std::vector<char> used(census.size(), 0);
    for (std::size_t i = 0; i < census.size(); ++i) {
        if (used[i] || hyperbolicGuess(census[i], s.hyperbolicMargin)) continue;
        if (!s.foldBlocks || census[i].complex || std::abs(census[i].mu1 - 1) > s.hyperbolicMargin) {
            failure = "non-hyperbolic fixed point (not a +1 fold)";
            return false;
        }
        // Partner: the nearest other fixed point of the same winding with its weak multiplier near 1.
        std::size_t best = census.size();
        double dist = 1e300;
        for (std::size_t j = 0; j < census.size(); ++j) {
            if (j == i || used[j] || census[j].complex || census[j].winding != census[i].winding) continue;
            if (std::abs(census[j].mu1 - 1) > 5 * s.hyperbolicMargin) continue;
            const double d = std::hypot(census[i].x[0] - census[j].x[0], census[i].x[1] - census[j].x[1]);
            if (d < dist) { dist = d; best = j; }
        }
        std::vector<FixedPointGuess> pair{census[i]};
        if (best < census.size()) pair.push_back(census[best]);
        auto b = detail::proveCenter(osc, s, pair, s.foldRadius, 2);
        // A symmetric pitchfork: three nearly degenerate fixed points close together; a center block of order 3.
        std::vector<std::size_t> triple{i};
        if (!b.proved) {
            std::vector<std::pair<double, std::size_t>> near;
            for (std::size_t j = 0; j < census.size(); ++j) {
                if (j == i || used[j] || census[j].complex || census[j].winding != census[i].winding) continue;
                if (std::abs(census[j].mu1 - 1) > 5 * s.hyperbolicMargin) continue;
                near.push_back({std::hypot(census[i].x[0] - census[j].x[0], census[i].x[1] - census[j].x[1]), j});
            }
            std::sort(near.begin(), near.end());
            if (near.size() >= 2 && near[1].first < 4 * s.foldRadius) {
                triple = {i, near[0].second, near[1].second};
                auto c = detail::proveCenter(osc, s, {census[i], census[near[0].second], census[near[1].second]}, s.foldRadius, 3);
                if (c.proved) {
                    for (const auto t : triple) used[t] = 1;
                    blocks.push_back(c);
                    continue;
                }
            }
        }
        if (!b.proved) {
            // Fall back to separate sink and saddle blocks when both points are hyperbolic at all.
            const bool separable = hyperbolicGuess(census[i], 1e-3) && (best == census.size() || hyperbolicGuess(census[best], 1e-3));
            if (separable) continue;
            failure = "fold block failed";
            return false;
        }
        used[i] = 1;
        if (best < census.size()) used[best] = 1;
        blocks.push_back(b);
    }
    for (std::size_t i = 0; i < census.size(); ++i) {
        if (used[i]) continue;
        // Sinks: the whole-period block first (its single contraction is the strongest test); the sliced form as a fallback.
        auto b = sinkGuess(census[i]) ? detail::proveSink(osc, census[i], s.sinkRadius)
                 : s.slices > 1        ? detail::proveSaddleSliced(osc, census[i], s.saddleRadius, s.slices)
                                       : detail::proveSaddle(osc, census[i], s.saddleRadius);
        if (!b.proved && b.kind == "sink") {
            auto moving = detail::proveSinkMoving(osc, census[i], s.sinkRadius, std::max(1, s.slices));
            if (moving.proved) b = moving;
        }
        if (!b.proved && b.kind == "sink" && s.slices > 1) {
            auto sliced = detail::proveSinkSliced(osc, census[i], s.sinkRadius, s.slices);
            if (sliced.proved) b = sliced;
        }
        if (!b.proved) { failure = b.kind + " block failed"; blocks.push_back(b); return false; }
        blocks.push_back(b);
    }
    return true;
}

void attempt(const MorseSmaleSettings& s, const DrivenSineOscillator& osc, const std::vector<FixedPointGuess>& census,
             MorseSmaleBoxResult& r) {
    r.blocks.clear();
    r.failure.clear();
    if (!buildBlocks(s, osc, census, r.blocks, r.failure)) return;
    std::vector<MorseSmaleBlock> isolating;
    std::vector<const MorseSmaleBlock*> sinks;
    r.sinks = r.saddles = 0;
    bool fold = false;
    for (const auto& b : r.blocks) {
        if (b.kind == "sink") { sinks.push_back(&b); ++r.sinks; }
        else { isolating.push_back(b); ++r.saddles; fold = fold || b.kind == "fold" || b.kind == "pitchfork"; }
    }
    const int K = std::max(1, s.slices);
    std::vector<Grid> grids(static_cast<std::size_t>(K));
    for (int k = 0; k < K; ++k) {
        const auto band = detail::absorbingBandAt(s, osc.beta, osc.amplitude, k, K);
        grids[std::size_t(k)].lo = band[0];
        grids[std::size_t(k)].hi = band[1];
    }
    std::vector<char> alive;
    for (int depth = 0; depth <= s.maxDepth; ++depth) {
        int m = 0, mParent = 0, nWParent = 0;
        for (auto& g : grids) {
            nWParent = g.nW;
            mParent = g.nT * g.nW;
            g.nT = s.coarseTheta << depth;
            g.nW = s.coarseOmega << depth;
            g.hT = 2 * kPi / g.nT;
            g.hW = (g.hi - g.lo) / g.nW;
            m = g.nT * g.nW;
        }
        std::vector<char> next(std::size_t(K * m), 0);
        for (int k = 0; k < K; ++k)
            for (int id = 0; id < m; ++id) {
                const int i = id / grids[0].nW, j = id % grids[0].nW;
                const bool parent = depth == 0 || alive[std::size_t(k * mParent + (i / 2) * nWParent + j / 2)];
                if (!parent) continue;
                bool inSink = false;
                if (k == 0)
                    for (const auto* b : sinks) inSink = inSink || detail::cellInBlock(*b, grids[0].cell(id), true);
                next[std::size_t(k * m + id)] = !inSink;
            }
        alive.swap(next);
        const auto o = checkDepth(osc, grids, alive, isolating, sinks);
        r.images += o.images;
        r.cells = o.alive;
        r.depth = depth;
        if (o.budgetExhausted) { r.failure = "budget exhausted"; return; }
        if (o.proved) {
            if (fold) r.foldProved = true;
            else r.proved = true;
            r.failure.clear();
            return;
        }
        r.failure = o.enclosureFailed ? "cell enclosure failed" :
                    "graph: " + std::to_string(o.badCycles) + " cycles outside blocks, " + std::to_string(o.badPaths) + " paths between blocks";
    }
}
}  // namespace

MorseSmaleBoxResult certifyMorseSmaleBox(const MorseSmaleSettings& requested, Interval beta, Interval amplitude) {
    const auto t0 = std::chrono::steady_clock::now();
    MorseSmaleSettings s = requested;
    if (s.halfPeriod) s.foldBlocks = false;   // fold and pitchfork blocks are built for the multiplier +1 of P only
    MorseSmaleBoxResult r;
    r.halfPeriod = s.halfPeriod;
    r.beta = beta;
    r.amplitude = amplitude;
    const auto band = detail::absorbingBand(s, beta, amplitude);
    r.omegaLow = band[0];
    r.omegaHigh = band[1];
    const auto osc = detail::morseSmaleOscillator(s, beta, amplitude);
    attempt(s, osc, periodOneCensus(s, beta.mid(), amplitude.mid()), r);
    // A fold box whose centre lies on the side without the pair: retry with a corner's census.
    if (!r.proved && !r.foldProved && s.foldBlocks) {
        for (const double bb : {beta.lo, beta.hi}) {
            for (const double aa : {amplitude.lo, amplitude.hi}) {
                const auto census = periodOneCensus(s, bb, aa);
                bool pair = false;
                for (const auto& c : census) pair = pair || (!c.complex && std::abs(c.mu1 - 1) < s.hyperbolicMargin);
                if (!pair) continue;
                MorseSmaleBoxResult retry = r;
                retry.images = 0;
                attempt(s, osc, census, retry);
                r.images += retry.images;
                if (retry.proved || retry.foldProved) { retry.images = r.images; r = retry; break; }
            }
            if (r.proved || r.foldProved) break;
        }
    }
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return r;
}

}  // namespace dynsyslab::core
