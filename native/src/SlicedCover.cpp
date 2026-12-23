// Time-sliced outer cover of the half-period map of the driven pendulum (core/SlicedCover.hpp). The layered graph and its
// refinement follow the Morse-Smale certificate (MorseSmaleGraph.cpp; Dellnitz and Hohmann 1997, Numer. Math. 75:293; Arai,
// Kalies, Kokubu, Mischaikow, Oka and Pilarczyk 2009, SIAM J. Appl. Dyn. Syst. 8:757), its images are Lohner sets (Lohner
// 1987; Zgliczynski 2002, Found. Comput. Math. 2:429), the cones are Newhouse's (2004, Cone-fields, domination, and hyperbolicity)
// in frames pushed along the saddle's orbit, and the Perron bounds are Collatz-Wielandt (Collatz 1942, Math. Z. 48:221;
// Wielandt 1950, Math. Z. 52:642), per strongly connected component (Tarjan 1972, SIAM J. Comput. 1:146).
#include <dynsyslab/core/SlicedCover.hpp>

#include <dynsyslab/core/OuterCover.hpp>
#include <dynsyslab/core/Progress.hpp>

#include "MorseSmaleInternal.hpp"
#include "SlicedCoverGrid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <map>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace detail::sc;
using detail::ms::cones;
constexpr double kInf = std::numeric_limits<double>::infinity();

double powUp(double r, int k) {
    Interval acc(1.0);
    for (int i = 0; i < k; ++i) acc = acc * Interval(r);
    return acc.hi;
}

// Everything that depends on the settings but not on the depth.
struct Setup {
    SlicedCoverSettings s;
    int K{}, L{}, g{};                       // slices of the half period, graph layers, slices per layer
    std::vector<OscillatorBox> boxes;       // the slices of the half period of the oscillator being covered
    std::vector<std::array<double, 2>> bands;
    std::vector<MorseSmaleBlock> sinks;     // in the coordinates of the covered map
    std::vector<FixedPoint> saddles;
    std::vector<std::vector<Mat2>> frames;  // per saddle: M_0 .. M_K
    std::string note;
    bool sinkProved{true};
};

Setup prepare(const SlicedCoverSettings& s) {
    Setup u;
    u.s = s;
    u.K = s.slices;
    u.L = std::max(1, s.layers);
    if (u.K % u.L != 0) throw std::invalid_argument("sliced cover: layers must divide slices");
    u.g = u.K / u.L;
    MorseSmaleSettings ms;
    ms.a = s.a; ms.kappa = s.kappa; ms.omega = s.omega; ms.phase = s.phase;
    ms.stepsPerPeriod = s.stepsPerPeriod; ms.order = s.order;
    DrivenSineOscillator fwd = detail::morseSmaleOscillator(ms, s.beta, s.amplitude);
    DrivenSineOscillator rev = fwd;
    rev.beta = Interval(0.0) - s.beta;      // time reversal tau = T/2 - t
    rev.phase = kPi - s.phase;
    auto slicesOf = [&](const DrivenSineOscillator& o) {
        std::vector<OscillatorBox> b;
        for (int k = 0; k < s.slices; ++k) b.push_back(detail::ms::sliceBox(o, k, 2 * s.slices));
        return b;
    };
    const auto fwdBoxes = slicesOf(fwd);
    u.boxes = s.backward ? slicesOf(rev) : fwdBoxes;
    for (int l = 0; l < u.L; ++l) {   // the forward band at forward time t_k; the reversed flow at tau_k sees t = T/2 - tau_k, x' -> -x'
        const int k = l * u.g;
        if (!s.backward || k == 0) { u.bands.push_back(detail::absorbingBandAt(ms, s.beta, s.amplitude, k, 2 * s.slices)); continue; }
        const auto b = detail::absorbingBandAt(ms, s.beta, s.amplitude, s.slices - k, 2 * s.slices);
        u.bands.push_back({-b[1], -b[0]});
    }
    // Fixed points of Q (from the fixed points of P: Q commutes with P and permutes them), blocks and frames.
    for (const auto& g : periodOneCensus(ms, s.beta.mid(), s.amplitude.mid())) {
        const FixedPoint f = halfFixedPoint(fwdBoxes, g.x);
        if (!f.found) { u.note += "a fixed point of P is not fixed by Q (a twin pair; not handled). "; continue; }
        if (std::getenv("SC_PROGRESS")) std::fprintf(stderr, "fixed point of Q: x (%.6f, %.6f) winding %d multipliers %.6g %.6g %s\n", f.x[0], f.x[1], f.winding, f.mu1, f.mu2, f.real ? "real" : "complex (modulus)");
        const bool sink = !f.real ? f.mu1 < 1 : std::abs(f.mu1) < 1;
        if (sink) {
            if (!s.excludeSinks) continue;
            const auto b = proveHalfSink(fwdBoxes, f, s.sinkRadius);
            if (!b.proved) { u.sinkProved = false; u.note += "sink block failed. "; continue; }
            u.sinks.push_back(s.backward ? mirrored(b) : b);
        } else if (f.real && std::abs(f.mu1) > 1 && std::abs(f.mu2) < 1) {
            FixedPoint h = f;
            if (s.backward) {
                h = halfFixedPoint(u.boxes, {-f.x[0], f.x[1]});
                if (!h.found) { u.note += "fixed point of the reversed map not found. "; continue; }
            }
            u.saddles.push_back(h);
            u.frames.push_back(pushedFrames(u.boxes, h.x, h.frame));
        } else {
            u.note += "a fixed point of Q is not hyperbolic. ";
        }
    }
    return u;
}

}  // namespace

SlicedCoverReport slicedCover(const SlicedCoverSettings& settings) {
    if (settings.slices < 1) throw std::invalid_argument("sliced cover: at least one slice");
    const auto t0 = std::chrono::steady_clock::now();
    SlicedCoverReport r;
    r.slices = settings.slices;
    const SlicedCoverSettings& s0 = settings;
    if (s0.iterate < 1 || (s0.iterate > 1 && s0.layers != 1)) throw std::invalid_argument("sliced cover: iterate > 1 needs one layer");
    const Setup u = prepare(settings);
    r.note = u.note;
    r.sinkProved = u.sinkProved && (!settings.excludeSinks || !u.sinks.empty());
    r.sinkBlocks = int(u.sinks.size());
    const int K = u.L;   // graph layers
    std::vector<Grid> layers(std::size_t(K), Grid{});
    for (int k = 0; k < K; ++k) { layers[std::size_t(k)].x0 = -kPi + settings.gridShift * 2 * kPi / settings.coarseTheta; layers[std::size_t(k)].lo = u.bands[std::size_t(k)][0]; layers[std::size_t(k)].hi = u.bands[std::size_t(k)][1]; }
    SlicedCoverReport best;   // every certified depth is a valid cover; the one with the smallest dimension is reported
    bool haveBest = false;
    std::vector<Node> cur;   // the alive cells of the previous depth (sparse: a cell is (layer, i, j))
    for (int depth = 0; depth <= settings.maxDepth; ++depth) {
        for (auto& g : layers) {
            g.nT = settings.coarseTheta << depth; g.nW = settings.coarseOmega << depth;
            g.hT = 2 * kPi / g.nT; g.hW = (g.hi - g.lo) / g.nW;
        }
        const int nT = layers[0].nT, nW = layers[0].nW;
        // The candidate cells: all of them at depth 0, afterwards the children of the alive cells; layer-0 cells inside a sink block, or
        // meeting none of the kept boxes, hold no point of the traced set.
        std::vector<Node> cells;
        auto accept = [&](int k, int i, int j) {
            if (k == 0) {
                const IVec2 c = layers[0].cell(i, j);
                for (const auto& b : u.sinks) if (detail::cellInBlock(b, c, true)) return;
                if (!settings.keep.empty() && !meetsKept(settings, c)) return;
            }
            cells.push_back({k, i, j});
        };
        if (depth == 0) { for (int k = 0; k < K; ++k) for (int i = 0; i < nT; ++i) for (int j = 0; j < nW; ++j) accept(k, i, j); }
        else for (const Node& p : cur) for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) accept(p.k, 2 * p.i + a, 2 * p.j + b);
        if (cells.size() > std::size_t(settings.maxCellsPerLayer) * std::size_t(K)) { r.note += "refinement stopped: too many cells. "; break; }
        const int n = int(cells.size());
        std::vector<char> alive(std::size_t(n), 1);
        std::vector<LayerCells> layerCells(static_cast<std::size_t>(K));
        auto indexAlive = [&]() {
            for (auto& l : layerCells) { l.index.clear(); l.list.clear(); }
            for (int v = 0; v < n; ++v) if (alive[std::size_t(v)]) {
                auto& l = layerCells[std::size_t(cells[std::size_t(v)].k)];
                l.index.emplace(keyOf(cells[std::size_t(v)].k, cells[std::size_t(v)].i, cells[std::size_t(v)].j), v);
                l.list.push_back(v);
            }
        };
        // Successors of the alive cells under Q^iter, restricted to the alive cells (an invariant set lies in them), then pruning to
        // the cells with a live successor and a live predecessor (both hold on the invariant set). Q^m is covered after Q: the
        // cells that survive the cover of Q are the only ones whose m half periods are computed, which keeps the diverging
        // enclosures of the coarse depths out of the iterate.
        std::vector<std::vector<int>> succ(std::size_t(n), std::vector<int>{});
        r.divergedImages = 0;
        auto computeSuccessors = [&](int iter) {
            indexAlive();
            std::vector<int> buf;
            for (auto& sv : succ) sv.clear();
            for (int v = 0; v < n; ++v) {
                if (!alive[std::size_t(v)]) continue;
                if ((v & 255) == 0 && !ProgressSink::get().poll("sliced_cover", std::size_t(v), std::size_t(n - v), depth, std::size_t(n), 256)) return;
                const int k = cells[std::size_t(v)].k, nextLayer = (k + 1) % K;
                try {
                    LohnerSet img = LohnerSet::box(layers[std::size_t(k)].cell(cells[std::size_t(v)].i, cells[std::size_t(v)].j));
                    for (int h = 0; h < iter; ++h) {   // Q^m: the half period m times, snapped to the grid only at the end
                        for (int q = 0; q < u.g; ++q) img = detail::ms::sliceImage(u.boxes[std::size_t(k * u.g + q)], img);   // the group's slices, one Lohner set
                        if (nextLayer == 0) img = negated(img);   // S = -I closes the half period
                    }
                    bool inSink = false;
                    if (nextLayer == 0) {
                        const auto h = img.hull();
                        for (const auto& b : u.sinks) {
                            const double w = std::round((h[0].mid() - b.center[0]) / (2 * kPi));
                            inSink = inSink || detail::cellInBlock(b, {h[0] - Interval(2 * w) * numerics::piInterval(), h[1]}, true);
                        }
                    }
                    if (inSink) buf.clear(); else targetsSparse(layers[std::size_t(nextLayer)], nextLayer, img, layerCells[std::size_t(nextLayer)], cells, buf);
                } catch (const std::exception&) {   // the enclosure of this cell diverged: every cell of the next layer is a successor (an over-count)
                    if (iter == s0.iterate) ++r.divergedImages;
                    buf = layerCells[std::size_t(nextLayer)].list;
                }
                ++r.images;
                succ[std::size_t(v)] = buf;
            }
        };
        auto pruneAlive = [&]() {
            for (bool changed = true; changed;) {
                changed = false;
                std::vector<int> preds(std::size_t(n), 0);
                for (int v = 0; v < n; ++v) if (alive[std::size_t(v)]) for (const int t : succ[std::size_t(v)]) if (alive[std::size_t(t)]) ++preds[std::size_t(t)];
                for (int v = 0; v < n; ++v) {
                    if (!alive[std::size_t(v)]) continue;
                    bool hasSucc = false;
                    for (const int t : succ[std::size_t(v)]) hasSucc = hasSucc || alive[std::size_t(t)];
                    if (!hasSucc || preds[std::size_t(v)] == 0) { alive[std::size_t(v)] = 0; changed = true; }
                }
            }
        };
        const auto budgetStop = [&] {   // a spent budget leaves partial successor lists: stop before pruning, report unproved
            if (!ProgressSink::get().exhausted()) return false;
            r.budgetExhausted = true; r.certified = false; r.note += "budget exhausted at depth " + std::to_string(depth) + ". ";
            return true;
        };
        computeSuccessors(1);
        if (budgetStop()) break;
        pruneAlive();
        if (s0.iterate > 1) { computeSuccessors(s0.iterate); if (budgetStop()) break; pruneAlive(); }
        std::vector<std::vector<int>> adj(std::size_t(n), std::vector<int>{});
        r.alive = 0;
        cur.clear();
        r.aliveBoxes.clear();
        for (int v = 0; v < n; ++v) {
            if (!alive[std::size_t(v)]) continue;
            ++r.alive;
            cur.push_back(cells[std::size_t(v)]);
            if (cells[std::size_t(v)].k == 0) { const IVec2 cl = layers[0].cell(cells[std::size_t(v)].i, cells[std::size_t(v)].j); r.aliveBoxes.push_back({cl[0].lo, cl[0].hi, cl[1].lo, cl[1].hi}); }
            for (const int t : succ[std::size_t(v)]) if (alive[std::size_t(t)]) adj[std::size_t(v)].push_back(t);
        }
        int count = 0;
        const auto comp = stronglyConnectedComponents(adj, count);
        std::vector<int> compSize(std::size_t(count), 0);
        std::vector<char> nontrivial(std::size_t(count), 0);
        for (int v = 0; v < n; ++v) {
            if (!alive[std::size_t(v)]) continue;
            ++compSize[std::size_t(comp[std::size_t(v)])];
            for (const int t : adj[std::size_t(v)]) if (t == v) nontrivial[std::size_t(comp[std::size_t(v)])] = 1;
        }
        int sccNodes = 0, nComp = 0;
        for (int c = 0; c < count; ++c) { if (compSize[std::size_t(c)] > 1) nontrivial[std::size_t(c)] = 1; if (nontrivial[std::size_t(c)]) { sccNodes += compSize[std::size_t(c)]; ++nComp; } }
        r.depth = depth;
        r.components.clear();
        char line[256];
        std::snprintf(line, sizeof line, "depth %d: %d x %d cells per layer, alive %zu, nontrivial components %d (%d nodes), images %zu, diverged %zu", depth, nT, nW, r.alive, nComp, sccNodes, r.images, r.divergedImages);
        r.log.emplace_back(line);
        if (std::getenv("SC_PROGRESS")) std::fprintf(stderr, "%s\n", line);
        if (nComp == 0) { r.certified = true; r.note += "no recurrent cell remains. "; break; }
        // weights on the nontrivial components
        std::vector<char> inScc(std::size_t(n), 0);
        for (int v = 0; v < n; ++v) if (alive[std::size_t(v)] && nontrivial[std::size_t(comp[std::size_t(v)])]) inScc[std::size_t(v)] = 1;
        OuterCover plain, w;
        plain.out.assign(std::size_t(n), {});
        for (int v = 0; v < n; ++v) if (inScc[std::size_t(v)]) for (const int t : adj[std::size_t(v)]) if (comp[std::size_t(t)] == comp[std::size_t(v)]) plain.out[std::size_t(v)].push_back({t, 1.0});
        const auto counting = weightedSpectralBound(plain, 0.0);
        const bool withCones = sccNodes <= 20000;
        std::vector<double> mu(std::size_t(n), 0.0), best_mu(std::size_t(n), 0.0);   // certified expansion of the source cell: this aspect, best aspect
        w = plain;
        std::vector<double> aspectOf(std::size_t(count), 0.0), lambdaOf(std::size_t(count), 0.0);
        std::vector<char> okOf(std::size_t(count), 0);
        if (withCones) {
            std::map<int, std::vector<int>> nodesOf;
            for (int v = 0; v < n; ++v) if (inScc[std::size_t(v)]) nodesOf[comp[std::size_t(v)]].push_back(v);
            for (const auto& [c, nodes] : nodesOf) {
                // the saddle whose layer-0 point is nearest to the component
                int best = -1;
                double dist = kInf;
                int first0 = -1;   // every cycle passes layer 0, so a nontrivial component has a layer-0 node
                for (const int v : nodes) if (cells[std::size_t(v)].k == 0) { first0 = v; break; }
                if (first0 >= 0) {
                    const IVec2 first = layers[0].cell(cells[std::size_t(first0)].i, cells[std::size_t(first0)].j);
                    for (std::size_t q = 0; q < u.saddles.size(); ++q) {
                        const double dx = std::remainder(first[0].mid() - u.saddles[q].x[0], 2 * kPi), dy = first[1].mid() - u.saddles[q].x[1];
                        if (std::hypot(dx, dy) < dist) { dist = std::hypot(dx, dy); best = int(q); }
                    }
                }
                if (best < 0) continue;
                std::vector<std::vector<IMat2>> A(nodes.size());   // per node, the frame Jacobian of each slice of its group, along its image sets
                bool failed = false;
                try {
                    const auto& M = u.frames[std::size_t(best)];
                    for (std::size_t q = 0; q < nodes.size(); ++q) {
                        const int k = cells[std::size_t(nodes[q])].k;
                        LohnerSet E = LohnerSet::box(layers[std::size_t(k)].cell(cells[std::size_t(nodes[q])].i, cells[std::size_t(nodes[q])].j));
                        for (int h = 0; h < s0.iterate; ++h)
                            for (int j = 0; j < u.g; ++j) {
                                const std::size_t sl = std::size_t(k * u.g + j);
                                A[q].push_back(detail::ms::sliceJacobian(u.boxes[sl], E, M[sl], numerics::inverseEnclosure(M[sl + 1])));
                                E = detail::ms::sliceImage(u.boxes[sl], E);
                                if (j == u.g - 1 && k == u.L - 1) E = negated(E);
                                ++r.jacobians;
                            }
                    }
                } catch (const std::exception&) { failed = true; }
                if (failed) continue;
                for (const double kappa : {1.0, 3.0, 10.0, 30.0, 100.0, 0.3, 0.1, 0.03, 0.01, 300.0, 1000.0}) {
                    bool ok = true;
                    std::vector<double> minMu(std::size_t(K), kInf);
                    for (std::size_t q = 0; q < nodes.size() && ok; ++q) {
                        Interval prod(1.0);   // the expansion of |v_xi| through the group: the product of the slices' (cone invariant in each)
                        for (const auto& Aq : A[q]) {
                            const auto cn = cones(Aq, kappa);
                            ok = ok && cn.unstableInvariant && cn.expansion > 0;
                            if (ok) prod = prod * Interval(cn.expansion);
                        }
                        if (ok) { mu[std::size_t(nodes[q])] = prod.lo; const int k = cells[std::size_t(nodes[q])].k; minMu[std::size_t(k)] = std::min(minMu[std::size_t(k)], prod.lo); }
                    }
                    if (!ok) continue;
                    double lam = 0;
                    for (const double v : minMu) lam += v == kInf ? 0.0 : numerics::log(Interval(v)).lo;
                    if (lam - 1e-12 > lambdaOf[std::size_t(c)] && lam > 1e-9) {   // keep the aspect with the largest certified rate
                        aspectOf[std::size_t(c)] = kappa;
                        lambdaOf[std::size_t(c)] = lam - 1e-12;
                        okOf[std::size_t(c)] = 1;
                        for (const int v : nodes) best_mu[std::size_t(v)] = mu[std::size_t(v)];
                    }
                }
                if (okOf[std::size_t(c)]) for (const int v : nodes) for (auto& e : w.out[std::size_t(v)]) e.contraction = (Interval(1.0) / Interval(best_mu[std::size_t(v)])).hi;
            }
        }
        const auto b1 = weightedSpectralBound(w, 1.0), b2 = weightedSpectralBound(w, 2.0);
        auto radiusOf = [&](const WeightedSpectralBound& b, int c) {   // the component with a node of Tarjan component c
            for (const auto& cb : b.components) if (comp[std::size_t(cb.nodes[0])] == c) return cb.rho;
            return 0.0;
        };
        r.certified = true; r.dimension = r.rho1 = r.rho2 = 0;
        for (const auto& cb : counting.components) {
            const int c = comp[std::size_t(cb.nodes[0])];
            SlicedComponent sc;
            sc.nodes = int(cb.nodes.size());
            sc.thetaLo = sc.omegaLo = kInf; sc.thetaHi = sc.omegaHi = -kInf;
            for (const int v : cb.nodes) {
                sc.cellsLayer0 += cells[std::size_t(v)].k == 0;
                if (cells[std::size_t(v)].k == 0) { const IVec2 cl = layers[0].cell(cells[std::size_t(v)].i, cells[std::size_t(v)].j); sc.thetaLo = std::min(sc.thetaLo, cl[0].lo); sc.thetaHi = std::max(sc.thetaHi, cl[0].hi); sc.omegaLo = std::min(sc.omegaLo, cl[1].lo); sc.omegaHi = std::max(sc.omegaHi, cl[1].hi); }
            }
            sc.rhoCount = powUp(cb.rho, K);   // of Q^m
            const double lambdaM = okOf[std::size_t(c)] ? lambdaOf[std::size_t(c)] : 0.0;   // of Q^m
            sc.rho1 = iterateRootBound(powUp(radiusOf(b1, c), K), s0.iterate);   // per half period: the m-th roots
            sc.rho2 = iterateRootBound(powUp(radiusOf(b2, c), K), s0.iterate);
            sc.lambda = lambdaM / s0.iterate;
            sc.coneAspect = aspectOf[std::size_t(c)];
            sc.certified = sc.rhoCount <= 1.0 + 1e-12 ? okOf[std::size_t(c)] != 0 : lambdaM > 0;
            // a component with rho_0 <= 1 needs no rate for the dimension, but its Moran sums use the weights, so it needs the cones
            sc.dimension = sc.rhoCount <= 1.0 + 1e-12 ? 0.0 : (lambdaM > 0 ? boxDimensionBound(sc.rhoCount, lambdaM) : kInf);
            r.certified = r.certified && sc.certified;
            r.dimension = std::max(r.dimension, sc.dimension);
            r.rho1 = std::max(r.rho1, sc.rho1);
            r.rho2 = std::max(r.rho2, sc.rho2);
            r.components.push_back(sc);
        }
        if (std::getenv("SC_DUMP")) {   // diagnostic: the cells of each nontrivial component, per layer, as (i, j) grid indices
            for (const auto& cb : counting.components) {
                std::fprintf(stderr, "component of %zu nodes (grid %d x %d):", cb.nodes.size(), nT, nW);
                for (const int v : cb.nodes) std::fprintf(stderr, " L%d(%d,%d)", cells[std::size_t(v)].k, cells[std::size_t(v)].i, cells[std::size_t(v)].j);
                std::fprintf(stderr, "\n");
            }
        }
        std::snprintf(line, sizeof line, "  components %zu, certified %d, d<= %.4g, rho1 %.4g, rho2 %.4g", r.components.size(), int(r.certified), r.dimension, r.rho1, r.rho2);
        r.log.emplace_back(line);
        if (std::getenv("SC_PROGRESS")) std::fprintf(stderr, "%s\n", line);
        if (r.certified && r.sinkProved && (!haveBest || r.dimension < best.dimension)) { best = r; haveBest = true; }
        if (r.certified && r.sinkProved && r.dimension <= settings.targetDimension && r.rho1 < 1.0 && r.rho2 < 1.0) break;   // good enough: stop refining
    }
    r.certified = r.certified && r.sinkProved;
    if (haveBest && r.certified && best.dimension < r.dimension) {   // a coarser depth bounded the dimension more tightly: report it (log and counts are the whole run's)
        best.log = r.log; best.note = r.note; best.images = r.images; best.jacobians = r.jacobians; best.certified = true;
        r = best;
        r.log.push_back("reported: the depth with the smallest certified dimension");
    }
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return r;
}

SlicedVerdict slicedVerdict(const SlicedCoverReport& f, const SlicedCoverReport& b) {
    SlicedVerdict v;
    v.dUnstable = f.dimension;
    v.dStable = b.dimension;
    const auto sum = dimensionSumCondition(f.dimension, b.dimension);
    v.sum = sum.sum;
    v.margin = sum.margin;
    v.w1Certified = f.certified && b.certified && sum.holds;
    v.rho1 = f.rho1;
    v.rho2 = f.rho2;
    v.Lambda = f.rho2 > 0 ? std::min(2.0, std::pow(f.rho2, -0.25)) : 2.0;
    v.lambdaSquaredRho2 = (Interval(v.Lambda) * Interval(v.Lambda) * Interval(f.rho2)).hi;
    v.w2Certified = f.certified && v.rho1 < 1.0 && v.lambdaSquaredRho2 < 1.0 && v.Lambda > 1.0;
    return v;
}

}  // namespace dynsyslab::core
