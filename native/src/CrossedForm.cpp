// Crossed-form constants of covering relations (CrossedForm.hpp): Moser 1973, ch. III; Zgliczynski 2009, J. Differential
// Equations 246:1774. Interval Jacobians from Lohner's method (Lohner 1987; ValidatedOscillator.hpp).
#include <dynsyslab/core/CrossedForm.hpp>
#include <dynsyslab/core/Progress.hpp>

#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::IMat2;
using numerics::Interval;
using numerics::IVec2;
using numerics::Mat2;

IMat2 interval(const Mat2& m) { return {Interval(m[0]), Interval(m[1]), Interval(m[2]), Interval(m[3])}; }
Interval twoPi() { return Interval(2) * numerics::piInterval(); }

// The piece [u0, u1] x [s0, s1] of h-set n (its own coordinates) as a Lohner set that contains it exactly: centre in double,
// radius M^{-1}(c - centre) + the half-widths, enclosed (as edgePiece in CoveringRelations.cpp).
LohnerSet piece(const HSet& n, double u0, double u1, double s0, double s1) {
    const double um = 0.5 * (u0 + u1), sm = 0.5 * (s0 + s1);
    LohnerSet s;
    s.center = {n.center[0] + n.frame[0] * um + n.frame[1] * sm, n.center[1] + n.frame[2] * um + n.frame[3] * sm};
    s.basis = n.frame;
    const IMat2 inv = numerics::inverseEnclosure(n.frame);
    const IVec2 back = numerics::multiply(inv, IVec2{Interval(n.center[0]) - Interval(s.center[0]), Interval(n.center[1]) - Interval(s.center[1])});
    s.radius = {back[0] + Interval(u0, u1), back[1] + Interval(s0, s1)};
    return s;
}

struct Box { double u0, u1, s0, s1; std::size_t depth; };
}  // namespace

ValidatedJacobianMap henonJacobianMap(Interval a, Interval b, std::size_t iterate) {
    return [a, b, iterate](const LohnerSet& start) {
        JacobianEnclosure e;
        e.image = start;
        e.jacobian = {Interval(1), Interval(0), Interval(0), Interval(1)};
        for (std::size_t i = 0; i < iterate; ++i) {
            const IVec2 x = e.image.hull();
            const Interval c0(e.image.center[0]), c1(e.image.center[1]);
            const IVec2 fc{Interval(1) + c1 - a * c0 * c0, b * c0};
            const IMat2 jac{Interval(-2) * a * x[0], Interval(1), b, Interval(0)};
            e.image = lohnerImage(e.image, fc, jac);
            e.jacobian = numerics::multiply(jac, e.jacobian);
        }
        return e;
    };
}

ValidatedJacobianMap oscillatorJacobianMap(const DrivenSineOscillator& osc, std::size_t iterate) {
    return [osc, iterate](const LohnerSet& start) {
        JacobianEnclosure e;
        e.image = start;
        e.jacobian = {Interval(1), Interval(0), Interval(0), Interval(1)};
        for (std::size_t i = 0; i < iterate; ++i) {
            const auto p = enclosePeriod(osc, e.image, true);
            e.image = p.image;
            e.jacobian = numerics::multiply(p.derivative, e.jacobian);
        }
        return e;
    };
}

CrossedFormCertificate certifyCrossedForm(const ValidatedJacobianMap& f, const std::vector<HSet>& sets,
                                          const std::vector<HorseshoeEdge>& edges, double anglePeriod,
                                          const CrossedFormOptions& o) {
    CrossedFormCertificate out;
    for (const auto& e : edges) {
        if (e.from >= sets.size() || e.to >= sets.size()) throw std::invalid_argument("crossed form: edge index out of range");
        if (e.winding != 0 && !(anglePeriod > 0)) throw std::invalid_argument("crossed form: a winding needs an angle");
        out.edges.push_back({e.from, e.to, e.winding, 0, 0, 0, std::numeric_limits<double>::infinity(), 0, true, ""});
    }
    std::vector<std::vector<std::size_t>> edgesOf(sets.size());
    for (std::size_t k = 0; k < edges.size(); ++k) edgesOf[edges[k].from].push_back(k);
    const std::size_t nu = std::max<std::size_t>(1, o.gridU), ns = std::max<std::size_t>(1, o.gridS);
    // What one piece says about one relation: 0 the image misses the target, 1 the bounds hold, 2 they fail on this piece.
    struct Eval { int status{}; double lipP{}, lipQ{}, minA{}; int sign{}; double score{}; std::string why; };
    auto evaluate = [&](const JacobianEnclosure& enc, std::size_t k) {
        Eval r;
        const auto& src = sets[edges[k].from];
        const auto& t = sets[edges[k].to];
        const Interval shift = Interval(double(edges[k].winding)) * twoPi();
        const IVec2 z = targetCoordinates(t, enc.image, shift);
        if (z[0].hi < -1 || z[0].lo > 1 || z[1].hi < -1 || z[1].lo > 1) return r;   // misses N_b
        const IMat2 J = numerics::multiply(numerics::multiply(numerics::inverseEnclosure(t.frame), enc.jacobian), interval(src.frame));
        const Interval A = J[0], B = J[1], C = J[2], D = J[3];
        char text[160];
        if (A.lo <= 0 && A.hi >= 0) {
            std::snprintf(text, sizeof text, "A in [%.3g, %.3g] contains 0", A.lo, A.hi);
            r.why = text; r.status = 2; r.score = 1e300; return r;
        }
        const Interval invA = Interval(1) / A;
        const double lipP = numerics::roundUp(invA.mag() + (B * invA).mag());
        const double lipQ = numerics::roundUp((C * invA).mag() + (D - B * C * invA).mag());
        r.score = std::max(lipP, lipQ);
        if (!(lipP < 1) || !(lipQ < 1)) {
            std::snprintf(text, sizeof text, "lip_P <= %.3g, lip_Q <= %.3g (|C/A| <= %.3g)", lipP, lipQ, (C * invA).mag());
            r.why = text; r.status = 2; return r;
        }
        r.status = 1; r.lipP = lipP; r.lipQ = lipQ; r.minA = std::min(std::abs(A.lo), std::abs(A.hi)); r.sign = A.lo > 0 ? 1 : -1;
        return r;
    };
    // The finest piece (depth maxDepth) at the centre of a box.
    auto finest = [&](std::size_t source, const Box& b) {
        const double g = std::ldexp(1.0, -int(std::min<std::size_t>(o.maxDepth - std::min(o.maxDepth, b.depth), 60)));
        const double hu = 0.5 * (b.u1 - b.u0) * g, hs = o.splitS ? 0.5 * (b.s1 - b.s0) * g : 0.5 * (b.s1 - b.s0);
        const double um = 0.5 * (b.u0 + b.u1), sm = 0.5 * (b.s0 + b.s1);
        return piece(sets[source], um - hu, um + hu, sm - hs, sm + hs);
    };
    std::vector<std::size_t> order;
    for (std::size_t source = 0; source < sets.size(); ++source) if (!edgesOf[source].empty()) order.push_back(source);
    if (o.worstFirst && order.size() > 1) {   // the source whose centre piece looks worst first: its failure ends the run early
        std::vector<double> score(sets.size(), 0);
        for (const std::size_t source : order) {
            ++out.probes;
            try {
                const auto enc = f(finest(source, {-1, 1, -1, 1, 0}));
                for (const std::size_t k : edgesOf[source]) score[source] = std::max(score[source], evaluate(enc, k).score);
            } catch (const std::exception&) { score[source] = 1e308; }
        }
        std::stable_sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) { return score[x] > score[y]; });
    }
    ProgressSink& sink = ProgressSink::get();
    std::string halt;   // non-empty: stop; relations not finished are failed with this text
    auto failAlive = [&](const std::vector<std::size_t>& mine, const std::string& why) {
        for (const std::size_t k : mine) if (out.edges[k].proved) { out.edges[k].proved = false; out.edges[k].failure = why; }
    };
    for (const std::size_t source : order) {
        const auto& mine = edgesOf[source];
        if (!halt.empty()) { failAlive(mine, halt); out.notAttempted += mine.size(); continue; }
        std::vector<Box> stack;
        for (std::size_t i = 0; i < nu; ++i)
            for (std::size_t j = 0; j < ns; ++j)
                stack.push_back({-1 + 2 * double(i) / double(nu), -1 + 2 * double(i + 1) / double(nu),
                                 -1 + 2 * double(j) / double(ns), -1 + 2 * double(j + 1) / double(ns), 0});
        std::size_t used = 0;
        const auto alive = [&] { for (const std::size_t k : mine) if (out.edges[k].proved) return true; return false; };
        while (!stack.empty()) {
            if (o.failFast && !alive()) break;   // every relation of this source is decided (failed)
            if (!sink.poll("crossed_form", used, stack.size(), int(stack.back().depth), 0, 1, "source")) {
                halt = "budget exhausted"; out.budgetExhausted = true; failAlive(mine, halt); break;
            }
            const Box b = stack.back(); stack.pop_back();
            const bool canSplit = b.depth < o.maxDepth && used + 4 <= o.maxPieces;
            auto split = [&] {
                const double um = 0.5 * (b.u0 + b.u1), sm = 0.5 * (b.s0 + b.s1);
                if (!o.splitS) {
                    stack.push_back({b.u0, um, b.s0, b.s1, b.depth + 1}); stack.push_back({um, b.u1, b.s0, b.s1, b.depth + 1});
                    return;
                }
                stack.push_back({b.u0, um, b.s0, sm, b.depth + 1}); stack.push_back({um, b.u1, b.s0, sm, b.depth + 1});
                stack.push_back({b.u0, um, sm, b.s1, b.depth + 1}); stack.push_back({um, b.u1, sm, b.s1, b.depth + 1});
            };
            JacobianEnclosure enc;
            ++used; ++out.enclosures;
            try {
                enc = f(piece(sets[source], b.u0, b.u1, b.s0, b.s1));
            } catch (const std::exception& ex) {
                std::string what = ex.what();
                bool give = !canSplit;
                if (canSplit && o.failFast) {   // the finest piece is the best case below this one: if it throws too, stop
                    ++out.probes;
                    try { (void)f(finest(source, b)); } catch (const std::exception& e2) { give = true; what = std::string(e2.what()) + " (at the finest piece)"; }
                }
                if (give) failAlive(mine, "enclosure failed: " + what); else split();
                continue;
            }
            std::vector<Eval> ev(mine.size());
            bool anyFail = false;
            for (std::size_t r = 0; r < mine.size(); ++r) {
                if (!out.edges[mine[r]].proved) continue;
                ev[r] = evaluate(enc, mine[r]);
                anyFail = anyFail || ev[r].status == 2;
            }
            if (anyFail && canSplit) {
                if (o.failFast) {   // a relation that fails at the finest piece of this centre fails
                    ++out.probes;
                    try {
                        const auto fine = f(finest(source, b));
                        for (std::size_t r = 0; r < mine.size(); ++r) {
                            if (ev[r].status != 2) continue;
                            const Eval p = evaluate(fine, mine[r]);
                            if (p.status == 2) { out.edges[mine[r]].proved = false; out.edges[mine[r]].failure = "at the finest piece: " + p.why; }
                        }
                    } catch (const std::exception& e2) {
                        for (std::size_t r = 0; r < mine.size(); ++r)
                            if (ev[r].status == 2) { out.edges[mine[r]].proved = false; out.edges[mine[r]].failure = std::string("enclosure failed at the finest piece: ") + e2.what(); }
                    }
                }
                split();   // split even when a relation was abandoned: the others keep exactly the pieces they would have had
                continue;
            }
            for (std::size_t r = 0; r < mine.size(); ++r) {
                auto& e = out.edges[mine[r]];
                if (ev[r].status == 2) { e.proved = false; e.failure = "at the finest piece: " + ev[r].why; continue; }
                if (ev[r].status != 1) continue;
                e.lipP = std::max(e.lipP, ev[r].lipP);
                e.lipQ = std::max(e.lipQ, ev[r].lipQ);
                e.minAbsA = std::min(e.minAbsA, ev[r].minA);
                if (e.signA == 0 && e.pieces == 0) e.signA = ev[r].sign;
                else if (e.signA != ev[r].sign) { e.signA = 0; e.proved = false; e.failure = "A changes sign: two laps"; }
                ++e.pieces;
            }
        }
        if (o.stopOnFailure && halt.empty())
            for (const std::size_t k : mine)
                if (!out.edges[k].proved) { halt = "not attempted: relation " + std::to_string(edges[k].from) + " -> " + std::to_string(edges[k].to) + " failed"; break; }
    }
    const std::size_t n = sets.size();
    out.transition.assign(n * n, 0);
    out.allEdges = !out.edges.empty();
    for (auto& e : out.edges) {
        if (e.pieces == 0) { e.proved = false; if (e.failure.empty()) e.failure = "no piece maps into the target"; }
        if (!e.proved) { out.allEdges = false; continue; }
        out.transition[e.from * n + e.to] += 1;
    }
    out.spectral = spectralRadiusBounds(out.transition, n);
    // The largest alphabet with exactly one proved relation per ordered pair (exhaustive over subsets; n is small).
    if (n <= 20) {
        std::size_t best = 0, bestSize = 0;
        for (std::size_t mask = 1; mask < (std::size_t(1) << n); ++mask) {
            std::size_t size = 0;
            bool ok = true;
            for (std::size_t a = 0; a < n && ok; ++a) {
                if (!(mask >> a & 1)) continue;
                ++size;
                for (std::size_t b = 0; b < n && ok; ++b) if ((mask >> b & 1) && out.transition[a * n + b] != 1) ok = false;
            }
            if (ok && size > bestSize) { best = mask; bestSize = size; }
        }
        for (std::size_t a = 0; a < n; ++a) if (best >> a & 1) out.fullShift.push_back(a);
    }
    for (const auto& e : out.edges)
        if (e.proved && std::find(out.fullShift.begin(), out.fullShift.end(), e.from) != out.fullShift.end() &&
            std::find(out.fullShift.begin(), out.fullShift.end(), e.to) != out.fullShift.end())
            out.lambda = std::max({out.lambda, e.lipP, e.lipQ});
    out.proved = out.fullShift.size() >= 2 && out.lambda < 1;
    return out;
}

}  // namespace dynsyslab::core
