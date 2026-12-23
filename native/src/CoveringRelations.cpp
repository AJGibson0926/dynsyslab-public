// Covering relations of planar h-sets checked on interval enclosures (CoveringRelations.hpp; Zgliczynski & Gidea 2004,
// J. Differential Equations 202:32; Galias & Zgliczynski 2001, Nonlinearity 14:909).
#include <dynsyslab/core/CoveringRelations.hpp>
#include <dynsyslab/core/Progress.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using numerics::Mat2;

IMat2 interval(const Mat2& m) { return {Interval(m[0]), Interval(m[1]), Interval(m[2]), Interval(m[3])}; }

enum Edge { Left, Right, Bottom, Top };
struct Piece { Edge edge; double t0, t1; std::size_t level; std::vector<std::size_t> pending; };

// The edge piece as a Lohner set: centre c + M q(t_mid) in double, radius M^{-1}(c - centre) + q([t0, t1]) enclosed, so the
// set contains the exact edge piece of the h-set.
LohnerSet edgePiece(const HSet& n, Edge e, double t0, double t1) {
    const double tm = 0.5 * (t0 + t1);
    const double fu = e == Left ? -1.0 : e == Right ? 1.0 : tm, fs = e == Bottom ? -1.0 : e == Top ? 1.0 : tm;
    LohnerSet s;
    s.center = {n.center[0] + n.frame[0] * fu + n.frame[1] * fs, n.center[1] + n.frame[2] * fu + n.frame[3] * fs};
    s.basis = n.frame;
    const IMat2 inv = numerics::inverseEnclosure(n.frame);
    const IVec2 back = numerics::multiply(inv, IVec2{Interval(n.center[0]) - Interval(s.center[0]), Interval(n.center[1]) - Interval(s.center[1])});
    const Interval t(t0, t1);
    const IVec2 q = e == Left || e == Right ? IVec2{Interval(e == Left ? -1.0 : 1.0), t} : IVec2{t, Interval(e == Bottom ? -1.0 : 1.0)};
    s.radius = {back[0] + q[0], back[1] + q[1]};
    return s;
}

// 0: undecided; 1: u < -1; 2: u > 1; 3: inside the strip |s| < 1 (for the entry edges, anything that misses the caps).
int classify(Edge e, const IVec2& z) {
    if (z[0].hi < -1) return 1;
    if (z[0].lo > 1) return 2;
    if ((e == Bottom || e == Top) && z[1].lo > -1 && z[1].hi < 1) return 3;
    return 0;
}

Interval twoPi() { return Interval(2) * numerics::piInterval(); }

// Projection of the parallelogram {c + M x : |x_i| <= 1} onto the direction n, enclosed.
Interval projection(const HSet& h, const IVec2& n, Interval shift) {
    const Interval c = n[0] * (Interval(h.center[0]) + shift) + n[1] * Interval(h.center[1]);
    const Interval a = n[0] * Interval(h.frame[0]) + n[1] * Interval(h.frame[2]);
    const Interval b = n[0] * Interval(h.frame[1]) + n[1] * Interval(h.frame[3]);
    const Interval half(0, numerics::roundUp(a.mag() + b.mag()));
    return {(c - half).lo, (c + half).hi};
}

bool separated(const HSet& p, const HSet& q, Interval shift) {
    for (const HSet* h : {&p, &q})
        for (int col = 0; col < 2; ++col) {
            const IVec2 n{-Interval(h->frame[2 + col]), Interval(h->frame[col])};   // perpendicular to the column
            const Interval a = projection(p, n, Interval(0)), b = projection(q, n, shift);
            if (a.hi < b.lo || b.hi < a.lo) return true;
        }
    return false;
}

// Strongly connected components (Kosaraju) of the graph of a nonnegative matrix.
std::vector<std::vector<std::size_t>> components(const std::vector<int>& a, std::size_t n) {
    std::vector<int> seen(n, 0);
    std::vector<std::size_t> order;
    std::function<void(std::size_t)> forward = [&](std::size_t i) {
        seen[i] = 1;
        for (std::size_t j = 0; j < n; ++j) if (a[i * n + j] > 0 && !seen[j]) forward(j);
        order.push_back(i);
    };
    for (std::size_t i = 0; i < n; ++i) if (!seen[i]) forward(i);
    std::vector<long> label(n, -1);
    std::vector<std::vector<std::size_t>> out;
    std::function<void(std::size_t)> backward = [&](std::size_t i) {
        label[i] = long(out.size() - 1); out.back().push_back(i);
        for (std::size_t j = 0; j < n; ++j) if (a[j * n + i] > 0 && label[j] < 0) backward(j);
    };
    for (std::size_t k = n; k-- > 0;) if (label[order[k]] < 0) { out.emplace_back(); backward(order[k]); }
    return out;
}

}  // namespace

numerics::IVec2 targetCoordinates(const HSet& target, const LohnerSet& set, numerics::Interval shift) {
    const IMat2 inv = numerics::inverseEnclosure(target.frame);
    const IVec2 d{Interval(set.center[0]) - (Interval(target.center[0]) + shift), Interval(set.center[1]) - Interval(target.center[1])};
    const IVec2 a = numerics::multiply(inv, d), b = numerics::multiply(numerics::multiply(inv, interval(set.basis)), set.radius);
    return {a[0] + b[0], a[1] + b[1]};
}

SourceCoverings checkCoverings(const ValidatedSetMap& f, const HSet& source, const std::vector<HSet>& targets,
                               const std::vector<numerics::Interval>& angleShifts, const CoveringOptions& options) {
    if (!angleShifts.empty() && angleShifts.size() != targets.size()) throw std::invalid_argument("covering: one shift per target");
    const std::size_t nt = targets.size();
    SourceCoverings out;
    out.outcomes.assign(nt, {});
    std::vector<int> alive(nt, 1), leftSeen(nt, 0), rightSeen(nt, 0);
    std::vector<std::size_t> all(nt);
    for (std::size_t t = 0; t < nt; ++t) all[t] = t;
    std::vector<Piece> work;
    const std::size_t first = std::max<std::size_t>(1, options.initialPieces);
    for (Edge e : {Left, Right, Bottom, Top})
        for (std::size_t i = 0; i < first; ++i)
            work.push_back({e, -1 + 2.0 * double(i) / double(first), -1 + 2.0 * double(i + 1) / double(first), 0, all});
    const char* names[] = {"left", "right", "bottom", "top"};
    auto kill = [&](std::size_t t, const std::string& why) {
        if (alive[t]) { alive[t] = 0; out.outcomes[t].reason = why; }
    };
    while (!work.empty()) {
        if (!ProgressSink::get().poll("covering", out.enclosures, work.size(), int(work.back().level))) {
            out.budgetExhausted = true;
            for (std::size_t t = 0; t < nt; ++t) kill(t, "budget exhausted");
            break;
        }
        Piece p = std::move(work.back());
        work.pop_back();
        std::vector<std::size_t> pending;
        for (std::size_t t : p.pending) if (alive[t]) pending.push_back(t);
        if (pending.empty()) continue;
        std::vector<std::size_t> undecided;
        bool enclosed = true;
        LohnerSet image;
        if (out.enclosures >= options.maxPieces) {
            for (std::size_t t : pending) kill(t, "piece budget exhausted");
            continue;
        }
        try { image = f(edgePiece(source, p.edge, p.t0, p.t1)); ++out.enclosures; }
        catch (const std::exception&) { enclosed = false; ++out.enclosures; }
        out.smallestPieceLevel = std::max(out.smallestPieceLevel, p.level);
        for (std::size_t t : pending) {
            if (!enclosed) { undecided.push_back(t); continue; }
            const int c = classify(p.edge, targetCoordinates(targets[t], image, angleShifts.empty() ? Interval(0) : angleShifts[t]));
            if (c == 0 || (c == 3 && (p.edge == Left || p.edge == Right))) { undecided.push_back(t); continue; }
            if (p.edge == Left) leftSeen[t] |= c;
            if (p.edge == Right) rightSeen[t] |= c;
            if (leftSeen[t] == 3 || rightSeen[t] == 3) kill(t, "an exit edge maps to both sides of the target");
        }
        if (undecided.empty()) continue;
        const double half = 0.5 * (p.t1 - p.t0);
        if (half < options.minPieceFraction * 2) {
            for (std::size_t t : undecided)
                kill(t, std::string(names[p.edge]) + " edge undecided at the smallest piece near t = " + std::to_string(0.5 * (p.t0 + p.t1)));
            continue;
        }
        const double mid = 0.5 * (p.t0 + p.t1);
        work.push_back({p.edge, p.t0, mid, p.level + 1, undecided});
        work.push_back({p.edge, mid, p.t1, p.level + 1, std::move(undecided)});
    }
    for (std::size_t t = 0; t < nt; ++t) {
        if (!alive[t]) continue;
        if (leftSeen[t] == 1 && rightSeen[t] == 2) out.outcomes[t] = {true, 1, ""};
        else if (leftSeen[t] == 2 && rightSeen[t] == 1) out.outcomes[t] = {true, -1, ""};
        else out.outcomes[t].reason = "both exit edges map to the same side of the target";
    }
    return out;
}

bool hsetsDisjoint(const std::vector<HSet>& sets, double anglePeriod) {
    const bool angle = anglePeriod > 0;
    if (angle && std::abs(anglePeriod - 6.283185307179586) > 1e-12) throw std::invalid_argument("hsetsDisjoint: the angle period must be 2 pi");
    for (std::size_t i = 0; i < sets.size(); ++i) {
        if (angle) {   // narrower than 2 pi in the angle
            const Interval p = projection(sets[i], IVec2{Interval(1), Interval(0)}, Interval(0));
            if (!((Interval(p.hi) - Interval(p.lo)).hi < twoPi().lo)) return false;
        }
        for (std::size_t j = i + 1; j < sets.size(); ++j)
            for (int k = angle ? -2 : 0; k <= (angle ? 2 : 0); ++k)
                if (!separated(sets[i], sets[j], Interval(double(k)) * twoPi())) return false;
    }
    return true;
}

SpectralBounds spectralRadiusBounds(const std::vector<int>& a, std::size_t n) {
    if (a.size() != n * n) throw std::invalid_argument("spectralRadiusBounds: matrix size");
    for (int x : a) if (x < 0) throw std::invalid_argument("spectralRadiusBounds: negative entry");
    SpectralBounds best;
    for (const auto& comp : components(a, n)) {
        const std::size_t m = comp.size();
        std::vector<double> v(m, 1.0), w(m);
        for (int it = 0; it < 3000; ++it) {   // power iteration on A + I (same Perron vector, aperiodic)
            double norm = 0;
            for (std::size_t i = 0; i < m; ++i) {
                double s = v[i];
                for (std::size_t j = 0; j < m; ++j) s += a[comp[i] * n + comp[j]] * v[j];
                w[i] = s; norm = std::max(norm, s);
            }
            for (std::size_t i = 0; i < m; ++i) v[i] = w[i] / norm;
        }
        double lo = std::numeric_limits<double>::infinity(), hi = 0;
        for (std::size_t i = 0; i < m; ++i) {
            if (!(v[i] > 0)) { lo = 0; continue; }
            Interval s(0);
            for (std::size_t j = 0; j < m; ++j) s += Interval(double(a[comp[i] * n + comp[j]])) * Interval(v[j]);
            const Interval r = s / Interval(v[i]);
            lo = std::min(lo, r.lo); hi = std::max(hi, r.hi);
        }
        if (!std::isfinite(lo)) lo = 0;
        best.lower = std::max(best.lower, lo);
        best.upper = std::max(best.upper, hi);
    }
    return best;
}

ValidatedSetMap henonSetMap(Interval a, Interval b, std::size_t iterate) {
    return [a, b, iterate](const LohnerSet& start) {
        LohnerSet s = start;
        for (std::size_t i = 0; i < iterate; ++i) {
            const IVec2 x = s.hull();
            const Interval c0(s.center[0]), c1(s.center[1]);
            const IVec2 fc{Interval(1) + c1 - a * c0 * c0, b * c0};
            const IMat2 jac{Interval(-2) * a * x[0], Interval(1), b, Interval(0)};
            s = lohnerImage(s, fc, jac);
        }
        return s;
    };
}

ValidatedSetMap oscillatorSetMap(const DrivenSineOscillator& osc, std::size_t iterate) {
    return [osc, iterate](const LohnerSet& start) {
        LohnerSet s = start;
        for (std::size_t i = 0; i < iterate; ++i) s = enclosePeriod(osc, s, false).image;
        return s;
    };
}

HorseshoeCertificate certifyHorseshoe(const ValidatedSetMap& f, const HorseshoeRequest& r) {
    const std::size_t n = r.sets.size();
    HorseshoeCertificate out;
    out.disjoint = hsetsDisjoint(r.sets, r.anglePeriod);
    out.transition.assign(n * n, 0);
    std::vector<std::vector<HorseshoeRequest::Candidate>> bySource(n);
    if (r.candidates.empty()) {
        for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) bySource[i].push_back({i, j, 0});
    } else {
        for (const auto& c : r.candidates) {
            if (c.from >= n || c.to >= n) throw std::invalid_argument("certifyHorseshoe: relation index out of range");
            if (c.winding != 0 && !(r.anglePeriod > 0)) throw std::invalid_argument("certifyHorseshoe: a winding needs an angle");
            bySource[c.from].push_back(c);
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (bySource[i].empty()) continue;
        std::vector<HSet> targets;
        std::vector<Interval> shifts;
        for (const auto& c : bySource[i]) { targets.push_back(r.sets[c.to]); shifts.push_back(Interval(double(c.winding)) * twoPi()); }
        const auto check = checkCoverings(f, r.sets[i], targets, shifts, r.options);
        out.enclosures += check.enclosures;
        out.budgetExhausted = out.budgetExhausted || check.budgetExhausted;
        for (std::size_t t = 0; t < targets.size(); ++t) {
            const auto& c = bySource[i][t];
            const auto& o = check.outcomes[t];
            if (o.proved) {
                out.edges.push_back({c.from, c.to, c.winding, o.degree});
                out.transition[c.from * n + c.to] += 1;
            } else {
                out.failures.push_back(std::to_string(c.from) + " -> " + std::to_string(c.to) + " (winding " + std::to_string(c.winding) + "): " + o.reason);
            }
        }
    }
    out.spectral = spectralRadiusBounds(out.transition, n);
    if (out.disjoint && out.spectral.lower > 1) {
        const double lg = numerics::detail::widen(std::log(out.spectral.lower), 4, false);
        out.entropyLowerBound = std::max(0.0, (Interval(lg) / Interval(r.mapIterate)).lo);
    }
    return out;
}

}  // namespace dynsyslab::core
