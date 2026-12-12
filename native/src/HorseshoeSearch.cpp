// Numerical search for horseshoe h-sets of a dissipative planar map (HorseshoeSearch.hpp). Double precision; a guide for
// the interval proof of CoveringRelations.hpp, never a proof itself.
#include <dynsyslab/core/HorseshoeSearch.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using P = PlanarPoint;
using M2 = numerics::Mat2;

P add(P a, P b) { return {a[0] + b[0], a[1] + b[1]}; }
P sub(P a, P b) { return {a[0] - b[0], a[1] - b[1]}; }
P scale(P a, double s) { return {a[0] * s, a[1] * s}; }
double dot(P a, P b) { return a[0] * b[0] + a[1] * b[1]; }
double norm(P a) { return std::hypot(a[0], a[1]); }
M2 mul(const M2& a, const M2& b) {
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}
P apply(const M2& a, P v) { return {a[0] * v[0] + a[1] * v[1], a[2] * v[0] + a[3] * v[1]}; }

M2 jacobian(const PlanarPointMap& f, P x) {   // central differences
    M2 j{};
    for (int c = 0; c < 2; ++c) {
        const double h = 1e-6 * std::max(1.0, std::abs(x[c]));
        P a = x, b = x;
        a[c] += h; b[c] -= h;
        const P fa = f(a), fb = f(b);
        j[0 * 2 + c] = (fa[0] - fb[0]) / (2 * h);
        j[1 * 2 + c] = (fa[1] - fb[1]) / (2 * h);
    }
    return j;
}

// Real eigenpairs of a 2x2 matrix, |l0| >= |l1|; false when complex.
bool eigen(const M2& m, double& l0, double& l1, P& v0, P& v1) {
    const double tr = m[0] + m[3], det = m[0] * m[3] - m[1] * m[2], disc = tr * tr / 4 - det;
    if (disc < 0) return false;
    const double r = std::sqrt(disc);
    double a = tr / 2 + r, b = tr / 2 - r;
    if (std::abs(b) > std::abs(a)) std::swap(a, b);
    auto vec = [&](double l) {
        P v = std::abs(m[1]) + std::abs(m[0] - l) > std::abs(m[2]) + std::abs(m[3] - l) ? P{m[1], l - m[0]} : P{l - m[3], m[2]};
        const double n = norm(v);
        return n > 0 ? scale(v, 1 / n) : P{1, 0};
    };
    l0 = a; l1 = b; v0 = vec(a); v1 = vec(b);
    return true;
}

// Most contracted direction of a 2x2 matrix: the right singular vector of the smaller singular value.
P stableDirection(const M2& d) {
    const M2 ata{d[0] * d[0] + d[2] * d[2], d[0] * d[1] + d[2] * d[3], d[0] * d[1] + d[2] * d[3], d[1] * d[1] + d[3] * d[3]};
    double l0, l1; P v0, v1;
    eigen(ata, l0, l1, v0, v1);
    return v1;
}

int windingOf(double dtheta, double period) { return period > 0 ? int(std::lround(dtheta / period)) : 0; }

bool newtonFixedPoint(const PlanarPointMap& f, P& z, int& w, double period) {
    w = windingOf(f(z)[0] - z[0], period);
    for (int it = 0; it < 40; ++it) {
        const P fz = f(z);
        const P r{fz[0] - z[0] - w * period, fz[1] - z[1]};
        if (norm(r) < 1e-11) return true;
        M2 j = jacobian(f, z);
        j[0] -= 1; j[3] -= 1;
        const double det = j[0] * j[3] - j[1] * j[2];
        if (!(std::abs(det) > 1e-14)) return false;
        P step{(j[3] * r[0] - j[1] * r[1]) / det, (-j[2] * r[0] + j[0] * r[1]) / det};
        const double s = norm(step);
        if (s > 0.2) step = scale(step, 0.2 / s);
        z = sub(z, step);
    }
    const P fz = f(z);
    return norm(P{fz[0] - z[0] - w * period, fz[1] - z[1]}) < 1e-9;
}

std::size_t firstFold(const std::vector<P>& c, const HorseshoeSearchOptions& o);

// One branch of W^u, by iterating a fundamental domain of g (an orientation-preserving power of f) with point insertion.
std::vector<P> growBranch(const PlanarPointMap& g, P z, P e, double lambda, double sign, const HorseshoeSearchOptions& o) {
    std::vector<P> piece;
    const std::size_t n0 = 16;
    for (std::size_t i = 0; i <= n0; ++i) piece.push_back(add(z, scale(e, sign * o.manifoldStart * std::pow(lambda, double(i) / n0))));
    std::vector<P> curve = piece;
    double arc = 0;
    for (std::size_t i = 1; i < curve.size(); ++i) arc += norm(sub(curve[i], curve[i - 1]));
    while (arc < o.maxArcLength && curve.size() < o.maxManifoldPoints) {
        std::vector<P> pre{piece[0]}, img{g(piece[0])};
        for (std::size_t i = 1; i < piece.size(); ++i) {
            // insert preimage midpoints until the images are close
            std::vector<std::pair<P, P>> stack{{piece[i], g(piece[i])}};
            while (!stack.empty()) {
                const auto [q, gq] = stack.back();
                const P gp = img.back();
                if (norm(sub(gq, gp)) > o.manifoldSpacing && norm(sub(q, pre.back())) > 1e-13 && img.size() + stack.size() < o.maxManifoldPoints) {
                    const P m = scale(add(pre.back(), q), 0.5);
                    stack.push_back({m, g(m)});
                } else {
                    pre.push_back(q); img.push_back(gq); stack.pop_back();
                }
            }
        }
        for (std::size_t i = 1; i < img.size(); ++i) { arc += norm(sub(img[i], curve.back())); curve.push_back(img[i]); }
        piece = img;
        if (firstFold(curve, o) + 1 < curve.size()) break;   // grown past the first fold
    }
    return curve;
}

// The first fold of a branch starting at the saddle c[0]: once the tangent has turned by more than foldAngle in total (signed),
// the fold tip is the point of the branch so far farthest from the saddle.
std::size_t firstFold(const std::vector<P>& c, const HorseshoeSearchOptions& o) {
    double turned = 0;
    for (std::size_t i = 1; i + 1 < c.size(); ++i) {
        const P a = sub(c[i], c[i - 1]), b = sub(c[i + 1], c[i]);
        if (norm(a) == 0 || norm(b) == 0) continue;
        turned += std::atan2(a[0] * b[1] - a[1] * b[0], dot(a, b));
        if (std::abs(turned) > o.foldAngle) {
            std::size_t tip = 0;
            for (std::size_t k = 1; k <= i; ++k) if (norm(sub(c[k], c[0])) > norm(sub(c[tip], c[0]))) tip = k;
            return tip;
        }
    }
    return c.size() - 1;
}

struct Spine {
    std::vector<P> pts;
    std::vector<double> arc;
    double period{};
    P at(double s) const {
        if (s <= 0) return pts.front();
        if (s >= arc.back()) return pts.back();
        const auto it = std::upper_bound(arc.begin(), arc.end(), s);
        const std::size_t i = std::size_t(it - arc.begin());
        const double t = (s - arc[i - 1]) / std::max(1e-300, arc[i] - arc[i - 1]);
        return add(pts[i - 1], scale(sub(pts[i], pts[i - 1]), t));
    }
    // Nearest point (over translates by the period): arc parameter, distance and winding.
    double project(P y, double& dist, int& winding) const {
        dist = std::numeric_limits<double>::infinity();
        double best = 0;
        const int range = period > 0 ? 3 : 0;
        for (int k = -range; k <= range; ++k) {
            const P q{y[0] - k * period, y[1]};
            for (std::size_t i = 1; i < pts.size(); ++i) {
                const P d = sub(pts[i], pts[i - 1]), r = sub(q, pts[i - 1]);
                const double L2 = dot(d, d);
                const double t = L2 > 0 ? std::clamp(dot(r, d) / L2, 0.0, 1.0) : 0.0;
                const double e = norm(sub(r, scale(d, t)));
                if (e < dist) { dist = e; best = arc[i - 1] + t * (arc[i] - arc[i - 1]); winding = k; }
            }
        }
        return best;
    }
};

}  // namespace

bool precheckCoverings(const PlanarPointMap& fk, const std::vector<HSet>& sets, const std::vector<int>& windings, double period,
                       std::size_t n, std::string* failure) {
    const std::size_t m = sets.size();
    for (std::size_t l = 0; l < m; ++l) {
        std::vector<P> img[4];   // images of edge samples: L, R, B, T
        for (int e = 0; e < 4; ++e)
            for (std::size_t i = 0; i <= n; ++i) {
                const double t = -1 + 2.0 * double(i) / double(n);
                const double u = e == 0 ? -1 : e == 1 ? 1 : t, s = e == 2 ? -1 : e == 3 ? 1 : t;
                const auto& h = sets[l];
                img[e].push_back(fk({h.center[0] + h.frame[0] * u + h.frame[1] * s, h.center[1] + h.frame[2] * u + h.frame[3] * s}));
            }
        for (std::size_t t = 0; t < m; ++t) {
            const auto& h = sets[t];
            const double det = h.frame[0] * h.frame[3] - h.frame[1] * h.frame[2];
            auto coords = [&](P y) {
                const P d{y[0] - h.center[0] - windings[l * m + t] * period, y[1] - h.center[1]};
                return P{(h.frame[3] * d[0] - h.frame[1] * d[1]) / det, (-h.frame[2] * d[0] + h.frame[0] * d[1]) / det};
            };
            int left = 0, right = 0;
            bool ok = true;
            for (int e = 0; e < 4 && ok; ++e)
                for (const P& y : img[e]) {
                    const P z = coords(y);
                    const int side = z[0] < -1 ? 1 : z[0] > 1 ? 2 : 0;
                    if (e == 0) left |= side == 0 ? 4 : side;
                    else if (e == 1) right |= side == 0 ? 4 : side;
                    else if (side == 0 && std::abs(z[1]) >= 1) { ok = false; break; }
                }
            ok = ok && ((left == 1 && right == 2) || (left == 2 && right == 1));
            if (!ok) {
                if (failure) *failure = std::to_string(l) + " -> " + std::to_string(t) + " fails the sampled edge test";
                return false;
            }
        }
    }
    return true;
}

HorseshoeSearchResult searchHorseshoe(const PlanarPointMap& f, const PlanarPoint& start, bool saddleIsGiven, double period,
                                      const HorseshoeSearchOptions& o) {
    HorseshoeSearchResult res;
    // 1. Saddle.
    P z = start;
    if (!saddleIsGiven) {
        for (std::size_t i = 0; i < o.settle; ++i) { z = f(z); if (period > 0) z[0] -= period * std::floor(z[0] / period + 0.5); }
        P x = z, best = z;
        double bestGap = std::numeric_limits<double>::infinity();
        for (std::size_t i = 0; i < o.returnSamples; ++i) {
            P y = f(x);
            const double gap = norm(P{y[0] - x[0] - windingOf(y[0] - x[0], period) * period, y[1] - x[1]});
            if (gap < bestGap) { bestGap = gap; best = x; }
            if (period > 0) y[0] -= period * std::floor(y[0] / period + 0.5);
            x = y;
        }
        z = best;
    }
    int w = 0;
    if (!newtonFixedPoint(f, z, w, period)) { res.note = "no saddle fixed point found"; return res; }
    res.saddle = z; res.saddleWinding = w;
    double lu, ls; P eu, es;
    if (!eigen(jacobian(f, z), lu, ls, eu, es) || !(std::abs(lu) > 1) || !(std::abs(ls) < 1)) {
        res.note = "the fixed point is not a saddle with real multipliers";
        return res;
    }
    res.unstableMultiplier = lu; res.stableMultiplier = ls;
    // 2. Spine: both branches of W^u up to the first fold, under g = f or f^2 (orientation preserving on the branch).
    const bool flip = lu < 0;
    PlanarPointMap g = flip ? PlanarPointMap([&f, w, period](const P& x) { P y = f(f(x)); y[0] -= 2 * w * period; return y; })
                            : PlanarPointMap([&f, w, period](const P& x) { P y = f(x); y[0] -= w * period; return y; });
    const double lg = flip ? lu * lu : lu;
    std::vector<P> plus = growBranch(g, z, eu, lg, 1, o), minus = growBranch(g, z, eu, lg, -1, o);
    plus.resize(firstFold(plus, o) + 1);
    minus.resize(firstFold(minus, o) + 1);
    Spine spine;
    spine.period = period;
    for (std::size_t i = minus.size(); i-- > 1;) spine.pts.push_back(minus[i]);
    for (const P& q : plus) spine.pts.push_back(q);
    spine.arc.assign(spine.pts.size(), 0);
    for (std::size_t i = 1; i < spine.pts.size(); ++i) spine.arc[i] = spine.arc[i - 1] + norm(sub(spine.pts[i], spine.pts[i - 1]));
    res.spine = spine.pts; res.spineArc = spine.arc;
    const double length = spine.arc.back();
    if (!(length > 0) || spine.pts.size() < 10) { res.note = "unstable manifold too short"; return res; }
    // 3. One-dimensional model on a uniform arc grid.
    const std::size_t n = o.samples;
    std::vector<double> sigma(n);
    std::vector<P> x(n);
    for (std::size_t i = 0; i < n; ++i) { sigma[i] = length * (double(i) + 0.5) / double(n); x[i] = spine.at(sigma[i]); }
    std::vector<std::vector<double>> h(o.maxIterate + 1, std::vector<double>(n));
    std::vector<std::vector<int>> wind(o.maxIterate + 1, std::vector<int>(n, 0));
    std::vector<std::vector<double>> sheet(o.maxIterate + 1, std::vector<double>(n, 0));   // distance of f^k x_i from the spine
    std::vector<std::vector<P>> orbit(o.maxIterate + 1, x);
    for (std::size_t k = 1; k <= o.maxIterate; ++k)
        for (std::size_t i = 0; i < n; ++i) {
            orbit[k][i] = f(orbit[k - 1][i]);
            double d; int kw = 0;
            h[k][i] = spine.project(orbit[k][i], d, kw);
            wind[k][i] = kw;
            sheet[k][i] = d;
        }
    // 4. Best full shift: target arcs J on a grid, laps of h_k covering J with margins.
    const double edge = 0.02 * length;
    double bestScore = 0;
    for (std::size_t k = 1; k <= o.maxIterate; ++k) {
        const auto& hk = h[k];
        std::vector<std::pair<std::size_t, std::size_t>> laps;
        std::size_t s0 = 0;
        for (std::size_t i = 1; i + 1 < n; ++i)
            if ((hk[i] - hk[i - 1]) * (hk[i + 1] - hk[i]) < 0) { laps.push_back({s0, i}); s0 = i; }
        laps.push_back({s0, n - 1});
        const std::size_t G = o.targetGrid;
        for (std::size_t ia = 0; ia < G; ++ia)
            for (std::size_t ib = ia + 1; ib <= G; ++ib) {
                const double a = edge + (length - 2 * edge) * double(ia) / double(G), b = edge + (length - 2 * edge) * double(ib) / double(G);
                const double lo = a - o.margin * (b - a), hi = b + o.margin * (b - a);
                std::vector<std::array<double, 2>> arcs;
                for (const auto& [i0, i1] : laps) {
                    // sub-arc of the lap whose image is [lo, hi]: first and last crossing
                    double first = -1, last = -1, far = 0;
                    bool inside = false;
                    for (std::size_t i = i0; i < i1; ++i) {
                        const double y0 = hk[i], y1 = hk[i + 1];
                        for (double level : {lo, hi})
                            if ((y0 - level) * (y1 - level) <= 0 && y0 != y1) {
                                const double s = sigma[i] + (sigma[i + 1] - sigma[i]) * (level - y0) / (y1 - y0);
                                if (first < 0) first = s;
                                last = s;
                            }
                        inside = inside || (y0 >= lo && y0 <= hi);
                        if (y0 >= lo && y0 <= hi) far = std::max(far, sheet[k][i]);
                    }
                    if (first < 0 || last <= first || !inside) continue;
                    const double ya = hk[i0], yb = hk[i1];
                    if (std::min(ya, yb) > lo || std::max(ya, yb) < hi) continue;   // the lap must cover [lo, hi]
                    if (first < a || last > b) continue;                          // I_l inside J
                    if (far > o.maxSheetDistance * length) continue;              // the image runs close to the spine
                    arcs.push_back({first, last});
                }
                if (arcs.size() < 2) continue;
                std::sort(arcs.begin(), arcs.end());
                std::vector<std::array<double, 2>> kept{arcs[0]};
                for (std::size_t i = 1; i < arcs.size(); ++i)
                    if (arcs[i][0] - kept.back()[1] > 0.5 * o.margin * (b - a)) kept.push_back(arcs[i]);
                if (kept.size() < 2) continue;
                const double score = std::log(double(kept.size())) / double(k);
                if (score > bestScore * (1 + 1e-9) || (std::abs(score - bestScore) <= 1e-9 * score && b - a > res.target[1] - res.target[0])) {
                    bestScore = score; res.iterate = k; res.arcs = kept; res.target = {a, b};
                }
            }
    }
    if (res.arcs.empty()) { res.note = "no full shift in the one-dimensional model up to maxIterate"; return res; }
    res.entropyEstimate = bestScore;
    const std::size_t k = res.iterate, m = res.arcs.size();
    res.modelSigma = sigma; res.modelImage = h[k];
    PlanarPointMap fk = [&f, k](const P& p) { P y = p; for (std::size_t i = 0; i < k; ++i) y = f(y); return y; };
    // 5. h-sets on the chords.
    struct Frame { P c, u, s; double lo{}, hi{}; };
    std::vector<Frame> fr(m);
    for (std::size_t l = 0; l < m; ++l) {
        const double a = res.arcs[l][0], b = res.arcs[l][1];
        const P p0 = spine.at(a), p1 = spine.at(b), c = scale(add(p0, p1), 0.5), u = scale(sub(p1, p0), 0.5);
        M2 d{1, 0, 0, 1};
        P y = spine.at(0.5 * (a + b));
        for (std::size_t i = 0; i < k; ++i) { d = mul(jacobian(f, y), d); y = f(y); }
        P s = stableDirection(d);
        const double cu = std::abs(dot(s, u)) / norm(u);
        if (cu > 0.98) s = scale(P{-u[1], u[0]}, 1 / norm(u));
        fr[l] = {c, u, s, std::numeric_limits<double>::infinity(), -std::numeric_limits<double>::infinity()};
    }
    auto local = [&](const Frame& F, P q) {   // (u, s): q = c + u * U + s * S, with U unit-normalized to the chord half-length
        const double det = F.u[0] * F.s[1] - F.u[1] * F.s[0];
        const P d = sub(q, F.c);
        return P{(F.s[1] * d[0] - F.s[0] * d[1]) / det, (-F.u[1] * d[0] + F.u[0] * d[1]) / det};
    };
    res.windings.assign(m * m, 0);
    for (std::size_t l = 0; l < m; ++l) {
        for (int i = 0; i <= 60; ++i) {   // the arc itself
            const P q = local(fr[l], spine.at(res.arcs[l][0] + (res.arcs[l][1] - res.arcs[l][0]) * i / 60.0));
            fr[l].lo = std::min(fr[l].lo, q[1]); fr[l].hi = std::max(fr[l].hi, q[1]);
        }
        for (std::size_t i = 0; i < n; ++i) {   // every image arc that crosses it
            const P yi = orbit[k][i];
            for (std::size_t src = 0; src < m; ++src) {
                if (sigma[i] < res.arcs[src][0] || sigma[i] > res.arcs[src][1]) continue;
                const P q = local(fr[l], P{yi[0] - wind[k][i] * period, yi[1]});
                if (std::abs(q[0]) <= 1.05) {
                    fr[l].lo = std::min(fr[l].lo, q[1]); fr[l].hi = std::max(fr[l].hi, q[1]);
                    res.windings[src * m + l] = wind[k][i];
                }
            }
        }
    }
    for (std::size_t l = 0; l < m; ++l) {
        const double mid = 0.5 * (fr[l].lo + fr[l].hi), half = 0.5 * (fr[l].hi - fr[l].lo) * o.widthFactor + o.minHalfWidth;
        const P c = add(fr[l].c, scale(fr[l].s, mid));
        res.sets.push_back({c, {fr[l].u[0], fr[l].s[0] * half, fr[l].u[1], fr[l].s[1] * half}});
    }
    std::string why;
    res.precheck = precheckCoverings(fk, res.sets, res.windings, period, 200, &why);
    res.found = true;
    res.note = res.precheck ? "candidate passes the sampled edge test" : why;
    return res;
}

}  // namespace dynsyslab::core
