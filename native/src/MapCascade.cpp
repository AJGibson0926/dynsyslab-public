// Period-doubling cascades of interval maps and of the Henon map in double-double arithmetic (core/MapCascade.hpp).
#include <dynsyslab/core/MapCascade.hpp>

#include "MapFamilyStep.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using namespace detail::mapcascade;



// Iterates of a period-p orbit with the monodromy M = D f^p(z0) and its derivatives in z0_t (t < d) and a (t = d).
struct Orbit {
    Vec end{}, E{};             // f^p(z0) and d f^p / da
    Mat M{};
    std::array<Mat, kMax + 1> dM{};
};

Orbit propagate(const MapFamily& f, const Vec& z0, DD a, std::size_t p, bool second) {
    const std::size_t d = f.dimension();
    Orbit o;
    o.end = z0;
    for (std::size_t i = 0; i < d; ++i) o.M[i][i] = DD(1);
    for (std::size_t step = 0; step < p; ++step) {
        const Eval e = evaluate(f, o.end, a);
        if (second) {
            for (std::size_t t = 0; t <= d; ++t) {
                Mat dJ{};   // dJ/dtheta_t along the orbit
                for (std::size_t i = 0; i < d; ++i)
                    for (std::size_t j = 0; j < d; ++j) {
                        DD s = t == d ? e.dJda[i][j] : DD(0);
                        for (std::size_t k = 0; k < d; ++k) s += e.dJdz[k][i][j] * (t == d ? o.E[k] : o.M[k][t]);
                        dJ[i][j] = s;
                    }
                Mat next{};
                for (std::size_t i = 0; i < d; ++i)
                    for (std::size_t j = 0; j < d; ++j) {
                        DD s(0);
                        for (std::size_t k = 0; k < d; ++k) s += dJ[i][k] * o.M[k][j] + e.J[i][k] * o.dM[t][k][j];
                        next[i][j] = s;
                    }
                o.dM[t] = next;
            }
        }
        Mat M{}; Vec E{};
        for (std::size_t i = 0; i < d; ++i) {
            DD s = e.fa[i];
            for (std::size_t k = 0; k < d; ++k) s += e.J[i][k] * o.E[k];
            E[i] = s;
            for (std::size_t j = 0; j < d; ++j) {
                DD m(0);
                for (std::size_t k = 0; k < d; ++k) m += e.J[i][k] * o.M[k][j];
                M[i][j] = m;
            }
        }
        o.M = M; o.E = E; o.end = e.z;
        if (!std::isfinite(o.end[0].hi)) throw std::runtime_error("map cascade: the orbit escaped");
    }
    return o;
}

// Gaussian elimination with partial pivoting in double-double; n <= 3.
std::vector<DD> solve(std::vector<std::vector<DD>> a, std::vector<DD> b) {
    const std::size_t n = b.size();
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (mag(a[r][c]) > mag(a[p][c])) p = r;
        if (a[p][c].hi == 0) throw std::runtime_error("map cascade: singular Newton matrix");
        std::swap(a[p], a[c]); std::swap(b[p], b[c]);
        for (std::size_t r = c + 1; r < n; ++r) {
            const DD m = a[r][c] / a[c][c];
            for (std::size_t k = c; k < n; ++k) a[r][k] -= m * a[c][k];
            b[r] -= m * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c][k] * b[k];
        b[c] /= a[c][c];
    }
    return b;
}

DD chi(const Mat& M, std::size_t d) {   // det(M + I)
    Mat m = M;
    for (std::size_t i = 0; i < d; ++i) m[i][i] += DD(1);
    return det2(m, d);
}

// Newton on f^p(z) = z at a fixed parameter; returns false when it does not converge.
bool orbitNewton(const MapFamily& f, Vec& z, DD a, std::size_t p, Mat* monodromy) {
    const std::size_t d = f.dimension();
    double last = std::numeric_limits<double>::infinity();
    for (int it = 0; it < 60; ++it) {
        Orbit o;
        try { o = propagate(f, z, a, p, false); } catch (const std::runtime_error&) { return false; }   // escaped: no orbit here
        std::vector<std::vector<DD>> A(d, std::vector<DD>(d));
        std::vector<DD> r(d);
        double size = 0;
        for (std::size_t i = 0; i < d; ++i) {
            r[i] = difference(f, z[i] - o.end[i], i);
            size = std::max(size, mag(r[i]));
            for (std::size_t j = 0; j < d; ++j) A[i][j] = o.M[i][j] - DD(i == j ? 1.0 : 0.0);
        }
        if (monodromy) *monodromy = o.M;
        if (size < 1e-28 * (1 + mag(z[0]))) return true;
        if (it > 6 && size < 1e-22 && size > 0.5 * last) return true;   // stagnated at the precision floor
        last = size;
        const auto dz = solve(A, r);
        for (std::size_t i = 0; i < d; ++i) z[i] += dz[i];
    }
    return false;
}

// Newton on (z, a) for f^p(z) = z, det(M + I) = 0.
bool flipNewton(const MapFamily& f, Vec& z, DD& a, std::size_t p, MapFlip& out) {
    const std::size_t d = f.dimension();
    double last = std::numeric_limits<double>::infinity();
    for (int it = 0; it < 60; ++it) {
        Orbit o;
        try { o = propagate(f, z, a, p, true); } catch (const std::runtime_error&) { return false; }   // escaped: no orbit here
        std::vector<std::vector<DD>> A(d + 1, std::vector<DD>(d + 1));
        std::vector<DD> r(d + 1);
        double size = 0;
        for (std::size_t i = 0; i < d; ++i) {
            r[i] = difference(f, z[i] - o.end[i], i);
            size = std::max(size, mag(r[i]));
            for (std::size_t j = 0; j < d; ++j) A[i][j] = o.M[i][j] - DD(i == j ? 1.0 : 0.0);
            A[i][d] = o.E[i];
        }
        const DD c = chi(o.M, d);
        r[d] = -c;
        // chi is a sum of products of monodromy entries: its rounding floor grows with |M|^2 (deep area-preserving levels,
        // where the anisotropic rescaling makes M large), so it is measured relative to 1 + max |M_ij|^2.
        double scale = 1;
        for (std::size_t i = 0; i < d; ++i) for (std::size_t j = 0; j < d; ++j) scale = std::max(scale, mag(o.M[i][j]) * mag(o.M[i][j]));
        size = std::max(size, mag(c) / scale);
        for (std::size_t t = 0; t <= d; ++t) {
            const Mat& D = o.dM[t];
            A[d][t] = d == 1 ? D[0][0]
                             : D[0][0] * (o.M[1][1] + DD(1)) + (o.M[0][0] + DD(1)) * D[1][1] - D[0][1] * o.M[1][0] - o.M[0][1] * D[1][0];
        }
        if (size < 1e-29) {
            out.period = p; out.parameter = a; out.residual = size;
            out.point.assign(z.begin(), z.begin() + std::ptrdiff_t(d));
            out.otherMultiplier = d == 2 ? -det2(o.M, d).toDouble() : std::numeric_limits<double>::quiet_NaN();
            return true;
        }
        if (it > 6 && size > 0.5 * last && size < 1e-22) {   // stagnated at the precision floor
            out.period = p; out.parameter = a; out.residual = size;
            out.point.assign(z.begin(), z.begin() + std::ptrdiff_t(d));
            out.otherMultiplier = d == 2 ? -det2(o.M, d).toDouble() : std::numeric_limits<double>::quiet_NaN();
            return true;
        }
        last = size;
        const auto du = solve(A, r);
        for (std::size_t i = 0; i < d; ++i) z[i] += du[i];
        a += du[d];
    }
    return false;
}

Vec startPoint(const MapFamily& f) { Vec z{}; z[0] = DD(f.criticalPoint()); return z; }

Vec iterate(const MapFamily& f, Vec z, DD a, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
        z = evaluate(f, z, a).z;
        if (!std::isfinite(z[0].hi)) throw std::runtime_error("map cascade: the orbit escaped");
    }
    return z;
}

bool minimalPeriod(const MapFamily& f, const Vec& z, DD a, std::size_t p) {
    if (p == 1) return true;
    const Vec h = iterate(f, z, a, p / 2);
    double s = 0;
    for (std::size_t i = 0; i < f.dimension(); ++i) s = std::max(s, mag(difference(f, h[i] - z[i], i)));
    return s > 1e-14;
}

// Marches a from `a` by `h` following the period-p orbit until det(M + I) changes sign, then refines the flip.
bool locateFlip(const MapFamily& f, Vec z, DD a, double h, DD end, std::size_t p, MapFlip& out) {
    Mat M{};
    if (!orbitNewton(f, z, a, p, &M) || !minimalPeriod(f, z, a, p)) return false;
    const std::size_t d = f.dimension();
    double c0 = chi(M, d).toDouble();
    if (!(c0 > 0)) return false;
    // A march step may not move the orbit by more than half its splitting |f^(p/2)(z) - z|: near the orbit's birth its
    // points move like the square root of the parameter, and a longer jump lets Newton land on another cycle of period p.
    auto splitting = [&](const Vec& v, DD at) {
        if (p < 2 || d < 2) return std::numeric_limits<double>::infinity();   // interval maps settle onto the branch
        try {
            const Vec h2 = iterate(f, v, at, p / 2);
            double s = 0;
            for (std::size_t i = 0; i < d; ++i) s = std::max(s, mag(difference(f, h2[i] - v[i], i)));
            return s;
        } catch (const std::runtime_error&) { return 0.0; }
    };
    double split = splitting(z, a);
    const double maximumStep = h;
    for (int step = 0; step < 4000 && a < end; ++step) {
        const DD b = std::min(a + DD(h), end);
        if (!(a < b) || !(h > 1e-30 * (1 + mag(a)))) return false;
        Vec zb = z;
        if (!orbitNewton(f, zb, b, p, &M) || !minimalPeriod(f, zb, b, p)) {
            h /= 2;
            continue;
        }
        double moved = 0;
        for (std::size_t i = 0; i < d; ++i) moved = std::max(moved, mag(difference(f, zb[i] - z[i], i)));
        if (moved > 0.5 * split) { h /= 4; continue; }
        const double cb = chi(M, d).toDouble();
        if (cb <= 0) {   // bracketed: Newton from the nearer end; a failure shortens the step
            Vec zs = std::abs(cb) < std::abs(c0) ? zb : z;
            DD as = std::abs(cb) < std::abs(c0) ? b : a;
            if (flipNewton(f, zs, as, p, out) && as.toDouble() >= a.toDouble() - 1e-12 && as.toDouble() <= b.toDouble() + 1e-12)
                return true;
            h /= 4;
            continue;
        }
        a = b; z = zb; c0 = cb;
        split = splitting(z, a);
        h = std::min(maximumStep, 1.5 * h);
    }
    return false;
}


// sum ln |det D f| along the period-p orbit of z (double precision suffices: each factor is one step's Jacobian).
double orbitLogDet(const MapFamily& f, Vec z, DD a, std::size_t p) {
    if (f.dimension() == 1) return 0;
    double sum = 0;
    for (std::size_t i = 0; i < p; ++i) {
        const Eval e = evaluate(f, z, a);
        sum += std::log(std::abs(det2(e.J, 2).toDouble()));
        z = e.z;
    }
    return sum;
}

// A planar family's guess of its attracting fixed point at a: the given start, Henon's closed form
// x = 2 / ((1 - b) + sqrt((1 - b)^2 + 4 a)) (the branch born at the fold; the variable-Jacobian map uses it with b -> -b),
// or the standard map's (pi, 0).
Vec fixedPointGuess(const MapFamily& f, DD a, const std::vector<double>& start) {
    Vec z{};
    if (!start.empty()) { for (std::size_t i = 0; i < f.dimension() && i < start.size(); ++i) z[i] = DD(start[i]); return z; }
    if (f.kind == MapFamilyKind::StandardDissipative) { z[0] = numerics::kDoubleDoublePi; return z; }
    const double b = f.kind == MapFamilyKind::HenonVariable ? -f.b : f.b;
    const double disc = (1 - b) * (1 - b) + 4 * a.toDouble();
    if (disc < 0) return z;
    z[0] = DD(2) / (DD(1 - b) + numerics::sqrt(DD(disc)));
    z[1] = f.kind == MapFamilyKind::HenonVariable ? DD(f.epsilon) * z[0] * z[0] - DD(f.b) * z[0] : DD(b) * z[0];
    return z;
}

// The doubled orbit of a planar family just past a flip: Newton on period p from the parent point (period p/2) moved along
// the -1 eigenvector, both ways at growing distances; the nearest converged cycle of minimal period p with
// 0 < chi <= 2 (1 + det) (both multipliers in the closed unit disc) is the newborn branch.
bool seedDoubled(const MapFamily& f, const MapFlip& parent, DD a, std::size_t p, Vec& out) {
    Vec z0{};
    for (std::size_t i = 0; i < 2; ++i) z0[i] = parent.point[i];
    // Seeds start well inside the parent's own splitting (the newborn cycle is closer to it than that) and grow by doubling;
    // a few points of the parent cycle are tried, since one point may sit where the eigenvector leads Newton astray.
    double start = 1e-6;
    if (p >= 4) {
        try {
            const Vec h = iterate(f, z0, parent.parameter, p / 4);
            start = std::max(1e-28, 1e-3 * std::max(mag(difference(f, h[0] - z0[0], 0)), mag(h[1] - z0[1])));
        } catch (const std::runtime_error&) {}
    }
    for (std::size_t shift = 0; shift < std::min<std::size_t>(p / 2, 4); ++shift) {
        if (shift > 0) {
            try { z0 = evaluate(f, z0, parent.parameter).z; } catch (const std::runtime_error&) { return false; }
        }
        Mat M{};
        try { M = propagate(f, z0, parent.parameter, p / 2, false).M; } catch (const std::runtime_error&) { return false; }
        double v0 = M[0][1].toDouble(), v1 = -(M[0][0].toDouble() + 1);   // a null vector of M + I from its first row
        if (std::hypot(v0, v1) < 1e-12 * (1 + std::abs(M[0][1].toDouble()))) { v0 = -(M[1][1].toDouble() + 1); v1 = M[1][0].toDouble(); }
        const double l = std::hypot(v0, v1);
        if (!(l > 0)) continue;
        v0 /= l; v1 /= l;
        double best = std::numeric_limits<double>::infinity();
        for (double eps = start; eps < 0.6 && !std::isfinite(best); eps *= 2)
            for (const double sign : {1.0, -1.0}) {
                Vec w = z0;
                w[0] += DD(sign * eps * v0);
                w[1] += DD(sign * eps * v1);
                Mat Mw{};
                try {
                    if (!orbitNewton(f, w, a, p, &Mw) || !minimalPeriod(f, w, a, p)) continue;
                } catch (const std::runtime_error&) { continue; }
                const double c = chi(Mw, 2).toDouble(), det = det2(Mw, 2).toDouble();
                if (!(c > 0) || c > 2 * (1 + det) + 1e-9) continue;
                const double d = std::hypot(difference(f, w[0] - z0[0], 0).toDouble(), (w[1] - z0[1]).toDouble());
                if (d < best) { best = d; out = w; }
            }
        if (std::isfinite(best)) return true;
    }
    return false;
}

}  // namespace

MapCascade mapCascade(const MapFamily& f, const MapCascadeOptions& o) {
    if (!(std::isfinite(o.parameterStart) && std::isfinite(o.parameterStep) && o.parameterStep > 0)) throw std::invalid_argument("map cascade: parameter_step must be positive");
    if (o.levels < 3 || o.levels > 24) throw std::invalid_argument("map cascade: levels must lie in 3..24");
    if (o.merges > 0 && (f.dimension() != 1 || o.merges + 2 > o.levels))
        throw std::invalid_argument("map cascade: merges need a 1D family and levels >= merges + 2");
    const DD delta = feigenbaumDelta();
    MapCascade out;
    // Level 1: settle on the fixed point at the start and march to its flip.
    DD a(o.parameterStart);
    Vec z{};
    bool newton = false;
    if (f.dimension() == 2) {   // Newton from the family's guess: area-preserving and weakly dissipative maps have no attractor to settle on
        z = fixedPointGuess(f, a, o.startState);
        try { newton = orbitNewton(f, z, a, 1, nullptr); } catch (const std::runtime_error&) { newton = false; }
    }
    if (!newton) z = iterate(f, startPoint(f), a, 4000);
    MapFlip flip;
    if (!locateFlip(f, z, a, o.parameterStep, a + DD(1e3 * o.parameterStep), 1, flip)) return out;
    out.flips.push_back(flip);
    for (std::size_t level = 2; level <= o.levels; ++level) {
        const std::size_t p = std::size_t(1) << (level - 1);
        const DD last = out.flips.back().parameter;
        // At the second flip there is no observed interval between flips. Bootstrap
        // using the requested step, then use Feigenbaum scaling of measured intervals.
        const DD gap = level >= 3 ? (last - out.flips[level - 3].parameter) / delta : DD(o.parameterStep);
        const DD a0 = last + gap * DD(0.3);
        const double stepSize = level >= 3 ? (gap * DD(0.1)).toDouble() : o.parameterStep;
        const DD end = level >= 3 ? last + gap * DD(3) : last + DD(1000 * o.parameterStep);
        Vec w{};
        bool settled = false;
        if (f.dimension() == 2) {   // planar: seed along the -1 eigenvector just past the flip
            const DD near = last + gap * DD(0.05);
            if (seedDoubled(f, out.flips.back(), near, p, w)) {
                MapFlip next;
                if (!locateFlip(f, w, near, stepSize, end, p, next)) break;
                Vec check{};
                for (std::size_t i = 0; i < 2; ++i) check[i] = next.point[i];
                if (!minimalPeriod(f, check, next.parameter, p)) break;
                out.flips.push_back(next);
                continue;
            }
        }
        try {
            w = iterate(f, startPoint(f), a0, 400 * p + 2000);
            settled = minimalPeriod(f, w, a0, p);
        } catch (const std::runtime_error&) {
            // In Hénon families the reference start can escape outside the
            // basin of the stable cycle reached from the previous branch.
        }
        if (!settled) {
            const auto& parent = out.flips.back().point;
            std::copy(parent.begin(), parent.end(), w.begin());
            w[0] += DD(1e-6);
            try { w = iterate(f, w, a0, 2000 * p); } catch (const std::runtime_error&) { break; }
        }
        MapFlip next;
        if (!locateFlip(f, w, a0, stepSize, end, p, next)) break;
        Vec check{};
        for (std::size_t i = 0; i < next.point.size(); ++i) check[i] = next.point[i];
        if (!minimalPeriod(f, check, next.parameter, p)) break;
        out.flips.push_back(next);
    }
    for (auto& fl : out.flips) {
        Vec q{};
        for (std::size_t i = 0; i < fl.point.size(); ++i) q[i] = fl.point[i];
        fl.logDet = orbitLogDet(f, q, fl.parameter, fl.period);
    }
    const std::size_t n = out.flips.size();
    if (n >= 3) {
        const DD x0 = out.flips[n - 3].parameter, x1 = out.flips[n - 2].parameter, x2 = out.flips[n - 1].parameter;
        out.accumulation = x2 - (x2 - x1) * (x2 - x1) / ((x2 - x1) - (x1 - x0));
    }
    // Merges: Misiurewicz parameters f^(4q)(c) = f^(3q)(c), q = 2^(k-1), from the prediction a_inf + rho (a_inf - a_{k+1}).
    const DD rho(0.876943), c(f.criticalPoint());
    for (std::size_t k = 1; k <= o.merges && k + 1 <= n && n >= 3; ++k) {
        const std::size_t q = std::size_t(1) << (k - 1);
        const DD span = out.accumulation - out.flips[k].parameter;
        DD m = out.accumulation + rho * span;
        bool converged = false;
        double residual = 0;
        DD landing;
        for (int it = 0; it < 80; ++it) {
            DD x = c, e(0), x3(0), e3(0);
            for (std::size_t i = 1; i <= 4 * q; ++i) {
                const Eval ev = evaluate(f, Vec{x, DD(0)}, m);
                e = ev.J[0][0] * e + ev.fa[0];
                x = ev.z[0];
                if (i == 3 * q) { x3 = x; e3 = e; }
            }
            const DD g = x - x3, dg = e - e3;
            residual = mag(g);
            landing = x3;
            if (residual < 1e-28) { converged = true; break; }
            DD step = g / dg;
            const double limit = 0.2 * mag(span);
            if (mag(step) > limit) step = step * DD(limit / mag(step));
            m -= step;
            if (mag(step) < 1e-31 * mag(m)) { converged = residual < 1e-20; break; }
        }
        if (!converged) break;
        DD slope(1), y = landing;   // multiplier of the landing orbit
        for (std::size_t i = 0; i < q; ++i) { const Eval ev = evaluate(f, Vec{y, DD(0)}, m); slope *= ev.J[0][0]; y = ev.z[0]; }
        MapMerge merge;
        merge.bands = std::size_t(1) << k;
        merge.parameter = m;
        merge.landing = landing;
        merge.orbitMultiplier = slope.toDouble();
        merge.residual = residual;
        out.merges.push_back(merge);
    }
    return out;
}

std::vector<std::vector<DD>> renormalizationSamples(const MapFamily& f, DD a, std::size_t levels, const std::vector<double>& nodes) {
    if (f.dimension() != 1) throw std::invalid_argument("renormalization samples: one-dimensional families only");
    if (levels > 22) throw std::invalid_argument("renormalization samples: at most 22 levels");
    const DD c(f.criticalPoint());
    std::vector<std::vector<DD>> out;
    for (std::size_t k = 0; k <= levels; ++k) {
        const std::size_t p = std::size_t(1) << k;
        const DD L = iterate(f, Vec{c, DD(0)}, a, p)[0] - c;
        std::vector<DD> row;
        for (const double x : nodes) {
            const DD y = iterate(f, Vec{c + L * DD(x), DD(0)}, a, p)[0];
            row.push_back((y - c) / L);
        }
        out.push_back(row);
    }
    return out;
}

}  // namespace dynsyslab::core
