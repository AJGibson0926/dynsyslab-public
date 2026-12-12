// Period-doubling cascades of interval maps and of the Henon map in double-double arithmetic (core/MapCascade.hpp).
#include <dynsyslab/core/MapCascade.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

using DD = DoubleDouble;
constexpr std::size_t kMax = 2;   // largest state dimension
using Vec = std::array<DD, kMax>;
using Mat = std::array<std::array<DD, kMax>, kMax>;

// One step with the derivatives needed by Newton's method for flips: Jacobian J, df/da, dJ/dz_k and dJ/da.
struct Eval {
    Vec z{}, fa{};
    Mat J{}, dJda{};
    std::array<Mat, kMax> dJdz{};
};

Eval evaluate(const MapFamily& f, const Vec& z, DD a) {
    Eval e;
    const DD x = z[0];
    switch (f.kind) {
        case MapFamilyKind::Logistic:
            e.z[0] = a * x * (DD(1) - x);
            e.J[0][0] = a * (DD(1) - DD(2) * x);
            e.fa[0] = x * (DD(1) - x);
            e.dJdz[0][0][0] = DD(-2) * a;
            e.dJda[0][0] = DD(1) - DD(2) * x;
            break;
        case MapFamilyKind::Quadratic:
        case MapFamilyKind::QuarticQuadratic: {
            const DD x2 = x * x, eps(f.kind == MapFamilyKind::Quadratic ? 0.0 : f.epsilon);
            e.z[0] = DD(1) - a * x2 + eps * x2 * x2;
            e.J[0][0] = DD(-2) * a * x + DD(4) * eps * x2 * x;
            e.fa[0] = -x2;
            e.dJdz[0][0][0] = DD(-2) * a + DD(12) * eps * x2;
            e.dJda[0][0] = DD(-2) * x;
            break;
        }
        case MapFamilyKind::Sine: {
            DD s, c;
            numerics::sinCos(numerics::kDoubleDoublePi * x, s, c);
            const DD pi = numerics::kDoubleDoublePi;
            e.z[0] = a * s;
            e.J[0][0] = a * pi * c;
            e.fa[0] = s;
            e.dJdz[0][0][0] = -(a * pi * pi * s);
            e.dJda[0][0] = pi * c;
            break;
        }
        case MapFamilyKind::Henon:
            e.z[0] = DD(1) - a * x * x + z[1];
            e.z[1] = DD(f.b) * x;
            e.J[0][0] = DD(-2) * a * x; e.J[0][1] = DD(1); e.J[1][0] = DD(f.b);
            e.fa[0] = -(x * x);
            e.dJdz[0][0][0] = DD(-2) * a;
            e.dJda[0][0] = DD(-2) * x;
            break;
    }
    return e;
}

DD det2(const Mat& m, std::size_t d) { return d == 1 ? m[0][0] : m[0][0] * m[1][1] - m[0][1] * m[1][0]; }
double mag(DD v) { return std::abs(v.toDouble()); }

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
        const Orbit o = propagate(f, z, a, p, false);
        std::vector<std::vector<DD>> A(d, std::vector<DD>(d));
        std::vector<DD> r(d);
        double size = 0;
        for (std::size_t i = 0; i < d; ++i) {
            r[i] = z[i] - o.end[i];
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
        const Orbit o = propagate(f, z, a, p, true);
        std::vector<std::vector<DD>> A(d + 1, std::vector<DD>(d + 1));
        std::vector<DD> r(d + 1);
        double size = 0;
        for (std::size_t i = 0; i < d; ++i) {
            r[i] = z[i] - o.end[i];
            size = std::max(size, mag(r[i]));
            for (std::size_t j = 0; j < d; ++j) A[i][j] = o.M[i][j] - DD(i == j ? 1.0 : 0.0);
            A[i][d] = o.E[i];
        }
        const DD c = chi(o.M, d);
        r[d] = -c;
        size = std::max(size, mag(c));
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
    for (std::size_t i = 0; i < f.dimension(); ++i) s = std::max(s, mag(h[i] - z[i]));
    return s > 1e-14;
}

// Marches a from `a` by `h` following the period-p orbit until det(M + I) changes sign, then refines the flip.
bool locateFlip(const MapFamily& f, Vec z, DD a, double h, DD end, std::size_t p, MapFlip& out) {
    Mat M{};
    if (!orbitNewton(f, z, a, p, &M) || !minimalPeriod(f, z, a, p)) return false;
    const std::size_t d = f.dimension();
    double c0 = chi(M, d).toDouble();
    if (!(c0 > 0)) return false;
    const double maximumStep = h;
    for (int step = 0; step < 4000 && a < end; ++step) {
        const DD b = std::min(a + DD(h), end);
        if (!(a < b)) return false;
        Vec zb = z;
        if (!orbitNewton(f, zb, b, p, &M) || !minimalPeriod(f, zb, b, p)) {
            h /= 2;
            continue;
        }
        const double cb = chi(M, d).toDouble();
        if (cb <= 0) {   // bracketed: Newton from the nearer end
            Vec zs = std::abs(cb) < std::abs(c0) ? zb : z;
            DD as = std::abs(cb) < std::abs(c0) ? b : a;
            if (flipNewton(f, zs, as, p, out) && as.toDouble() >= a.toDouble() - 1e-12 && as.toDouble() <= b.toDouble() + 1e-12)
                return true;
            return false;
        }
        a = b; z = zb; c0 = cb;
        h = std::min(maximumStep, 1.5 * h);
    }
    return false;
}



}  // namespace

double MapFamily::criticalPoint() const {
    return kind == MapFamilyKind::Logistic || kind == MapFamilyKind::Sine ? 0.5 : 0.0;
}

MapFamilyKind mapFamilyKind(const std::string& name) {
    if (name == "logistic") return MapFamilyKind::Logistic;
    if (name == "quadratic") return MapFamilyKind::Quadratic;
    if (name == "sine") return MapFamilyKind::Sine;
    if (name == "quartic_quadratic") return MapFamilyKind::QuarticQuadratic;
    if (name == "henon") return MapFamilyKind::Henon;
    throw std::invalid_argument("map family must be logistic, quadratic, sine, quartic_quadratic or henon");
}

std::vector<DD> mapStep(const MapFamily& family, const std::vector<DD>& z, DD a) {
    if (z.size() != family.dimension()) throw std::invalid_argument("map step: state dimension");
    Vec v{};
    for (std::size_t i = 0; i < z.size(); ++i) v[i] = z[i];
    const Vec w = evaluate(family, v, a).z;
    return {w.begin(), w.begin() + std::ptrdiff_t(z.size())};
}

DD parseDoubleDouble(const std::string& s) {
    DD value(0);
    int exponent = 0;
    bool fraction = false, negative = false;
    std::size_t i = 0;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) negative = s[i++] == '-';
    for (; i < s.size(); ++i) {
        const char ch = s[i];
        if (ch == '.') { fraction = true; continue; }
        if (ch == 'e' || ch == 'E') { exponent += std::stoi(s.substr(i + 1)); break; }
        if (ch < '0' || ch > '9') throw std::invalid_argument("parseDoubleDouble: not a decimal number");
        value = value * DD(10) + DD(double(ch - '0'));
        if (fraction) --exponent;
    }
    DD scale(1);
    for (int k = 0; k < std::abs(exponent); ++k) scale = scale * DD(10);
    value = exponent < 0 ? value / scale : value * scale;
    return negative ? -value : value;
}

DD feigenbaumDelta() { return parseDoubleDouble("4.6692016091029906718532038204662"); }

MapCascade mapCascade(const MapFamily& f, const MapCascadeOptions& o) {
    if (!(std::isfinite(o.parameterStart) && std::isfinite(o.parameterStep) && o.parameterStep > 0)) throw std::invalid_argument("map cascade: parameter_step must be positive");
    if (o.levels < 3 || o.levels > 24) throw std::invalid_argument("map cascade: levels must lie in 3..24");
    if (o.merges > 0 && (f.dimension() != 1 || o.merges + 2 > o.levels))
        throw std::invalid_argument("map cascade: merges need a 1D family and levels >= merges + 2");
    const DD delta = feigenbaumDelta();
    MapCascade out;
    // Level 1: settle on the fixed point at the start and march to its flip.
    DD a(o.parameterStart);
    Vec z = iterate(f, startPoint(f), a, 4000);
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
            w = iterate(f, w, a0, 2000 * p);
        }
        MapFlip next;
        if (!locateFlip(f, w, a0, stepSize, end, p, next)) break;
        Vec check{};
        for (std::size_t i = 0; i < next.point.size(); ++i) check[i] = next.point[i];
        if (!minimalPeriod(f, check, next.parameter, p)) break;
        out.flips.push_back(next);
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
