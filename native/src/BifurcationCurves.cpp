// Two-parameter continuation of fold, pitchfork and flip curves of periodic orbits (BifurcationCurves.hpp). Pseudo-arclength
// continuation after Keller (1977); defining system with the test function det(DF^k -+ I) as in Kuznetsov (2004, sections
// 10.2-10.3) and Govaerts (2000, chapter 4). Numerical evidence only.
#include <dynsyslab/core/BifurcationCurves.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

namespace dynsyslab::core {
namespace {

using Vec = std::vector<double>;

// Solves A y = b (A row-major m x m) by Gaussian elimination with partial pivoting; false when singular.
bool solve(Vec A, Vec b, std::size_t m, Vec& y) {
    for (std::size_t c = 0; c < m; ++c) {
        std::size_t piv = c;
        for (std::size_t r = c + 1; r < m; ++r) if (std::abs(A[r * m + c]) > std::abs(A[piv * m + c])) piv = r;
        if (!(std::abs(A[piv * m + c]) > 1e-300)) return false;
        if (piv != c) { for (std::size_t k = 0; k < m; ++k) std::swap(A[c * m + k], A[piv * m + k]); std::swap(b[c], b[piv]); }
        for (std::size_t r = c + 1; r < m; ++r) {
            const double f = A[r * m + c] / A[c * m + c];
            if (f == 0) continue;
            for (std::size_t k = c; k < m; ++k) A[r * m + k] -= f * A[c * m + k];
            b[r] -= f * b[c];
        }
    }
    y.assign(m, 0.0);
    for (std::size_t c = m; c-- > 0;) {
        double s = b[c];
        for (std::size_t k = c + 1; k < m; ++k) s -= A[c * m + k] * y[k];
        y[c] = s / A[c * m + c];
    }
    for (const double v : y) if (!std::isfinite(v)) return false;
    return true;
}

double determinant(Vec A, std::size_t n) {
    double det = 1;
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t piv = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(A[r * n + c]) > std::abs(A[piv * n + c])) piv = r;
        if (A[piv * n + c] == 0) return 0;
        if (piv != c) { for (std::size_t k = 0; k < n; ++k) std::swap(A[c * n + k], A[piv * n + k]); det = -det; }
        det *= A[c * n + c];
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            for (std::size_t k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
        }
    }
    return det;
}

double maxAbs(const Vec& v) { double m = 0; for (const double x : v) m = std::max(m, std::abs(x)); return m; }
double dot(const Vec& a, const Vec& b) { double s = 0; for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i]; return s; }
void normalize(Vec& v) { const double s = std::sqrt(dot(v, v)); for (double& x : v) x /= s; }

// The defining system at z = (x, p0, p1).
struct System {
    const ParametrizedMap& map;
    const CurveSettings& s;
    std::size_t n{};
    std::vector<int> winding;     // fixed along the curve
    double sign{};                // -1 for the flip test det(J + I), +1 for the fold test det(J - I)
    std::size_t evaluations{};

    bool isAngle(std::size_t i) const { return std::find(s.angles.begin(), s.angles.end(), i) != s.angles.end(); }

    // F = (r, g) and, when J is asked, the monodromy.
    Vec values(const Vec& z, Vec* J = nullptr) {
        Vec jac;
        const Vec x(z.begin(), z.begin() + std::ptrdiff_t(n));
        const Vec y = map(x, z[n], z[n + 1], &jac);
        ++evaluations;
        Vec F(n + 1);
        for (std::size_t i = 0; i < n; ++i) F[i] = y[i] - x[i] - (isAngle(i) ? s.anglePeriod * winding[i] : 0.0);
        Vec A = jac;
        for (std::size_t i = 0; i < n; ++i) A[i * n + i] -= sign;    // J - I (fold) or J + I (flip)
        F[n] = determinant(A, n);
        if (J) *J = std::move(jac);
        return F;
    }
    void setWinding(const Vec& z) {
        Vec jac;
        const Vec x(z.begin(), z.begin() + std::ptrdiff_t(n));
        const Vec y = map(x, z[n], z[n + 1], &jac);
        ++evaluations;
        winding.assign(n, 0);
        for (std::size_t i = 0; i < n; ++i) if (isAngle(i)) winding[i] = int(std::lround((y[i] - x[i]) / s.anglePeriod));
    }
    // F and the (n+1) x (n+2) Jacobian, row-major.
    Vec jacobian(const Vec& z, Vec& F, Vec* monodromy = nullptr) {
        Vec J;
        F = values(z, &J);
        const std::size_t m = n + 2;
        Vec D((n + 1) * m, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) D[i * m + j] = J[i * n + j] - (i == j ? 1.0 : 0.0);
        for (std::size_t j = 0; j < m; ++j) {
            const bool parameter = j >= n;
            const double h = s.differenceStep * std::max(1.0, std::abs(z[j]));
            Vec zp = z, zm = z;
            zp[j] += h; zm[j] -= h;
            const Vec Fp = values(zp), Fm = values(zm);
            if (parameter) for (std::size_t i = 0; i <= n; ++i) D[i * m + j] = (Fp[i] - Fm[i]) / (2 * h);
            else D[n * m + j] = (Fp[n] - Fm[n]) / (2 * h);
        }
        if (monodromy) *monodromy = std::move(J);
        return D;
    }
    // Unit kernel vector of D, oriented along `previous` (any nonzero vector of length n + 2).
    bool tangent(const Vec& D, const Vec& previous, Vec& t) const {
        const std::size_t m = n + 2;
        Vec A = D;
        A.insert(A.end(), previous.begin(), previous.end());
        Vec b(m, 0.0); b[m - 1] = 1;
        if (!solve(A, b, m, t)) return false;
        normalize(t);
        if (dot(t, previous) < 0) for (double& v : t) v = -v;
        return true;
    }
    CurvePoint point(const Vec& z, const Vec& t, const Vec& F, const Vec& J, double arclength) const {
        CurvePoint p;
        p.x.assign(z.begin(), z.begin() + std::ptrdiff_t(n));
        p.p0 = z[n]; p.p1 = z[n + 1];
        p.tangent = t; p.arclength = arclength;
        p.determinant = determinant(J, n);
        if (n == 2) p.trace = J[0] + J[3];
        p.residual = maxAbs(F);
        return p;
    }
};

Vec state(const CurvePoint& p) { Vec z = p.x; z.push_back(p.p0); z.push_back(p.p1); return z; }

// Newton on (F; t . (z - zPred)) = 0 from zPred. Returns iterations used, or 0 on failure.
std::size_t correct(System& sys, Vec& z, const Vec& t, Vec& F, Vec& D, Vec& J) {
    const std::size_t m = sys.n + 2;
    const Vec zPred = z;
    for (std::size_t it = 1; it <= sys.s.maxNewton; ++it) {
        D = sys.jacobian(z, F, &J);
        Vec A = D;
        A.insert(A.end(), t.begin(), t.end());
        Vec rhs(m);
        for (std::size_t i = 0; i <= sys.n; ++i) rhs[i] = -F[i];
        Vec dz(z.size());
        for (std::size_t i = 0; i < m; ++i) dz[i] = z[i] - zPred[i];
        rhs[m - 1] = -dot(t, dz);
        Vec step;
        if (!solve(A, rhs, m, step)) return 0;
        for (std::size_t i = 0; i < m; ++i) z[i] += step[i];
        if (!std::isfinite(maxAbs(z))) return 0;
        if (maxAbs(step) < 1e-11 * std::max(1.0, maxAbs(z)) || (maxAbs(F) < sys.s.tolerance && maxAbs(step) < 1e-8)) {
            D = sys.jacobian(z, F, &J);
            return maxAbs(F) < 100 * sys.s.tolerance ? it : 0;
        }
    }
    return 0;
}

bool collapsed(const CurveSettings& s, const System& sys, const Vec& z) {
    if (!s.halfMap) return false;
    const Vec x(z.begin(), z.begin() + std::ptrdiff_t(sys.n));
    const Vec y = s.halfMap(x, z[sys.n], z[sys.n + 1], nullptr);
    double d = 0;
    for (std::size_t i = 0; i < sys.n; ++i) {
        double e = y[i] - x[i];
        if (sys.isAngle(i)) e -= s.anglePeriod * std::round(e / s.anglePeriod);
        d = std::max(d, std::abs(e));
    }
    return d < s.collapseDistance;
}

// Bisection on the arclength from point a (with tangent ta) for the zero of tangent component c, which changes sign within
// `length`.
CurvePoint refineExtremum(System& sys, const Vec& za, const Vec& ta, double length, std::size_t c, double arclength) {
    double lo = 0, hi = length;
    const double sa = ta[c];
    Vec bestZ = za, bestT = ta, bestF, bestJ, F, D, J;
    for (int it = 0; it < 40 && hi - lo > 1e-13 * std::max(1.0, length); ++it) {
        const double mid = 0.5 * (lo + hi);
        Vec z = za;
        for (std::size_t i = 0; i < z.size(); ++i) z[i] += mid * ta[i];
        if (!correct(sys, z, ta, F, D, J)) break;
        Vec t;
        if (!sys.tangent(D, ta, t)) break;
        bestZ = z; bestT = t; bestF = F; bestJ = J;
        if ((t[c] > 0) == (sa > 0)) lo = mid; else hi = mid;
    }
    if (bestF.empty()) { bestF = sys.values(bestZ, &bestJ); }
    return sys.point(bestZ, bestT, bestF, bestJ, arclength + 0.5 * (lo + hi));
}

ParametrizedMap requireMap(const ParametrizedMap& m) {
    if (!m) throw std::invalid_argument("bifurcation curve: no map");
    return m;
}

}  // namespace

CurvePoint bifurcationStart(const ParametrizedMap& map, const CurveSettings& s, Vec x, double p0, double p1,
                            std::size_t* evaluations) {
    (void)requireMap(map);
    if (s.test != "flip" && s.test != "fold") throw std::invalid_argument("bifurcation curve: test is flip or fold");
    System sys{map, s, x.size()};
    sys.sign = s.test == "flip" ? -1.0 : 1.0;
    Vec z = x; z.push_back(p0); z.push_back(p1);
    sys.setWinding(z);
    const std::size_t n = sys.n, m = n + 1;   // unknowns (x, p1)
    Vec F, D, J;
    bool ok = false;
    for (std::size_t it = 0; it < 4 * s.maxNewton; ++it) {
        D = sys.jacobian(z, F, &J);
        Vec A(m * m);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < n; ++j) A[i * m + j] = D[i * (n + 2) + j];
            A[i * m + n] = D[i * (n + 2) + n + 1];
        }
        Vec rhs(m);
        for (std::size_t i = 0; i < m; ++i) rhs[i] = -F[i];
        Vec step;
        if (!solve(A, rhs, m, step)) break;
        const double cap = 0.2, len = maxAbs(step);
        const double scale = len > cap ? cap / len : 1.0;   // damped Newton
        for (std::size_t j = 0; j < n; ++j) z[j] += scale * step[j];
        z[n + 1] += scale * step[n];
        if (scale == 1.0 && len < 1e-11 * std::max(1.0, maxAbs(z))) { ok = true; break; }
    }
    D = sys.jacobian(z, F, &J);
    if (evaluations) *evaluations += sys.evaluations;
    if (!ok && !(maxAbs(F) < 100 * s.tolerance)) throw std::runtime_error("bifurcation curve: Newton did not converge at the start");
    Vec t;
    Vec guess(n + 2, 0.0); guess[n] = 1;   // orient toward increasing p0
    if (!sys.tangent(D, guess, t)) { guess.assign(n + 2, 0.0); guess[n + 1] = 1; if (!sys.tangent(D, guess, t)) throw std::runtime_error("bifurcation curve: singular start"); }
    return sys.point(z, t, F, J, 0);
}

CurvePoint bracketBifurcation(const ParametrizedMap& map, const CurveSettings& s, Vec x, double p0, double p1From, double p1To,
                              std::size_t steps, std::size_t settle, std::size_t* evaluations) {
    (void)requireMap(map);
    if (steps < 1) throw std::invalid_argument("bifurcation curve: scan needs at least one step");
    const std::size_t n = x.size();
    const double sign = s.test == "flip" ? -1.0 : 1.0;
    auto isAngle = [&](std::size_t i) { return std::find(s.angles.begin(), s.angles.end(), i) != s.angles.end(); };
    auto wrap = [&](Vec& v) { for (std::size_t i = 0; i < n; ++i) if (isAngle(i)) v[i] -= s.anglePeriod * std::round(v[i] / s.anglePeriod); };
    std::size_t evals = 0;
    for (std::size_t k = 0; k < settle; ++k) { x = map(x, p0, p1From, nullptr); wrap(x); ++evals; }
    double gPrev = 0, p1Prev = p1From;
    Vec xPrev;
    for (std::size_t k = 0; k <= steps; ++k) {
        const double p1 = p1From + (p1To - p1From) * double(k) / double(steps);
        // Newton on the cycle at (p0, p1).
        Vec J, y;
        bool ok = false;
        std::vector<int> w(n, 0);
        for (int it = 0; it < 30; ++it) {
            y = map(x, p0, p1, &J);
            ++evals;
            Vec r(n), A = J;
            for (std::size_t i = 0; i < n; ++i) {
                if (it == 0 && isAngle(i)) w[i] = int(std::lround((y[i] - x[i]) / s.anglePeriod));
                r[i] = -(y[i] - x[i] - (isAngle(i) ? s.anglePeriod * w[i] : 0.0));
                A[i * n + i] -= 1;
            }
            Vec dx;
            if (!solve(A, r, n, dx)) break;
            for (std::size_t i = 0; i < n; ++i) x[i] += dx[i];
            if (maxAbs(dx) < 1e-12 * std::max(1.0, maxAbs(x))) { ok = true; y = map(x, p0, p1, &J); ++evals; break; }
        }
        if (!ok) throw std::runtime_error("bifurcation curve: the cycle was lost in the scan at p1 = " + std::to_string(p1));
        Vec A = J;
        for (std::size_t i = 0; i < n; ++i) A[i * n + i] -= sign;
        const double g = determinant(A, n);
        if (k > 0 && (g > 0) != (gPrev > 0)) {
            const double f = gPrev / (gPrev - g);
            Vec guess = xPrev;
            for (std::size_t i = 0; i < n; ++i) guess[i] += f * (x[i] - xPrev[i]);
            auto p = bifurcationStart(map, s, guess, p0, p1Prev + f * (p1 - p1Prev), &evals);
            if (evaluations) *evaluations += evals;
            return p;
        }
        gPrev = g; p1Prev = p1; xPrev = x;
    }
    if (evaluations) *evaluations += evals;
    throw std::runtime_error("bifurcation curve: the test function does not change sign in the scan");
}

BifurcationCurveResult continueBifurcationCurve(const ParametrizedMap& map, const CurveSettings& s, const CurvePoint& start) {
    (void)requireMap(map);
    System sys{map, s, start.x.size()};
    sys.sign = s.test == "flip" ? -1.0 : 1.0;
    const Vec z0 = state(start);
    sys.setWinding(z0);
    BifurcationCurveResult res;
    res.start = start;
    const std::size_t n = sys.n;
    for (int direction : {1, -1}) {
        if (direction < 0 && (!s.bothDirections || res.closed)) break;
        CurveBranch branch;
        Vec z = z0, t = start.tangent;
        if (direction < 0) for (double& v : t) v = -v;
        double ds = s.initialStep, arclength = 0;
        branch.stop = "max_points";
        while (branch.points.size() < s.maxPoints) {
            Vec zn = z;
            for (std::size_t i = 0; i < zn.size(); ++i) zn[i] += ds * t[i];
            Vec F, D, J, tn;
            const std::size_t iterations = correct(sys, zn, t, F, D, J);
            if (!iterations || !sys.tangent(D, t, tn)) {
                ds *= 0.5;
                if (ds < s.minStep) { branch.stop = "step_too_small"; break; }
                continue;
            }
            Vec dz(zn.size());
            for (std::size_t i = 0; i < zn.size(); ++i) dz[i] = zn[i] - z[i];
            const double length = std::sqrt(dot(dz, dz));
            // Extrema of p0 (tips) and of p1 between z and zn.
            for (std::size_t c : {n, n + 1})
                if ((t[c] > 0) != (tn[c] > 0) && t[c] != 0) {
                    CurveExtremum e;
                    e.point = refineExtremum(sys, z, t, length, c, arclength);
                    const bool increasingBefore = t[c] > 0;
                    e.kind = std::string(c == n ? "p0" : "p1") + (increasingBefore ? "_max" : "_min");
                    e.branch = res.branches.size(); e.index = branch.points.size();
                    res.extrema.push_back(std::move(e));
                }
            arclength += length;
            z = zn; t = tn;
            branch.points.push_back(sys.point(z, t, F, J, arclength));
            if (z[n] < s.p0Range[0] || z[n] > s.p0Range[1] || z[n + 1] < s.p1Range[0] || z[n + 1] > s.p1Range[1]) {
                branch.stop = "left_parameter_box"; break;
            }
            if (collapsed(s, sys, z)) { branch.stop = "cycle_collapsed_to_half_period"; break; }
            Vec back(z.size());
            for (std::size_t i = 0; i < z.size(); ++i) back[i] = z[i] - z0[i];
            if (branch.points.size() > 10 && arclength > 20 * ds && std::sqrt(dot(back, back)) < 1.5 * ds) {
                res.closed = true; branch.stop = "closed"; break;
            }
            if (iterations <= 2) ds = std::min(1.5 * ds, s.maxStep);
            else if (iterations >= 5) ds *= 0.7;
        }
        res.branches.push_back(std::move(branch));
    }
    res.evaluations = sys.evaluations;
    return res;
}

ParametrizedMap taylorFamilyMap(const TaylorFamily& family) {
    struct Entry { std::shared_ptr<ODESystem> system; std::unique_ptr<TaylorPeriodMap> map; };
    struct Cache { std::map<std::pair<double, double>, Entry> maps; };
    auto cache = std::make_shared<Cache>();
    if (family.halfPeriods > 0 && family.settings.stepsPerPeriod % 2)
        throw std::invalid_argument("bifurcation curve: the half-period map needs an even steps_per_period");
    if (family.halfPeriods == 0 && family.periods == 0) throw std::invalid_argument("bifurcation curve: periods must be positive");
    const bool p0Amp = family.p0Name == "amplitude", p1Amp = family.p1Name == "amplitude";
    if (p0Amp && p1Amp) throw std::invalid_argument("bifurcation curve: the two parameters must differ");
    return [family, cache, p0Amp, p1Amp](const Vec& x, double p0, double p1, Vec* jacobian) -> Vec {
        const std::pair<double, double> key{p0Amp ? 0.0 : p0, p1Amp ? 0.0 : p1};
        auto it = cache->maps.find(key);
        if (it == cache->maps.end()) {
            if (cache->maps.size() > 64) cache->maps.clear();
            SystemConfiguration config = family.configuration;
            if (!p0Amp) config.parameters[family.p0Name] = p0 * family.p0Scale;
            if (!p1Amp) config.parameters[family.p1Name] = p1 * family.p1Scale;
            Entry e;
            e.system = createSystem(config);
            e.map = std::make_unique<TaylorPeriodMap>(*e.system, family.driver, family.settings);
            it = cache->maps.emplace(key, std::move(e)).first;
        }
        TaylorPeriodMap& m = *it->second.map;
        if (p0Amp) m.setAmplitude(p0 * family.p0Scale);
        else if (p1Amp) m.setAmplitude(p1 * family.p1Scale);
        if (family.halfPeriods == 0) return m.flow(x, family.periods, jacobian);
        Vec y = m.flowSteps(x, family.halfPeriods * family.settings.stepsPerPeriod / 2, jacobian);
        if (family.halfPeriods % 2) {
            const std::size_t n = y.size();
            for (std::size_t i = 0; i < n; ++i) {
                const double si = family.reflection.empty() ? -1.0 : family.reflection.at(i);
                y[i] *= si;
                if (jacobian) for (std::size_t j = 0; j < n; ++j) (*jacobian)[i * n + j] *= si;
            }
        }
        return y;
    };
}

}  // namespace dynsyslab::core
