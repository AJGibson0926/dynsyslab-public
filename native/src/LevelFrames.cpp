// Level frames of a forced oscillator near the accumulation amplitude (core/LevelFrames.hpp). Port of
// research/koopman-renormalization/henon-like-study/levels_wu.py (the 1-D reduction along the unstable manifold of the
// period-2^n saddle) and multipliers.py (the saddles: settled where they attract, then continued). Fixed-step DOP853 with the
// variational equation (Hairer, Norsett & Wanner, Solving ODEs I, 1993, II.10); Newton's method for the periodic orbits.
// The renormalization and its normalization follow Feigenbaum (1978, 1979), Collet & Eckmann (1980) and Lanford (1982);
// the Henon-like form behind the level choice is de Carvalho, Lyubich & Martens (2005). Floating point: design values.
#include "IntegratorTableaus.hpp"
#include "LevelFramesInternal.hpp"

#include <dynsyslab/core/LevelFrames.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <limits>
#include <string>
#include <utility>

namespace dynsyslab::core {
namespace {
using V2 = std::array<double, 2>;
using M2 = std::array<double, 4>;
constexpr double kPi = 3.14159265358979323846;
constexpr double kDelta = 4.669201609102990;   // Feigenbaum 1978: only extrapolates a missing flip

double wrap(double x) { return x - 2 * kPi * std::floor((x + kPi) / (2 * kPi)); }
V2 minus(const V2& a, const V2& b, bool angle) { return {angle ? wrap(a[0] - b[0]) : a[0] - b[0], a[1] - b[1]}; }

// The skew frame p = o + pi u + sigma e (levels.py Frame).
struct Frame {
    V2 o{}, u{}, e{};
    M2 inv{};
    bool angle{true};
    Frame() = default;
    Frame(V2 origin, V2 uu, V2 ee, bool a) : o(origin), angle(a) {
        const double nu = std::hypot(uu[0], uu[1]), ne = std::hypot(ee[0], ee[1]);
        u = {uu[0] / nu, uu[1] / nu}; e = {ee[0] / ne, ee[1] / ne};
        const double det = u[0] * e[1] - e[0] * u[1];
        if (!(std::abs(det) > 1e-12)) throw std::runtime_error("level frames: the saddle's eigenvectors are parallel");
        inv = {e[1] / det, -e[0] / det, -u[1] / det, u[0] / det};
    }
    [[nodiscard]] V2 coords(const V2& p) const {
        const V2 d = minus(p, o, angle);
        return {inv[0] * d[0] + inv[1] * d[1], inv[2] * d[0] + inv[3] * d[1]};
    }
    [[nodiscard]] V2 point(double pi, double sigma) const { return {o[0] + pi * u[0] + sigma * e[0], o[1] + pi * u[1] + sigma * e[1]}; }
};

struct Eigen { double unstable{}, stable{}; V2 vu{}, vs{}; };
Eigen saddleEigen(const M2& J) {
    const double tr = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2], disc = tr * tr / 4 - det;
    if (!(disc > 0)) throw std::runtime_error("level frames: the orbit is not a saddle (complex multipliers)");
    const double l1 = tr / 2 + std::sqrt(disc), l2 = tr / 2 - std::sqrt(disc);
    const auto vec = [&](double l) {
        V2 a{J[1], l - J[0]}, b{l - J[3], J[2]};
        const V2 v = std::hypot(a[0], a[1]) >= std::hypot(b[0], b[1]) ? a : b;
        const double n = std::hypot(v[0], v[1]);
        return V2{v[0] / n, v[1] / n};
    };
    Eigen out;
    out.unstable = std::abs(l1) >= std::abs(l2) ? l1 : l2;
    out.stable = std::abs(l1) >= std::abs(l2) ? l2 : l1;
    out.vu = vec(out.unstable); out.vs = vec(out.stable);
    return out;
}

// Newton's method on P^q(x) = x (angle differences modulo 2 pi).
V2 periodicPoint(const ChartOracle& o, double gamma, V2 x, int q, int steps, bool angle) {
    double last = 0;
    for (int it = 0; it < 60; ++it) {
        M2 J{};
        const V2 r = minus(oscillatorPower(o, x, gamma, q, steps, angle, &J), x, angle);
        const double a = J[0] - 1, b = J[1], c = J[2], d = J[3] - 1, det = a * d - b * c;
        if (!(std::abs(det) > 0)) break;
        const V2 dx{-(d * r[0] - b * r[1]) / det, -(-c * r[0] + a * r[1]) / det};
        x = {x[0] + dx[0], x[1] + dx[1]};
        if (angle) x[0] = wrap(x[0]);
        last = std::hypot(dx[0], dx[1]);
        if (last < 1e-13 * (1 + std::hypot(x[0], x[1]))) return x;
    }
    if (last < 1e-9) return x;
    throw std::runtime_error("level frames: Newton's method did not converge for the period-" + std::to_string(q) + " orbit");
}

// The period-2^k saddles at gamma, k = 0 .. levels (multipliers.py): settle where the cycle attracts, then continue.
std::vector<std::vector<V2>> saddles(const ChartOracle& o, double gamma, const LevelFrameOptions& opt) {
    if (opt.flips.size() < 2) throw std::invalid_argument("level frames: give at least the first two flips");
    std::vector<double> flips = opt.flips;
    while (int(flips.size()) <= opt.maxLevel) {
        const std::size_t m = flips.size();
        flips.push_back(flips[m - 1] + (flips[m - 1] - flips[m - 2]) / kDelta);
    }
    std::vector<std::vector<V2>> out;
    V2 x = opt.start;
    for (int k = 0; k <= opt.maxLevel; ++k) {
        const int q = 1 << k;
        const double g0 = k ? flips[std::size_t(k) - 1] + 0.4 * (flips[std::size_t(k)] - flips[std::size_t(k) - 1])
                            : flips[0] - 0.15 * (flips[1] - flips[0]);
        x = oscillatorPower(o, x, g0, 60 * q + 400, opt.steps, opt.angle);   // settle onto the attracting 2^k-cycle
        const V2 settled = periodicPoint(o, g0, x, q, opt.steps, opt.angle);
        V2 p = settled;
        const int pieces = 16;
        for (int i = 1; i <= pieces; ++i) p = periodicPoint(o, g0 + (gamma - g0) * i / pieces, p, q, opt.steps, opt.angle);
        std::vector<V2> orbit{p};
        for (int j = 1; j < q; ++j) orbit.push_back(oscillatorPower(o, orbit.back(), gamma, 1, opt.steps, opt.angle));
        out.push_back(orbit);
        x = settled;
    }
    return out;
}

struct Branch { std::vector<double> pi, sigma; };
// The monotone-in-pi piece of W^u through the anchor (coordinate 0), cut at the first turning point on each side.
Branch branchOf(const Frame& f, const std::vector<V2>& pts, const std::vector<double>& coord) {
    Branch b;
    for (int side : {1, -1}) {
        std::vector<std::size_t> idx;
        for (std::size_t i = 0; i < pts.size(); ++i) if ((coord[i] > 0 ? 1 : -1) == side) idx.push_back(i);
        std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t c) { return std::abs(coord[a]) < std::abs(coord[c]); });
        if (idx.size() < 2) continue;
        std::vector<V2> c;
        for (auto i : idx) c.push_back(f.coords(pts[i]));
        // Follow the side up to its fold: keep the points that advance pi; a step back counts as the fold only when it
        // exceeds 5% of the distance advanced so far. (levels_wu.py stopped at the first step back; the ordering by the
        // linear coordinate s a_u^k is only nearly monotone near the saddle, and for Duffing that cut the side early.)
        const double d = c[1][0] > c[0][0] ? 1 : -1;
        double best = c[0][0];
        b.pi.push_back(c[0][0]); b.sigma.push_back(c[0][1]);
        for (std::size_t i = 1; i < c.size(); ++i) {
            const double advance = (c[i][0] - best) * d;
            if (advance > 0) { best = c[i][0]; b.pi.push_back(c[i][0]); b.sigma.push_back(c[i][1]); }
            else if (-advance > 0.05 * std::abs(best - c[0][0])) break;
        }
    }
    return b;
}

std::vector<double> transversal(const Branch& b, double c, double lam, int degree, double* residual, int* used) {
    std::vector<double> t, s;
    for (std::size_t i = 0; i < b.pi.size(); ++i) {
        const double ti = (b.pi[i] - c) / lam;
        if (ti > -0.33 && ti < 0.97) { t.push_back(ti); s.push_back(b.sigma[i]); }
    }
    if (int(t.size()) <= degree + 2) throw std::runtime_error("level frames: too few branch points away from the folds");
    *used = int(t.size());
    return levels::polyFit(t, s, degree, residual);
}
}  // namespace

std::array<double, 2> oscillatorPower(const ChartOracle& o, std::array<double, 2> x, double gamma, int periods, int steps, bool angle,
                                      std::array<double, 4>* jacobian) {
    const double h = 2 * kPi / o.omega / steps;
    using S = std::array<double, 6>;   // x, v, then the columns (dx, dv) of DP
    const auto field = [&](double t, const S& z) {
        const double force = o.a * std::sin(z[0]) + o.linear * z[0] + o.cubic * z[0] * z[0] * z[0] - o.bias;
        const double stiff = o.a * std::cos(z[0]) + o.linear + 3 * o.cubic * z[0] * z[0];
        return S{z[1], -o.beta * z[1] - force + o.kappa * gamma * std::cos(o.omega * t + o.phase),
                 z[3], -o.beta * z[3] - stiff * z[2], z[5], -o.beta * z[5] - stiff * z[4]};
    };
    S z{x[0], x[1], 1, 0, 0, 1};
    M2 total{1, 0, 0, 1};
    for (int p = 0; p < periods; ++p) {
        z[2] = 1; z[3] = 0; z[4] = 0; z[5] = 1;
        for (int k = 0; k < steps; ++k) {   // fixed-step DOP853 (Hairer, Norsett & Wanner 1993, sec. II.10), as levels_wu.py
            const double t = k * h;
            S stage[12];
            for (int i = 0; i < 12; ++i) {
                S y = z;
                for (int j = 0; j < i; ++j)
                    if (detail::tableau::dop853A[i][j] != 0)
                        for (int q = 0; q < 6; ++q) y[q] += h * detail::tableau::dop853A[i][j] * stage[j][q];
                stage[i] = field(t + detail::tableau::dop853C[i] * h, y);
            }
            for (int i = 0; i < 12; ++i)
                if (detail::tableau::dop853B[i] != 0)
                    for (int q = 0; q < 6; ++q) z[q] += h * detail::tableau::dop853B[i] * stage[i][q];
        }
        if (angle) z[0] = wrap(z[0]);
        if (jacobian) {   // DP of this period, row-major [[dx/dx0, dx/dv0], [dv/dx0, dv/dv0]], times the product so far
            const M2 step{z[2], z[4], z[3], z[5]};
            total = {step[0] * total[0] + step[1] * total[2], step[0] * total[1] + step[1] * total[3],
                     step[2] * total[0] + step[3] * total[2], step[2] * total[1] + step[3] * total[3]};
        }
    }
    if (jacobian) *jacobian = total;
    return {z[0], z[1]};
}

std::vector<LevelFrameRow> levelFrames(const ChartOracle& o, double gamma, const LevelFrameOptions& opt, std::string* stopped) {
    if (opt.maxLevel < 1 || opt.maxLevel > 10) throw std::invalid_argument("level frames: max_level must be in 1..10");
    const auto orbits = saddles(o, gamma, opt);
    const double g1 = feigenbaumReal(1.0), alpha = 1 / g1;
    std::vector<LevelFrameRow> rows;
    Frame frame;
    V2 crit{};
    double lamGuess = opt.window;
    for (int n = 0; n <= opt.maxLevel; ++n) try {
        const int N = 1 << n;
        const auto& orbit = orbits[std::size_t(n)];
        std::size_t j = 0;
        if (n > 0) {   // the orbit point nearest the previous critical point
            double best = 1e300;
            for (std::size_t i = 0; i < orbit.size(); ++i) {
                const V2 d = minus(orbit[i], crit, opt.angle);
                if (std::hypot(d[0], d[1]) < best) { best = std::hypot(d[0], d[1]); j = i; }
            }
        }
        const V2 p = orbit[j];
        M2 J{};
        (void)oscillatorPower(o, p, gamma, N, opt.steps, opt.angle, &J);
        const Eigen eig = saddleEigen(J);
        if (n == 0) {
            frame = Frame(p, eig.vu, eig.vs, opt.angle);
            if (!(lamGuess > 0)) {   // the spread of the period-2 saddle along u
                const auto& two = orbits[1];
                lamGuess = std::abs(frame.coords(two[0])[0] - frame.coords(two[1])[0]);
            }
        }
        // W^u(p) of F = P^N: seeds on one fundamental domain of F^2, iterated m times; iterates k >= kMin lie on W^u.
        const double au = eig.unstable, s0 = 0.01 * std::abs(lamGuess);
        const int m = int(std::ceil(std::log(opt.reach * std::abs(lamGuess) / s0) / std::log(std::abs(au)))) + 1;
        const int kMin = n == 0 ? 6 : n == 1 ? 3 : 2;
        std::vector<V2> X, pts;
        std::vector<double> s, coord;
        for (int i = 0; i < opt.seeds; ++i) {
            s.push_back(s0 * std::pow(std::abs(au), 2.0 * i / opt.seeds));
            X.push_back({p[0] + s.back() * eig.vu[0], p[1] + s.back() * eig.vu[1]});
        }
        for (int k = 1; k <= m; ++k)
            for (std::size_t i = 0; i < X.size(); ++i) {
                X[i] = oscillatorPower(o, X[i], gamma, N, opt.steps, opt.angle);
                if (k >= kMin) { pts.push_back(X[i]); coord.push_back(s[i] * std::pow(au, k)); }
            }
        const Branch br = branchOf(frame, pts, coord);
        if (br.pi.size() < 8) throw std::runtime_error("level frames: the unstable branch at level " + std::to_string(n) + " is too short");
        // first window from the branch's two folds: the critical value t = 1 (the end nearer the saddle) and its image g(1)
        const double pp = frame.coords(p)[0];
        double e0 = *std::min_element(br.pi.begin(), br.pi.end()), e1 = *std::max_element(br.pi.begin(), br.pi.end());
        if (std::abs(e1 - pp) < std::abs(e0 - pp)) std::swap(e0, e1);
        double lam = (e0 - e1) / (1 - g1), c = e0 - lam;
        LevelFrameRow row;
        row.n = n; row.N = N; row.unstableMultiplier = au; row.anchor = p;
        row.jacobian = std::exp(-o.beta * N * 2 * kPi / o.omega);
        row.branchPoints = int(br.pi.size());
        row.frame.origin = frame.o; row.frame.u = frame.u; row.frame.e = frame.e;
        if (n == 0) {   // P itself: no reliable 1-D reduction, only the window for the next level's anchor
            std::size_t k = 0;
            for (std::size_t i = 0; i < br.pi.size(); ++i) if (std::abs(br.pi[i] - c) < std::abs(br.pi[k] - c)) k = i;
            crit = frame.point(br.pi[k], br.sigma[k]);
            row.frame.critical = crit; row.frame.lambda = lam; row.frame.piC = c;
            rows.push_back(row);
            lamGuess = lam / alpha;
            continue;
        }
        const int M = opt.nodes;
        struct Attempt {
            int degree{0};
            double c{0}, lam{0}, resid{0};
            int used{0};
            std::vector<double> pin, fv, gam;
            levels::Normalized f;
            levels::Conjugacy conj;
        };
        // f on the Lobatto nodes of the window c + lam t, t in [-1.28, 1.15], along the transversal of `degree`.
        const auto sample = [&](Attempt& a, double cc, double ll) {
            a.gam = transversal(br, cc, ll, a.degree, &a.resid, &a.used);
            a.pin.assign(std::size_t(M), 0); a.fv.assign(std::size_t(M), 0);
            for (int i = 0; i < M; ++i) {
                const double t = -0.065 + 1.215 * std::cos(kPi * double(M - 1 - i) / (M - 1));
                a.pin[std::size_t(i)] = cc + ll * t;
                const V2 q = frame.point(a.pin[std::size_t(i)], levels::polyValue(a.gam, t));
                a.fv[std::size_t(i)] = frame.coords(oscillatorPower(o, q, gamma, N, opt.steps, opt.angle))[0];
            }
            for (double v : a.fv) if (!std::isfinite(v)) throw std::runtime_error("level frames: the window leaves the basin");
            a.c = cc; a.lam = ll;
            return levels::normalize(a.pin, a.fv, cc);
        };
        const auto attempt = [&](int degree) {
            Attempt a;
            a.degree = degree;
            // Which branch end is the critical value: levels_wu.py took the end nearer the saddle. That holds for the
            // pendulum but not always for Duffing's double well, so both are tried and the window whose normalized
            // Lambda agrees with it (Lambda / lam nearest 1) is kept.
            const double lamB = (e1 - e0) / (1 - g1), cB = e1 - lamB;
            double best = std::numeric_limits<double>::infinity(), cc = c, ll = lam;
            for (const auto& [c0, l0] : {std::pair{c, lam}, std::pair{cB, lamB}}) {
                try {
                    const auto trial = sample(a, c0, l0);
                    const double miss = std::abs(trial.lambda / l0 - 1);
                    if (std::isfinite(miss) && miss < best) { best = miss; cc = trial.xc; ll = trial.lambda; }
                } catch (const std::exception&) {}
            }
            if (!std::isfinite(best)) throw std::runtime_error("level frames: no window gives a unimodal map");
            for (int pass = 1; pass < 3; ++pass) {   // recentre the window on the critical point; the frame stays fixed
                a.f = sample(a, cc, ll);
                if (pass < 2) { cc = a.f.xc; ll = a.f.lambda; }
            }
            a.conj = levels::conjugacy([&](double t) { return a.f(t); }, opt.conjugacyTerms);
            if (!std::isfinite(a.conj.distance)) throw std::runtime_error("level frames: no conjugacy");
            return a;
        };
        // The transversal extends W^u beyond its folds to the whole window. Any smooth transversal gives the 1-D map up
        // to a smooth change of coordinate and O(b^N), which the conjugacy absorbs. levels_wu.py used degree 6, kept here
        // when it gives a conjugacy distance below 0.1; where it fails or extrapolates wildly (W^u strongly curved, Duffing at levels 1 and 2) the degrees below
        // it are tried and the one with the smallest conjugacy distance is kept (autoDegree).
        Attempt best;
        best.conj.distance = std::numeric_limits<double>::infinity();
        std::string lastError = "level frames: no transversal degree works";
        for (int d = opt.transversalDegree; d >= (opt.autoDegree ? 2 : opt.transversalDegree); --d) {
            try {
                Attempt a = attempt(d);
                if (a.conj.distance < best.conj.distance) best = std::move(a);
                if (d == opt.transversalDegree && a.conj.distance < 0.1) break;   // the default degree works: keep it
            } catch (const std::exception& e) { lastError = e.what(); }
        }
        if (!std::isfinite(best.conj.distance)) throw std::runtime_error(lastError);
        const auto& f = best.f;
        const auto ftil = [&](double t) { return f(t); };
        row.nodesPi = best.pin; row.nodesValue = best.fv;
        row.transversalDegree = best.degree;
        double raw = 0;
        for (int i = 0; i <= 2000; ++i) { const double t = -1 + i / 1000.0; raw = std::max(raw, std::abs(ftil(t) - feigenbaumReal(t))); }
        const auto& conj = best.conj;
        row.distanceRaw = raw;
        row.distanceConjugate = conj.distance;
        row.conjugacy = conj.a;
        row.discConjugate = levels::discEstimate([&](double t) {
            return levels::conjugacyH(conj.a, ftil(t)) - feigenbaumReal(levels::conjugacyH(conj.a, t)); }, opt.discRadius);
        row.fixedPointMultiplier = levels::fixedPointMultiplier(ftil);
        for (int i = 0; i <= 200; ++i) {   // the conjugated difference on [-1, 1], for refineAccumulation
            const double t = -1 + i / 100.0;
            row.residual.push_back(levels::conjugacyH(conj.a, ftil(t)) - feigenbaumReal(levels::conjugacyH(conj.a, t)));
        }
        row.transversalResidual = best.resid;
        crit = frame.point(f.xc, levels::polyValue(best.gam, (f.xc - best.c) / best.lam));
        row.frame.critical = crit; row.frame.lambda = f.lambda; row.frame.piC = f.xc;
        rows.push_back(row);
        lamGuess = f.lambda / alpha;
    } catch (const std::exception& e) {   // keep the levels found so far; levels 0 and 1 are required
        const std::string why = "level " + std::to_string(n) + ": " + e.what();
        if (n <= 1 || !stopped) throw std::runtime_error(why);
        *stopped = why;
        break;
    }
    return rows;
}

// Off the accumulation amplitude the level-n map leaves g along the unstable direction of renormalization, by about
// (gamma - gamma_inf) delta^n (Feigenbaum 1978; Collet, Eckmann & Koch 1981 for dissipative maps of the plane), while
// the other directions shrink. So the conjugated difference r_n(gamma) at the deepest level is nearly affine in gamma:
// r_n(gamma) ~ r_n(gamma_0) + (gamma - gamma_0) w, w by a forward difference, and the gamma minimizing |r_n| in least
// squares is a Newton step on the unstable coordinate. Two steps; the rows at the final gamma are returned.
AccumulationRefinement refineAccumulation(const ChartOracle& map, double gamma0, double step, const LevelFrameOptions& options,
                                          std::string* stopped) {
    AccumulationRefinement r;
    r.gamma = gamma0;
    r.rows = levelFrames(map, gamma0, options, stopped);
    for (int iteration = 0; iteration < 2; ++iteration) {
        std::size_t top = 0;
        for (std::size_t k = 0; k < r.rows.size(); ++k) if (!r.rows[k].residual.empty()) top = k;
        if (top < 2) return r;   // no level deep enough to see the unstable direction
        LevelFrameOptions o = options;
        o.maxLevel = int(top);
        std::string ignored;
        const auto shifted = levelFrames(map, r.gamma + step, o, &ignored);
        if (shifted.size() <= top || shifted[top].residual.size() != r.rows[top].residual.size()) return r;
        const auto& r0 = r.rows[top].residual;
        double rw = 0, ww = 0;
        for (std::size_t i = 0; i < r0.size(); ++i) {
            const double w = (shifted[top].residual[i] - r0[i]) / step;
            rw += r0[i] * w; ww += w * w;
        }
        if (!(ww > 0)) return r;
        const double delta = -rw / ww;
        r.level = int(top);
        r.steps.push_back(delta);
        std::string why;
        auto rows = levelFrames(map, r.gamma + delta, options, &why);
        const auto distance = [&](const std::vector<LevelFrameRow>& v) {
            return v.size() > top ? v[top].distanceConjugate : std::numeric_limits<double>::infinity(); };
        if (!(distance(rows) < distance(r.rows))) break;   // no improvement: keep the previous amplitude
        r.gamma += delta;
        r.rows = std::move(rows);
        if (stopped) *stopped = why;
        step = std::max(std::abs(delta) / 4, 1e-12 * std::abs(r.gamma));
    }
    return r;
}

}  // namespace dynsyslab::core
