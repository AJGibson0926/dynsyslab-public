// One-dimensional profiles of the renormalizations of a planar period map (ForcedRenormalization.hpp).
// de Carvalho, Lyubich & Martens 2005 (J. Stat. Phys. 121:611) for the Henon-like structure; Lanford 1982 (Bull. AMS 6:427)
// for the even fixed point the profiles are compared with.
#include <dynsyslab/core/ForcedRenormalization.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

std::array<double, 2> delta(const std::vector<double>& z, const std::vector<double>& x0, const StroboscopicSettings& s) {
    std::array<double, 2> d{z[0] - x0[0], z[1] - x0[1]};
    for (const auto a : s.angles) if (a < 2) d[a] -= 2 * kPi * std::round(d[a] / (2 * kPi));
    return d;
}

double dot(const std::vector<double>& l, const std::array<double, 2>& d) { return l[0] * d[0] + l[1] * d[1]; }

std::array<double, 4> product(const std::array<double, 4>& a, const std::array<double, 4>& b) {   // a b, row-major 2x2
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}

struct Eigen2 {
    double unstable{}, stable{};
    std::vector<double> vu, vs, lu, ls;
};

// Real saddle eigen-decomposition of a 2x2 matrix; left vectors scaled so that l_u.v_u = l_s.v_s = 1.
Eigen2 saddle(const std::array<double, 4>& m, double det) {
    const double tr = m[0] + m[3], disc = tr * tr / 4 - det;
    if (disc <= 0) throw std::runtime_error("renormalization profile: the cycle is not a saddle (complex multipliers)");
    const double r = std::sqrt(disc), a = tr / 2 + r, b = tr / 2 - r;
    Eigen2 e;
    e.unstable = std::abs(a) >= std::abs(b) ? a : b;
    e.stable = det / e.unstable;
    if (!(std::abs(e.unstable) > 1 && std::abs(e.stable) < 1)) throw std::runtime_error("renormalization profile: the cycle is not a saddle");
    auto right = [&](double mu) {
        std::vector<double> v = std::abs(m[1]) + std::abs(mu - m[0]) > std::abs(mu - m[3]) + std::abs(m[2])
                                    ? std::vector<double>{m[1], mu - m[0]} : std::vector<double>{mu - m[3], m[2]};
        const double n = std::hypot(v[0], v[1]);
        return std::vector<double>{v[0] / n, v[1] / n};
    };
    auto left = [&](double mu, const std::vector<double>& v) {
        std::vector<double> l = std::abs(mu - m[3]) + std::abs(m[1]) > std::abs(m[2]) + std::abs(mu - m[0])
                                    ? std::vector<double>{mu - m[3], m[1]} : std::vector<double>{m[2], mu - m[0]};
        const double s = l[0] * v[0] + l[1] * v[1];
        return std::vector<double>{l[0] / s, l[1] / s};
    };
    e.vu = right(e.unstable); e.vs = right(e.stable);
    e.lu = left(e.unstable, e.vu); e.ls = left(e.stable, e.vs);
    return e;
}

// Local Lagrange interpolation of degree 5 in sorted abscissae (extrapolates a little past the ends).
double interpolate(const std::vector<double>& x, const std::vector<double>& f, double at) {
    const std::size_t n = x.size();
    std::size_t i = std::size_t(std::lower_bound(x.begin(), x.end(), at) - x.begin());
    const std::size_t width = std::min<std::size_t>(6, n);
    std::size_t lo = i >= width / 2 ? i - width / 2 : 0;
    if (lo + width > n) lo = n - width;
    double s = 0;
    for (std::size_t a = lo; a < lo + width; ++a) {
        double w = 1;
        for (std::size_t b = lo; b < lo + width; ++b) if (b != a) w *= (at - x[b]) / (x[a] - x[b]);
        s += w * f[a];
    }
    return s;
}

// The extremum of f near index k: a least-squares quartic over the neighbouring samples, then Newton on its derivative.
std::array<double, 2> extremum(const std::vector<double>& x, const std::vector<double>& f, std::size_t k) {
    const std::size_t lo = k >= 8 ? k - 8 : 0, hi = std::min(x.size(), k + 9);
    const double c = x[k], w = std::max(std::abs(x[hi - 1] - c), std::abs(x[lo] - c));
    constexpr std::size_t d = 5;   // quartic: 5 coefficients
    std::array<double, d * d> a{};
    std::array<double, d> rhs{};
    for (std::size_t i = lo; i < hi; ++i) {
        const double u = (x[i] - c) / w;
        std::array<double, d> p{1, u, u * u, u * u * u, u * u * u * u};
        for (std::size_t r = 0; r < d; ++r) { rhs[r] += p[r] * f[i]; for (std::size_t q = 0; q < d; ++q) a[r * d + q] += p[r] * p[q]; }
    }
    for (std::size_t col = 0; col < d; ++col) {   // Gaussian elimination with partial pivoting
        std::size_t piv = col;
        for (std::size_t r = col + 1; r < d; ++r) if (std::abs(a[r * d + col]) > std::abs(a[piv * d + col])) piv = r;
        for (std::size_t q = 0; q < d; ++q) std::swap(a[piv * d + q], a[col * d + q]);
        std::swap(rhs[piv], rhs[col]);
        for (std::size_t r = col + 1; r < d; ++r) {
            const double m = a[r * d + col] / a[col * d + col];
            for (std::size_t q = col; q < d; ++q) a[r * d + q] -= m * a[col * d + q];
            rhs[r] -= m * rhs[col];
        }
    }
    std::array<double, d> p{};
    for (std::size_t r = d; r-- > 0;) { double s = rhs[r]; for (std::size_t q = r + 1; q < d; ++q) s -= a[r * d + q] * p[q]; p[r] = s / a[r * d + r]; }
    double u = 0;
    for (int it = 0; it < 50; ++it) {
        const double d1 = p[1] + 2 * p[2] * u + 3 * p[3] * u * u + 4 * p[4] * u * u * u;
        const double d2 = 2 * p[2] + 6 * p[3] * u + 12 * p[4] * u * u;
        if (d2 == 0) break;
        const double step = d1 / d2;
        u -= step;
        if (std::abs(step) < 1e-15) break;
    }
    const double value = p[0] + u * (p[1] + u * (p[2] + u * (p[3] + u * p[4])));
    return {c + w * u, value};
}

// True when the sequence changes direction away from its first and last few samples.
bool folds(const std::vector<double>& v) {
    if (v.size() < 12) return false;
    double range = 0;
    for (const double x : v) range = std::max(range, std::abs(x - v.front()));
    const double tol = 1e-7 * std::max(range, 1e-300);
    int direction = 0;
    for (std::size_t i = 4; i + 4 < v.size(); ++i) {
        const double d = v[i + 1] - v[i];
        if (std::abs(d) <= tol) continue;
        const int sd = d > 0 ? 1 : -1;
        if (direction != 0 && sd != direction) return true;
        direction = sd;
    }
    return false;
}

struct Arc {
    std::vector<double> sigma, image, tau;           // sorted by sigma
    std::vector<std::vector<double>> states;         // the arc points, same order
    std::vector<std::array<double, 2>> folded;       // (sigma, tau) of folded-strand points past each fold
};

}  // namespace

RenormalizationProfile renormalizationProfile(const ODESystem& system, const SinusoidalDriver& driver,
                                              const StroboscopicSettings& s, const ForcedOrbit& given,
                                              const FeigenbaumFixedPoint& fixed, const RenormalizationProfileOptions& o) {
    if (given.period == 0 || given.period != given.points.size()
        || std::any_of(given.points.begin(), given.points.end(), [](const auto& point) { return point.size() != 2; }))
        throw std::invalid_argument("renormalization profile: needs a planar cycle");
    if (o.seeds < 16 || o.gridPoints < 11) throw std::invalid_argument("renormalization profile: too few seeds or grid points");
    const std::size_t p = given.period;
    RenormalizationProfile out;
    // Monodromies of one period at every cycle point (they give D P^p at each point by cyclic products).
    std::vector<std::array<double, 4>> step(p);
    // Determinants multiply exactly. Computing det from the full product instead
    // loses the small multiplier to cancellation when the product is nearly rank one.
    double determinant = 1.0;
    for (std::size_t j = 0; j < p; ++j) {
        std::vector<double> m;
        (void)stroboscopicMap(system, driver, s, given.points[j], &m);
        step[j] = {m[0], m[1], m[2], m[3]};
        determinant *= std::fma(m[0], m[3], -m[1] * m[2]);
    }
    out.periodsIntegrated += p;
    auto monodromyAt = [&](std::size_t i) {
        std::array<double, 4> m{1, 0, 0, 1};
        for (std::size_t k = 0; k < p; ++k) m = product(step[(i + k) % p], m);
        return m;
    };
    auto P = [&](std::vector<double> z, std::size_t times) {
        for (std::size_t k = 0; k < times; ++k) z = stroboscopicMap(system, driver, s, z);
        return z;
    };

    auto buildArc = [&](std::size_t i, Eigen2& e) {
        const auto& x0 = given.points[i];
        e = saddle(monodromyAt(i), determinant);
        Arc arc;
        const double ratio = std::pow(e.unstable * e.unstable, 1.0 / double(o.seeds));
        std::vector<std::vector<double>> band(o.seeds);
        for (std::size_t j = 0; j < o.seeds; ++j) {
            const double t = o.seedOffset * std::pow(ratio, double(j));
            band[j] = {x0[0] + t * e.vu[0], x0[1] + t * e.vu[1]};
        }
        // Per side: intrinsic order is band n (same parity), seed ascending. Track |sigma| until it turns.
        struct Side { std::vector<std::size_t> bandOf, seedOf; std::vector<double> sigma, tau; bool folded{false}; std::size_t foldAt{}; std::size_t foldBand{}; };
        std::array<Side, 2> side;   // 0: positive seeds' side (even bands), 1: odd bands
        std::vector<std::vector<std::vector<double>>> bands;
        bands.push_back(band);
        for (std::size_t n = 0; n < o.maxBands; ++n) {
            Side& sd = side[n % 2];
            if (!sd.folded) {
                for (std::size_t j = 0; j < o.seeds; ++j) {
                    const auto d = delta(bands[n][j], x0, s);
                    sd.bandOf.push_back(n); sd.seedOf.push_back(j);
                    sd.sigma.push_back(dot(e.lu, d)); sd.tau.push_back(dot(e.ls, d));
                    const std::size_t q = sd.sigma.size() - 1;
                    if (!sd.folded && q > 0 && std::abs(sd.sigma[q]) < std::abs(sd.sigma[q - 1])) {
                        sd.folded = true; sd.foldAt = q - 1; sd.foldBand = sd.bandOf[q - 1];
                    }
                }
            }
            const bool done = side[0].folded && side[1].folded &&
                              bands.size() > std::max(side[0].foldBand, side[1].foldBand) + 1;
            if (done) break;
            std::vector<std::vector<double>> next(o.seeds);
            for (std::size_t j = 0; j < o.seeds; ++j) next[j] = P(bands[n][j], p);
            out.periodsIntegrated += o.seeds * p;
            bands.push_back(std::move(next));
        }
        if (!side[0].folded || !side[1].folded) throw std::runtime_error("renormalization profile: the unstable manifold did not fold within maxBands");
        // The arc: both sides up to their folds, with the images from the next band; x0 itself in the middle.
        std::vector<std::array<double, 3>> rows;   // sigma, image, tau
        std::vector<std::vector<double>> states;
        rows.push_back({0.0, 0.0, 0.0});
        states.push_back(x0);
        for (const auto& sd : side) {
            for (std::size_t q = 0; q <= sd.foldAt; ++q) {
                const auto& img = bands[sd.bandOf[q] + 1][sd.seedOf[q]];
                rows.push_back({sd.sigma[q], dot(e.lu, delta(img, x0, s)), sd.tau[q]});
                states.push_back(bands[sd.bandOf[q]][sd.seedOf[q]]);
            }
            for (std::size_t q = sd.foldAt + 1; q < sd.sigma.size(); ++q) arc.folded.push_back({sd.sigma[q], sd.tau[q]});
        }
        std::vector<std::size_t> order(rows.size());
        for (std::size_t q = 0; q < order.size(); ++q) order[q] = q;
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return rows[a][0] < rows[b][0]; });
        for (const auto q : order) {
            if (!arc.sigma.empty() && rows[q][0] <= arc.sigma.back()) continue;   // drop repeated abscissae
            arc.sigma.push_back(rows[q][0]); arc.image.push_back(rows[q][1]); arc.tau.push_back(rows[q][2]);
            arc.states.push_back(states[q]);
        }
        return arc;
    };

    std::size_t index = 0;
    Eigen2 e;
    Arc arc = buildArc(0, e);
    if (o.locateCriticalBox && p > 1) {
        // Push a subsample of x0's arc forward one period at a time; the first step that folds it marks the critical box.
        std::vector<std::vector<double>> pts;
        const std::size_t stride = std::max<std::size_t>(1, arc.states.size() / 300);
        for (std::size_t q = 0; q < arc.states.size(); q += stride) pts.push_back(arc.states[q]);
        std::size_t critical = p - 1;
        for (std::size_t i = 1; i < p; ++i) {
            for (auto& z : pts) z = P(z, 1);
            out.periodsIntegrated += pts.size();
            const auto ei = saddle(monodromyAt(i), determinant);
            std::vector<double> proj;
            for (const auto& z : pts) proj.push_back(dot(ei.lu, delta(z, given.points[i], s)));
            if (folds(proj)) { critical = i - 1; break; }
        }
        if (critical != 0) { index = critical; arc = buildArc(index, e); }
    }
    out.cyclePoint = index;
    out.orbit = given;
    std::rotate(out.orbit.points.begin(), out.orbit.points.begin() + std::ptrdiff_t(index), out.orbit.points.end());
    const auto m = monodromyAt(index);
    out.orbit.monodromy.assign(m.begin(), m.end());
    out.unstable = e.unstable; out.stable = e.stable;
    out.unstableVector = e.vu; out.stableVector = e.vs; out.leftUnstable = e.lu; out.leftStable = e.ls;
    out.arc = arc.sigma; out.image = arc.image;

    // Critical point: the interior extremum of the 1D map.
    const auto mx = std::size_t(std::max_element(arc.image.begin(), arc.image.end()) - arc.image.begin());
    const auto mn = std::size_t(std::min_element(arc.image.begin(), arc.image.end()) - arc.image.begin());
    const std::size_t n = arc.sigma.size();
    const bool interiorMax = mx > 2 && mx + 3 < n;
    const std::size_t k = interiorMax ? mx : mn;
    if (!(k > 2 && k + 3 < n)) throw std::runtime_error("renormalization profile: no interior critical point on the arc");
    const auto c = extremum(arc.sigma, arc.image, k);
    out.criticalPoint = c[0]; out.criticalValue = c[1];
    const double A = c[1] - c[0];
    out.scale = A;
    const double e1 = (arc.sigma.front() - c[0]) / A, e2 = (arc.sigma.back() - c[0]) / A;
    out.leftEnd = std::min(e1, e2); out.rightEnd = std::max(e1, e2);
    out.normalizedFixedPoint = -c[0] / A;
    auto h = [&](double x) { return (interpolate(arc.sigma, arc.image, c[0] + A * x) - c[0]) / A; };

    const double g1 = h(1.0);   // about leftEnd: the image of the fold is the other fold
    for (std::size_t q = 0; q < o.gridPoints; ++q) {
        const double x = out.leftEnd + (out.rightEnd - out.leftEnd) * double(q) / double(o.gridPoints - 1);
        out.x.push_back(x); out.h.push_back(h(x));
        if (x >= std::max(out.leftEnd, g1) && x <= std::min(out.rightEnd, 1.0))
            out.distanceAffine = std::max(out.distanceAffine, std::abs(out.h.back() - evaluateEvenChebyshev(fixed.coefficients, x)));
    }
    // Aligned even form E(h) = w h w^{-1}, w = u*^{-1} o u_h, with u_h(x) = sign(x) sqrt((1 - h(x)) / k) and u* the same for
    // g*. E(g*) = g*, and E(h) is even. Closed form: with arg = 1 - (k/k*)(1 - g*(y)),
    // E(h)(y) = sign(arg) G^{-1}(1 - (k*/k)(1 - h(arg))), G^{-1} the inverse of g* on [0, 1].
    const double kk = 1 - g1, ks = 1 - evaluateEvenChebyshev(fixed.coefficients, 1.0);
    auto inverse = [&](double v) {   // x in [0, 1] with g*(x) = v; g* decreases there
        double lo = 0, hi = 1;
        for (int it = 0; it < 60; ++it) {
            const double m = (lo + hi) / 2;
            (evaluateEvenChebyshev(fixed.coefficients, m) > v ? lo : hi) = m;
        }
        double x = (lo + hi) / 2;
        for (int it = 0; it < 3; ++it) {
            const double d = derivativeEvenChebyshev(fixed.coefficients, x);
            if (d == 0) break;
            x -= (evaluateEvenChebyshev(fixed.coefficients, x) - v) / d;
        }
        return x;
    };
    auto even = [&](double y) {
        const double arg = 1 - (kk / ks) * (1 - evaluateEvenChebyshev(fixed.coefficients, y));
        const double v = inverse(1 - (ks / kk) * (1 - h(arg)));
        return arg < 0 ? -v : v;
    };
    for (std::size_t q = 0; q < o.gridPoints; ++q) {
        const double y = double(q) / double(o.gridPoints - 1);
        out.y.push_back(y); out.even.push_back(even(y));
        out.distanceEven = std::max(out.distanceEven, std::abs(out.even.back() - evaluateEvenChebyshev(fixed.coefficients, y)));
    }
    const auto nodes = evenChebyshevNodes(fixed.coefficients.size() - 1);
    std::vector<double> values(nodes.size());
    for (std::size_t j = 0; j < nodes.size(); ++j) values[j] = even(nodes[j]);
    out.evenCoefficients = evenChebyshevCoefficients(values);
    for (std::size_t j = 0; j < nodes.size(); ++j)
        out.unstableCoordinate += fixed.leftUnstable[j] * (out.evenCoefficients[j] - fixed.coefficients[j]);
    for (const auto& f : arc.folded)
        if (f[0] >= arc.sigma.front() && f[0] <= arc.sigma.back())
            out.foldGap = std::max(out.foldGap, std::abs(f[1] - interpolate(arc.sigma, arc.tau, f[0])) / std::abs(A));
    return out;
}

}  // namespace dynsyslab::core
