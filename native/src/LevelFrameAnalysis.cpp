// Analysis of the 1-D part of a level (LevelFramesInternal.hpp, core/LevelFrames.hpp): Chebyshev interpolation and the
// Bernstein-ellipse estimate (Trefethen, Approximation Theory and Approximation Practice, 2013, ch. 3 and 8), the
// normalization of Collet & Eckmann (1980), the best conjugacy to the Feigenbaum fixed point (Feigenbaum 1979; Lanford
// 1982) by Gauss-Newton with Householder least squares (Golub & Van Loan 2013, 5.3), and the automatic tilt of the
// forward chart. Port of research/koopman-renormalization/henon-like-study/levels.py. Floating point: design values only.
#include "LevelFramesInternal.hpp"

#include <dynsyslab/core/LevelFrames.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
namespace levels {
namespace {
constexpr double kPi = 3.14159265358979323846;
}

double Cheb::operator()(double x) const {
    const double s = 2 * (x - lo) / (hi - lo) - 1;
    double b1 = 0, b2 = 0;
    for (std::size_t k = c.size(); k-- > 1;) { const double b0 = 2 * s * b1 - b2 + c[k]; b2 = b1; b1 = b0; }
    return c.empty() ? 0 : s * b1 - b2 + c[0];
}

Cheb Cheb::derivative() const {
    Cheb d{std::vector<double>(c.size() > 1 ? c.size() - 1 : 1, 0.0), lo, hi};
    const std::size_t n = c.size();
    if (n < 2) return d;
    std::vector<double> e(n + 1, 0.0);
    for (std::size_t k = n - 1; k >= 1; --k) e[k - 1] = e[k + 1] + 2.0 * double(k) * c[k];
    e[0] /= 2;
    const double scale = 2 / (hi - lo);
    for (std::size_t k = 0; k + 1 < n; ++k) d.c[k] = e[k] * scale;
    return d;
}

Cheb chebLobatto(const std::vector<double>& x, const std::vector<double>& f) {
    const std::size_t m = x.size();
    if (m < 3 || f.size() != m) throw std::invalid_argument("level frames: interpolation needs at least three nodes");
    Cheb out;
    out.lo = *std::min_element(x.begin(), x.end());
    out.hi = *std::max_element(x.begin(), x.end());
    std::vector<std::size_t> order(m);
    for (std::size_t i = 0; i < m; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return x[a] > x[b]; });   // s_j = cos(pi j / (m - 1))
    const double n = double(m - 1);
    out.c.assign(m, 0.0);
    for (std::size_t k = 0; k < m; ++k) {
        double s = 0;
        for (std::size_t j = 0; j < m; ++j) {
            const double w = (j == 0 || j + 1 == m) ? 0.5 : 1.0;
            s += w * f[order[j]] * std::cos(kPi * double(j) * double(k) / n);
        }
        out.c[k] = 2 * s / n * ((k == 0 || k + 1 == m) ? 0.5 : 1.0);
    }
    return out;
}

Normalized normalize(const std::vector<double>& pi, const std::vector<double>& values, double centre) {
    Normalized r;
    r.f = chebLobatto(pi, values);
    const Cheb d1 = r.f.derivative(), d2 = d1.derivative();
    const double lo = r.f.lo, hi = r.f.hi;
    // The zero of f' nearest the window's centre (where the critical point is expected) on a grid, else the smallest |f'|.
    // levels_wu.py took the zero nearest the frame origin pi = 0, which lies inside the pendulum's windows but outside
    // Duffing's from level 1 on, where it picked a spurious zero at the window's edge.
    const int grid = 4000;
    double root = std::numeric_limits<double>::infinity(), x = lo, smallest = std::numeric_limits<double>::infinity();
    double prev = d1(lo);
    for (int i = 0; i <= grid; ++i) {
        const double xi = lo + (hi - lo) * i / grid, di = d1(xi);
        if (std::abs(di) < smallest) { smallest = std::abs(di); x = xi; }
        if (i > 0 && prev * di <= 0) {
            const double xp = lo + (hi - lo) * (i - 1) / grid;
            if (std::abs(xp - centre) < std::abs(root - centre)) root = xp;
        }
        prev = di;
    }
    if (std::isfinite(root)) x = root;
    for (int it = 0; it < 50; ++it) {
        const double step = d1(x) / d2(x);
        x = std::clamp(x - step, lo, hi);
        if (std::abs(step) < 1e-16 * (hi - lo)) break;
    }
    r.xc = x;
    r.lambda = r.f(x) - x;
    const std::size_t n = r.f.c.size();
    for (std::size_t k = n >= 4 ? n - 4 : 0; k < n; ++k) r.tail = std::max(r.tail, std::abs(r.f.c[k]));
    r.tail /= std::abs(r.lambda);
    return r;
}

std::vector<double> polyFit(const std::vector<double>& t, const std::vector<double>& y, int degree, double* residual) {
    const std::size_t rows = t.size(), cols = std::size_t(degree) + 1;
    std::vector<double> A(rows * cols);
    for (std::size_t i = 0; i < rows; ++i) {
        double p = 1;
        for (std::size_t j = 0; j < cols; ++j) { A[i * cols + j] = p; p *= t[i]; }
    }
    auto a = leastSquares(A, rows, cols, y);
    if (residual) {
        *residual = 0;
        for (std::size_t i = 0; i < rows; ++i) *residual = std::max(*residual, std::abs(polyValue(a, t[i]) - y[i]));
    }
    return a;
}

double polyValue(const std::vector<double>& a, double t) {
    double r = 0;
    for (std::size_t k = a.size(); k-- > 0;) r = r * t + a[k];
    return r;
}

double conjugacyH(const std::vector<double>& a, double x) { return x + x * (x - 1) * polyValue(a, x); }

Conjugacy conjugacy(const std::function<double(double)>& ftil, int K) {
    const int m = 400;
    std::vector<double> t(m), ft(m);
    for (int j = 0; j < m; ++j) { t[std::size_t(j)] = std::cos(kPi * (j + 0.5) / m); ft[std::size_t(j)] = ftil(t[std::size_t(j)]); }
    Conjugacy out;
    out.a.assign(std::size_t(K), 0.0);
    const auto basis = [&](double x, std::size_t j) { return x * (x - 1) * std::pow(x, double(j)); };
    for (int it = 0; it < 30 && K > 0; ++it) {
        std::vector<double> J(std::size_t(m) * std::size_t(K)), r(static_cast<std::size_t>(m));
        for (int i = 0; i < m; ++i) {
            const double ht = conjugacyH(out.a, t[std::size_t(i)]), dg = feigenbaumDerivative(ht);
            r[std::size_t(i)] = -(conjugacyH(out.a, ft[std::size_t(i)]) - feigenbaumReal(ht));
            for (std::size_t j = 0; j < std::size_t(K); ++j)
                J[std::size_t(i) * std::size_t(K) + j] = basis(ft[std::size_t(i)], j) - dg * basis(t[std::size_t(i)], j);
        }
        const auto da = leastSquares(J, std::size_t(m), std::size_t(K), r);
        double big = 0;
        for (std::size_t j = 0; j < std::size_t(K); ++j) { out.a[j] += da[j]; big = std::max(big, std::abs(da[j])); }
        if (big < 1e-15) break;
    }
    const auto dh = [&](double x) {
        double p = polyValue(out.a, x), dp = 0;
        for (std::size_t k = out.a.size(); k-- > 1;) dp = dp * x + double(k) * out.a[k];
        return 1 + (2 * x - 1) * p + x * (x - 1) * dp;
    };
    for (int i = 0; i <= 2000; ++i) {
        const double x = -1 + i / 1000.0, y = feigenbaumReal(conjugacyH(out.a, x));
        double z = y;   // h^{-1}(y) by Newton
        for (int it = 0; it < 40; ++it) z -= (conjugacyH(out.a, z) - y) / dh(z);
        out.distance = std::max(out.distance, std::abs(ftil(x) - z));
    }
    return out;
}

double discEstimate(const std::function<double(double)>& fun, double r) {
    const int m = 400, deg = 40;
    std::vector<double> v(m), a(deg + 1);
    for (int j = 0; j < m; ++j) v[std::size_t(j)] = fun(std::cos(kPi * (j + 0.5) / m));
    for (int k = 0; k <= deg; ++k) {
        double s = 0;
        for (int j = 0; j < m; ++j) s += v[std::size_t(j)] * std::cos(kPi * k * (j + 0.5) / m);
        a[std::size_t(k)] = std::abs(2 * s / m * (k == 0 ? 0.5 : 1.0));
    }
    std::vector<double> plateau(a.begin() + 20, a.begin() + 36);   // the interpolation-noise plateau |c_20| .. |c_35|
    std::sort(plateau.begin(), plateau.end());
    const double noise = 3 * 0.5 * (plateau[7] + plateau[8]);      // 3 times its median
    // The cut is where the series first reaches the plateau (two consecutive coefficients at or below the floor; two,
    // because a nearly even or odd function has small coefficients of one parity), as in Chebfun's chopping rule
    // (Aurentz & Trefethen 2017, ACM TOMS 43:33). levels_wu.py cut at the last coefficient above the floor below degree
    // 20, which a single noise coefficient can move to degree 19, where it is weighted by rho^19 (about 2e8 at r = 1.2).
    int K = 19;
    for (int k = 1; k < 20; ++k)
        if (a[std::size_t(k)] <= noise && a[std::size_t(k + 1)] <= noise) { K = k - 1; break; }
    double slope = std::log(0.5);
    const int k0 = std::max(2, K - 5);
    if (K - k0 + 1 >= 3) {   // least-squares line through log |c_k|
        double sx = 0, sy = 0, sxx = 0, sxy = 0, n = 0;
        for (int k = k0; k <= K; ++k) {
            const double y = std::log(std::max(a[std::size_t(k)], 1e-300));
            sx += k; sy += y; sxx += double(k) * k; sxy += k * y; n += 1;
        }
        slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    }
    const double sigma = std::exp(slope), rho = r + std::sqrt(r * r + 1);
    double est = 0;
    for (int k = 0; k <= K; ++k) est += a[std::size_t(k)] * std::pow(rho, k);
    if (sigma * rho < 1) est += a[std::size_t(K)] * std::pow(rho, K) * (sigma * rho) / (1 - sigma * rho);
    return est;
}

double fixedPointMultiplier(const std::function<double(double)>& ftil) {
    double x = 0.5;
    for (int i = 0; i < 60; ++i) x -= (feigenbaumReal(x) - x) / (feigenbaumDerivative(x) - 1);   // g's fixed point x*
    for (int i = 0; i < 60; ++i) {
        const double e = 1e-7, d = (ftil(x + e) - ftil(x - e)) / (2 * e);
        x -= (ftil(x) - x) / (d - 1);
    }
    const double e = 1e-6;
    return (ftil(x + e) - ftil(x - e)) / (2 * e);
}

}  // namespace levels

double feigenbaumReal(double x) {
    static const FeigenbaumG g = certifiedFeigenbaumG();
    return feigenbaumG(g, std::complex<double>(x, 0)).real();
}

double feigenbaumDerivative(double x) {   // complex step (Squire & Trapp 1998): g is real-analytic
    static const FeigenbaumG g = certifiedFeigenbaumG();
    const double h = 1e-30;
    return feigenbaumG(g, std::complex<double>(x, h)).imag() / h;
}

TiltChoice chooseTilt(const ChartOracle& oracle, double gamma, const TiltOptions& options) {
    std::vector<double> tilts = options.candidates;
    if (tilts.empty()) for (int i = -10; i <= 10; ++i) tilts.push_back(0.01 * i);
    std::vector<std::complex<double>> s;
    for (int i = 0; i < options.nReal; ++i)
        for (int j = 0; j < options.nImag; ++j)
            s.emplace_back(options.nReal > 1 ? -options.sReal + 2 * options.sReal * i / (options.nReal - 1) : 0.0,
                           options.nImag > 1 ? options.sImag * j / (options.nImag - 1) : 0.0);
    TiltChoice out;
    double best = -1;
    for (double t : tilts) {
        ChartOracle o = oracle;
        o.frame = tiltedFrame(oracle.frame, t);
        TiltScore score{t, std::numeric_limits<double>::infinity(), 0};
        for (double y : options.y) {
            if (!(std::abs(y * y - options.c) < options.rho)) continue;
            const auto v = o.evaluate(s, std::complex<double>(gamma, 0), y, false);
            for (std::size_t i = 0; i < s.size(); ++i) {
                const auto x = v.x[i];
                if (!(std::abs(x * x - options.c) < options.rho)) continue;
                score.minSlope = std::min(score.minSlope, std::abs(v.dx[i]));
                ++score.points;
            }
        }
        if (score.points == 0) score.minSlope = 0;
        out.scores.push_back(score);
        if (score.minSlope > best || (score.minSlope == best && std::abs(t) < std::abs(out.tilt))) { best = score.minSlope; out.tilt = t; }
    }
    return out;
}

}  // namespace dynsyslab::core
