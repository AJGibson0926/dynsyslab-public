// The period-doubling renormalization fixed point and the spectrum of its linearization (FeigenbaumFixedPoint.hpp).
// Feigenbaum 1979 (J. Stat. Phys. 21:669); Lanford 1982 (Bull. AMS 6:427); Briggs 1991 (Math. Comp. 57:435).
#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double clenshaw(const std::vector<double>& c, double t) {   // sum_k c_k T_k(t)
    double b1 = 0, b2 = 0;
    for (std::size_t k = c.size(); k-- > 1;) { const double b = 2 * t * b1 - b2 + c[k]; b2 = b1; b1 = b; }
    return t * b1 - b2 + c[0];
}

double clenshawDerivative(const std::vector<double>& c, double t) {   // sum_k c_k T_k'(t) = sum_k k c_k U_{k-1}(t)
    double u0 = 1, u1 = 2 * t, s = 0;   // U_0, U_1
    for (std::size_t k = 1; k < c.size(); ++k) {
        s += double(k) * c[k] * u0;
        const double u2 = 2 * t * u1 - u0; u0 = u1; u1 = u2;
    }
    return s;
}

std::vector<double> nodes(std::size_t n) {   // Chebyshev points of the first kind, n of them, in (-1, 1)
    std::vector<double> t(n);
    for (std::size_t j = 0; j < n; ++j) t[j] = std::cos(kPi * (double(j) + 0.5) / double(n));
    return t;
}

std::vector<double> coefficientsFromValues(const std::vector<double>& f) {   // interpolant through the first-kind nodes
    const std::size_t n = f.size();
    std::vector<double> c(n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        double s = 0;
        for (std::size_t j = 0; j < n; ++j) s += f[j] * std::cos(kPi * double(k) * (double(j) + 0.5) / double(n));
        c[k] = (k == 0 ? 1.0 : 2.0) * s / double(n);
    }
    return c;
}

std::vector<double> solve(std::vector<double> a, std::vector<double> b, std::size_t n) {   // partial pivoting
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[p * n + c])) p = r;
        if (a[p * n + c] == 0) throw std::runtime_error("Feigenbaum fixed point: singular Newton matrix");
        if (p != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]); std::swap(b[p], b[c]); }
        for (std::size_t r = c + 1; r < n; ++r) {
            const double f = a[r * n + c] / a[c * n + c];
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (std::size_t c = n; c-- > 0;) {
        for (std::size_t k = c + 1; k < n; ++k) b[c] -= a[c * n + k] * b[k];
        b[c] /= a[c * n + c];
    }
    return b;
}

// Central-difference Jacobian of a map of R^n, row-major.
std::vector<double> jacobian(const std::function<std::vector<double>(const std::vector<double>&)>& map,
                             const std::vector<double>& a) {
    const std::size_t n = a.size();
    std::vector<double> j(n * n);
    for (std::size_t c = 0; c < n; ++c) {
        const double h = 1e-6 * std::max(1.0, std::abs(a[c]));
        auto up = a, down = a;
        up[c] += h; down[c] -= h;
        const auto fu = map(up), fd = map(down);
        for (std::size_t r = 0; r < n; ++r) j[r * n + c] = (fu[r] - fd[r]) / (2 * h);
    }
    return j;
}

std::vector<std::complex<double>> sortedEigenvalues(const std::vector<double>& m, std::size_t n) {
    auto e = numerics::eigensystem(m, n, false).eigenvalues;
    std::sort(e.begin(), e.end(), [](auto x, auto y) { return std::abs(x) > std::abs(y); });
    return e;
}

// The real eigenvector of M for the real eigenvalue nearest `value`, in whichever storage convention satisfies M v = l v.
std::vector<double> eigenvector(const std::vector<double>& m, std::size_t n, double value) {
    const auto e = numerics::eigensystem(m, n, true);
    std::size_t best = 0;
    for (std::size_t j = 1; j < n; ++j) if (std::abs(e.eigenvalues[j] - value) < std::abs(e.eigenvalues[best] - value)) best = j;
    const double l = e.eigenvalues[best].real();
    std::vector<double> column(n), row(n);
    for (std::size_t i = 0; i < n; ++i) { column[i] = e.rightEigenvectors[i * n + best].real(); row[i] = e.rightEigenvectors[best * n + i].real(); }
    auto misfit = [&](const std::vector<double>& v) {
        double s = 0, w = 0;
        for (std::size_t i = 0; i < n; ++i) { double mv = 0; for (std::size_t k = 0; k < n; ++k) mv += m[i * n + k] * v[k]; s += std::pow(mv - l * v[i], 2); w += v[i] * v[i]; }
        return std::sqrt(s / std::max(w, 1e-300));
    };
    auto v = misfit(column) <= misfit(row) ? column : row;
    double norm = 0;
    for (const double x : v) norm += x * x;
    norm = std::sqrt(norm);
    for (auto& x : v) x /= norm;
    return v;
}

// T on even Chebyshev coefficients: values of g(g(l x)) / l at the nodes, interpolated.
std::vector<double> evenOperator(const std::vector<double>& a) {
    const auto x = evenChebyshevNodes(a.size() - 1);
    const double l = evaluateEvenChebyshev(a, 1.0);
    std::vector<double> f(x.size());
    for (std::size_t j = 0; j < x.size(); ++j) f[j] = evaluateEvenChebyshev(a, evaluateEvenChebyshev(a, l * x[j])) / l;
    return evenChebyshevCoefficients(f);
}

}  // namespace

double evaluateEvenChebyshev(const std::vector<double>& a, double x) { return clenshaw(a, 2 * x * x - 1); }
double derivativeEvenChebyshev(const std::vector<double>& a, double x) { return 4 * x * clenshawDerivative(a, 2 * x * x - 1); }

std::vector<double> evenChebyshevNodes(std::size_t order) {
    auto t = nodes(order + 1);
    for (auto& v : t) v = std::sqrt((v + 1) / 2);
    return t;
}

std::vector<double> evenChebyshevCoefficients(const std::vector<double>& values) { return coefficientsFromValues(values); }

FeigenbaumFixedPoint feigenbaumFixedPoint(std::size_t order) {
    if (order < 4 || order > 80) throw std::invalid_argument("Feigenbaum fixed point: order must lie in 4..80");
    const std::size_t n = order + 1;
    // Start: the first terms of Feigenbaum's series, g(x) = 1 - 1.5276330 x^2 + 0.1048152 x^4 + 0.0267057 x^6 (1979).
    std::vector<double> start(n);
    const auto x = evenChebyshevNodes(order);
    for (std::size_t j = 0; j < n; ++j) {
        const double z = x[j] * x[j];
        start[j] = 1 - 1.5276330 * z + 0.1048152 * z * z + 0.0267057 * z * z * z;
    }
    FeigenbaumFixedPoint out;
    std::vector<double> a = evenChebyshevCoefficients(start);
    auto residual = [&](const std::vector<double>& v) {
        auto t = evenOperator(v);
        for (std::size_t i = 0; i < n; ++i) t[i] = v[i] - t[i];
        return t;
    };
    double r = 1;
    for (std::size_t it = 0; it < 30; ++it) {
        const auto g = residual(a);
        r = 0;
        for (const double v : g) r = std::max(r, std::abs(v));
        out.iterations = it;
        if (r < 1e-14) break;
        const auto j = jacobian(residual, a);
        std::vector<double> minus(n);
        for (std::size_t i = 0; i < n; ++i) minus[i] = -g[i];
        const auto d = solve(j, minus, n);
        for (std::size_t i = 0; i < n; ++i) a[i] += d[i];
    }
    if (!(r < 1e-11)) throw std::runtime_error("Feigenbaum fixed point: Newton did not converge");
    out.coefficients = a;
    out.residual = r;
    out.alpha = -1 / evaluateEvenChebyshev(a, 1.0);
    // DT on the normalized maps g(0) = 1: coordinates a_1..a_N, with a_0 = 1 - sum_k (-1)^k a_k (T_k(-1) = (-1)^k). Without
    // the constraint the scale of g(0) adds the trivial eigenvalue alpha^2.
    const std::size_t dim = n - 1;
    auto full = [n](const std::vector<double>& reduced) {
        std::vector<double> c(n);
        double a0 = 1;
        for (std::size_t k = 1; k < n; ++k) { c[k] = reduced[k - 1]; a0 -= (k % 2 ? -1.0 : 1.0) * c[k]; }
        c[0] = a0;
        return c;
    };
    auto reducedOperator = [&](const std::vector<double>& reduced) {
        const auto t = evenOperator(full(reduced));
        return std::vector<double>(t.begin() + 1, t.end());
    };
    const std::vector<double> star(a.begin() + 1, a.end());
    const auto dt = jacobian(reducedOperator, star);
    out.spectrum = sortedEigenvalues(dt, dim);
    out.delta = out.spectrum.front().real();
    const auto right = eigenvector(dt, dim, out.delta);
    std::vector<double> transpose(dim * dim);
    for (std::size_t i = 0; i < dim; ++i) for (std::size_t k = 0; k < dim; ++k) transpose[i * dim + k] = dt[k * dim + i];
    const auto left = eigenvector(transpose, dim, out.delta);
    double dot = 0;
    for (std::size_t i = 0; i < dim; ++i) dot += left[i] * right[i];
    out.rightUnstable.assign(n, 0.0);
    out.leftUnstable.assign(n, 0.0);   // a functional of a_1..a_N; its a_0 entry is zero
    for (std::size_t i = 0; i < dim; ++i) { out.rightUnstable[i + 1] = right[i]; out.leftUnstable[i + 1] = left[i] / dot; }
    // x*: g(x) - x changes sign on (0, 1); bisection, then Newton.
    double lo = 0, hi = 1;
    for (int it = 0; it < 60; ++it) {
        const double m = (lo + hi) / 2;
        (evaluateEvenChebyshev(a, m) - m > 0 ? lo : hi) = m;
    }
    double xs = (lo + hi) / 2;
    for (int it = 0; it < 4; ++it) xs -= (evaluateEvenChebyshev(a, xs) - xs) / (derivativeEvenChebyshev(a, xs) - 1);
    out.fixedPoint = xs;
    out.multiplier = derivativeEvenChebyshev(a, xs);
    return out;
}

std::vector<std::complex<double>> renormalizationSpectrumWithoutSymmetry(const FeigenbaumFixedPoint& fixed, std::size_t order) {
    if (order < 4 || order > 120) throw std::invalid_argument("renormalization spectrum: order must lie in 4..120");
    const std::size_t n = order + 1;
    const auto t = nodes(n);
    std::vector<double> values(n);
    for (std::size_t j = 0; j < n; ++j) values[j] = evaluateEvenChebyshev(fixed.coefficients, t[j]);
    const auto b = coefficientsFromValues(values);   // g* as a series in x
    auto op = [&](const std::vector<double>& c) {
        const double l = clenshaw(c, 1.0);
        std::vector<double> f(n);
        for (std::size_t j = 0; j < n; ++j) f[j] = clenshaw(c, clenshaw(c, l * t[j])) / l;
        return coefficientsFromValues(f);
    };
    return sortedEigenvalues(jacobian(op, b), n);
}

}  // namespace dynsyslab::core
