// Fixed point and linearized spectrum of the period-doubling renormalization operator (core/RenormalizationModes.hpp).
#include <dynsyslab/core/RenormalizationModes.hpp>
#include <dynsyslab/numerics/Eigensystem.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

// T_j(t) and T_j'(t) for j = 0..n-1.
void chebyshev(double t, std::size_t n, std::vector<double>& T, std::vector<double>& dT) {
    T.assign(n, 0.0); dT.assign(n, 0.0);
    std::vector<double> U(n + 1, 0.0);   // Chebyshev polynomials of the second kind: T_j' = j U_{j-1}
    T[0] = 1; U[0] = 1;
    if (n > 1) { T[1] = t; U[1] = 2 * t; }
    for (std::size_t j = 2; j < n; ++j) { T[j] = 2 * t * T[j - 1] - T[j - 2]; U[j] = 2 * t * U[j - 1] - U[j - 2]; }
    for (std::size_t j = 1; j < n; ++j) dT[j] = double(j) * U[j - 1];
}

// phi_j(x) = T_j(2x^2 - 1) - (-1)^j and its x-derivative, j = 1..m (index j-1).
void basis(double x, std::size_t m, std::vector<double>& phi, std::vector<double>& dphi) {
    std::vector<double> T, dT;
    chebyshev(2 * x * x - 1, m + 1, T, dT);
    phi.resize(m); dphi.resize(m);
    for (std::size_t j = 1; j <= m; ++j) {
        phi[j - 1] = T[j] - (j % 2 ? -1.0 : 1.0);
        dphi[j - 1] = dT[j] * 4 * x;
    }
}

double evalSeries(const std::vector<double>& c, double x, bool derivative) {
    std::vector<double> phi, dphi;
    basis(x, c.size(), phi, dphi);
    double s = derivative ? 0.0 : 1.0;
    for (std::size_t j = 0; j < c.size(); ++j) s += c[j] * (derivative ? dphi[j] : phi[j]);
    return s;
}

// Solves A X = B for square A (n x n, row-major) and B (n x r); partial pivoting.
std::vector<double> luSolve(std::vector<double> a, std::vector<double> b, std::size_t n, std::size_t r) {
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t p = c;
        for (std::size_t i = c + 1; i < n; ++i) if (std::abs(a[i * n + c]) > std::abs(a[p * n + c])) p = i;
        if (a[p * n + c] == 0) throw std::runtime_error("renormalization: singular matrix");
        if (p != c) {
            for (std::size_t k = 0; k < n; ++k) std::swap(a[p * n + k], a[c * n + k]);
            for (std::size_t k = 0; k < r; ++k) std::swap(b[p * r + k], b[c * r + k]);
        }
        for (std::size_t i = c + 1; i < n; ++i) {
            const double f = a[i * n + c] / a[c * n + c];
            if (f == 0) continue;
            for (std::size_t k = c; k < n; ++k) a[i * n + k] -= f * a[c * n + k];
            for (std::size_t k = 0; k < r; ++k) b[i * r + k] -= f * b[c * r + k];
        }
    }
    for (std::size_t c = n; c-- > 0;)
        for (std::size_t k = 0; k < r; ++k) {
            double s = b[c * r + k];
            for (std::size_t j = c + 1; j < n; ++j) s -= a[c * n + j] * b[j * r + k];
            b[c * r + k] = s / a[c * n + c];
        }
    return b;
}

std::vector<double> nodesFor(std::size_t m) {   // Chebyshev nodes of t mapped to x = sqrt((t + 1) / 2)
    std::vector<double> x(m);
    for (std::size_t i = 0; i < m; ++i) {
        const double t = std::cos(kPi * (double(i) + 0.5) / double(m));
        x[i] = std::sqrt((t + 1) / 2);
    }
    return x;
}

// (DR h)(x_i) for every basis function h = phi_j: row-major (node, j).
std::vector<double> linearization(const EvenFixedPoint& g, const std::vector<double>& x) {
    const std::size_t m = g.coefficients.size();
    const double a = g.alpha;
    std::vector<double> phi1, d1;
    basis(1.0, m, phi1, d1);
    std::vector<double> out(x.size() * m);
    std::vector<double> py, dpy, pg, dpg;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double y = x[i] / a, gy = g.value(y), dgy = g.derivative(y), ggy = g.value(gy), dggy = g.derivative(gy);
        basis(y, m, py, dpy);
        basis(gy, m, pg, dpg);
        for (std::size_t j = 0; j < m; ++j)
            out[i * m + j] = a * pg[j] + a * dggy * py[j] + a * a * phi1[j] * (dggy * dgy * y - ggy);
    }
    return out;
}

std::vector<double> basisMatrix(const std::vector<double>& x, std::size_t m) {
    std::vector<double> V(x.size() * m), phi, dphi;
    for (std::size_t i = 0; i < x.size(); ++i) {
        basis(x[i], m, phi, dphi);
        std::copy(phi.begin(), phi.end(), V.begin() + std::ptrdiff_t(i * m));
    }
    return V;
}

// Inverse iteration for the eigenvector of A (row-major m x m) at a real eigenvalue; transpose for a left eigenvector.
std::vector<double> inverseIteration(const std::vector<double>& A, std::size_t m, double lambda, bool transpose) {
    std::vector<double> B(m * m);
    const double shift = lambda + 1e-10 * (1 + std::abs(lambda));
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) B[i * m + j] = (transpose ? A[j * m + i] : A[i * m + j]) - (i == j ? shift : 0.0);
    std::vector<double> v(m);
    for (std::size_t i = 0; i < m; ++i) v[i] = 1.0 / double(1 + i) + 0.01 * std::sin(double(i));
    for (int it = 0; it < 6; ++it) {
        v = luSolve(B, v, m, 1);
        double n = 0;
        for (const double e : v) n = std::max(n, std::abs(e));
        for (auto& e : v) e /= n;
    }
    return v;
}

}  // namespace

double EvenFixedPoint::value(double x) const { return evalSeries(coefficients, x, false); }
double EvenFixedPoint::derivative(double x) const { return evalSeries(coefficients, x, true); }

EvenFixedPoint evenFixedPoint(std::size_t terms) {
    if (terms < 8 || terms > 120) throw std::invalid_argument("even renormalization fixed point: terms must lie in 8..120");
    const std::size_t m = terms - 1;
    const auto x = nodesFor(m);
    const auto V = basisMatrix(x, m);
    // Feigenbaum's (1979) approximation g(x) = 1 - 1.5276 x^2 + 0.1048 x^4 + 0.0267 x^6 - 0.0035 x^8, interpolated.
    std::vector<double> rhs(m);
    for (std::size_t i = 0; i < m; ++i) {
        const double s = x[i] * x[i];
        rhs[i] = s * (-1.527632997 + s * (0.104815194 + s * (0.0267056705 + s * (-0.0035274096 + s * 0.0000816))));
    }
    EvenFixedPoint g;
    g.coefficients = luSolve(V, rhs, m, 1);
    for (std::size_t it = 0; it < 40; ++it) {
        g.alpha = 1.0 / g.value(1.0);
        std::vector<double> F(m);
        double worst = 0;
        for (std::size_t i = 0; i < m; ++i) {
            F[i] = g.value(x[i]) - g.alpha * g.value(g.value(x[i] / g.alpha));
            worst = std::max(worst, std::abs(F[i]));
        }
        g.residual = worst;
        g.iterations = it;
        if (worst < 1e-15) break;
        const auto L = linearization(g, x);
        std::vector<double> J(m * m);
        for (std::size_t k = 0; k < m * m; ++k) J[k] = V[k] - L[k];
        const auto dc = luSolve(J, F, m, 1);
        double step = 0;
        for (std::size_t j = 0; j < m; ++j) { g.coefficients[j] -= dc[j]; step = std::max(step, std::abs(dc[j])); }
        if (step < 1e-16) { g.alpha = 1.0 / g.value(1.0); break; }
    }
    if (!(g.residual < 1e-9)) throw std::runtime_error("even renormalization fixed point: Newton did not converge");
    return g;
}

RenormalizationModes renormalizationModes(std::size_t terms, std::size_t modes) {
    RenormalizationModes s;
    s.fixedPoint = evenFixedPoint(terms);
    const auto& g = s.fixedPoint;
    const std::size_t m = g.coefficients.size();
    s.nodes = nodesFor(m);
    s.basis = basisMatrix(s.nodes, m);
    const auto A = luSolve(s.basis, linearization(g, s.nodes), m, m);   // DR in the basis phi_j
    const auto e = numerics::eigensystem(A, m, false);
    s.eigenvalues = e.eigenvalues;
    std::sort(s.eigenvalues.begin(), s.eigenvalues.end(), [](auto p, auto q) { return std::abs(p) > std::abs(q); });
    // Infinitesimal conjugacies u_k (k = 1..8), as basis coefficients, orthonormalized at the nodes (Gram-Schmidt).
    std::vector<std::vector<double>> U;
    for (int k = 1; k <= 8; ++k) {
        std::vector<double> u(m);
        for (std::size_t i = 0; i < m; ++i) {
            const double x = s.nodes[i], gx = g.value(x), dg = g.derivative(x);
            u[i] = dg * std::pow(x, 2 * k + 1) - std::pow(gx, 2 * k + 1) - (x * dg - gx);
        }
        for (const auto& q : U) { double d = 0; for (std::size_t i = 0; i < m; ++i) d += q[i] * u[i]; for (std::size_t i = 0; i < m; ++i) u[i] -= d * q[i]; }
        double n = 0; for (const double v : u) n += v * v; n = std::sqrt(n);
        if (n > 1e-13) { for (auto& v : u) v /= n; U.push_back(u); }
    }
    for (const auto& lam : s.eigenvalues) {
        if (s.modes.size() >= modes) break;
        if (std::abs(lam.imag()) > 1e-9 * (1 + std::abs(lam))) continue;
        RenormalizationMode mode;
        mode.eigenvalue = lam.real();
        mode.right = inverseIteration(A, m, mode.eigenvalue, false);
        mode.left = inverseIteration(A, m, mode.eigenvalue, true);
        // Normalize the right vector by its sampled max norm with h(1) >= 0; then left . right = 1.
        std::vector<double> h(m, 0.0), phi, dphi;
        double hmax = 0;
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t j = 0; j < m; ++j) h[i] += s.basis[i * m + j] * mode.right[j];
            hmax = std::max(hmax, std::abs(h[i]));
        }
        basis(1.0, m, phi, dphi);
        double h1 = 0; for (std::size_t j = 0; j < m; ++j) h1 += phi[j] * mode.right[j];
        const double scale = (h1 < 0 ? -1.0 : 1.0) / hmax;
        for (auto& v : mode.right) v *= scale;
        for (auto& v : h) v *= scale;
        double dot = 0; for (std::size_t j = 0; j < m; ++j) dot += mode.left[j] * mode.right[j];
        for (auto& v : mode.left) v /= dot;
        // Distance of the sampled eigenvector from the span of the conjugacy directions.
        std::vector<double> r = h;
        for (const auto& q : U) { double d = 0; for (std::size_t i = 0; i < m; ++i) d += q[i] * r[i]; for (std::size_t i = 0; i < m; ++i) r[i] -= d * q[i]; }
        double rn = 0, hn = 0; for (std::size_t i = 0; i < m; ++i) { rn += r[i] * r[i]; hn += h[i] * h[i]; }
        mode.coordinateResidual = std::sqrt(rn / hn);
        if (mode.eigenvalue > 1) mode.kind = "unstable";
        else if (mode.coordinateResidual < 1e-6) {
            mode.kind = "coordinate_change";
            mode.coordinateOrder = int(std::lround(-std::log(std::abs(mode.eigenvalue)) / (2 * std::log(std::abs(g.alpha)))));
        } else mode.kind = "nontrivial";
        s.modes.push_back(mode);
    }
    return s;
}

std::vector<double> modeCoordinates(const RenormalizationModes& s, const std::vector<double>& samples) {
    const std::size_t m = s.nodes.size();
    if (samples.size() != m) throw std::invalid_argument("mode coordinates: one sample per node");
    std::vector<double> d(m);
    for (std::size_t i = 0; i < m; ++i) d[i] = samples[i] - s.fixedPoint.value(s.nodes[i]);
    const auto c = luSolve(s.basis, d, m, 1);
    std::vector<double> out;
    for (const auto& mode : s.modes) {
        double v = 0;
        for (std::size_t j = 0; j < m; ++j) v += mode.left[j] * c[j];
        out.push_back(v);
    }
    return out;
}

}  // namespace dynsyslab::core
