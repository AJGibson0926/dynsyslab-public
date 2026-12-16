// Teaching figures of Koopman eigenfunctions and spectra. References: Koopman, PNAS 17 (1931) 315;
// Koenigs, Ann. ENS 1 (1884) suppl. 3 (linearization at a fixed point); Poincare (1890) (the inverse
// function); Mohr & Mezic, arXiv:1611.01209 (Laplace averages); Trefethen & Embree, Spectra and
// Pseudospectra (2005).
#include "GalleryCommon.hpp"

#include <dynsyslab/core/FeigenbaumFixedPoint.hpp>

#include <algorithm>
#include <array>
#include <complex>
#include <stdexcept>

namespace dynsyslab::core::gallery {
namespace {

// phi(x) = lim (f^n(x) - x*) / mu^n at an attracting fixed point (Koenigs 1884), with phi(f x) = mu phi(x).
Figures koenigs(const Spec& s) {
    const auto m = map1(s);
    const double a = s.number("parameter", 2.5);
    double star = s.number("guess", 0.6);
    for (int i = 0; i < 80; ++i) star -= (m.f(star, a) - star) / (m.derivative(star, a) - 1);
    const double mu = m.derivative(star, a);
    if (!(std::abs(mu) < 1 && std::abs(mu) > 1e-8)) throw std::invalid_argument("Koenigs needs 0 < |mu| < 1");
    const auto [lo, hi] = s.pair("x_range", 0.02, 0.98);
    const auto x = linspace(lo, hi, 601);
    const auto phi = [&](double v) {
        double scale = 1;
        for (int n = 0; n < 4000; ++n) {
            if (std::abs(v - star) < 1e-7) return (v - star) * scale;
            v = m.f(v, a); scale /= mu;
        }
        return std::nan("");
    };
    Numbers value, composed, scaled;
    for (const double v : x) { value.push_back(phi(v)); composed.push_back(phi(m.f(v, a))); scaled.push_back(mu * value.back()); }
    Plot p("The Koenigs eigenfunction", "x", "\\phi(x)", "time");
    p.add(Line("\\phi(x)", x, value, kBlue).width(2.4));
    p.add(Line("\\mu \\phi(x)", x, scaled, kGrey).width(4));
    p.add(Line("\\phi(f(x))", x, composed, kRed).style("dash").width(2));
    p.note("x^* = " + num(star, 8) + ",  \\mu = f'(x^*) = " + num(mu, 8));
    Plot orbit("In the coordinate \\phi the map is multiplication by \\mu", "n", "\\phi(x_n)", "time");
    double v = s.number("x0", 0.1);
    Numbers n, y, exact;
    const double first = phi(v);
    for (int i = 0; i < s.bounded("steps", 14, 2, 200); ++i) {
        n.push_back(i); y.push_back(phi(v)); exact.push_back(first * std::pow(mu, i)); v = m.f(v, a);
    }
    orbit.add(Line("\\phi(x_n)", n, y, kBlue).points());
    orbit.add(Line("\\mu^n \\phi(x_0)", n, exact, kRed).style("dash"));
    return {p, orbit};
}

// The transfer operator at the Feigenbaum fixed point: eigenfunctions x^n - g^n(x) with eigenvalues
// alpha^(1-n), and g'x^n - g^n, the "coordinate change" directions of renormalization.
Figures coordinateModes(const Spec& s) {
    const auto fixed = feigenbaumFixedPoint(24);
    const auto g = [&](double v) { return evaluateEvenChebyshev(fixed.coefficients, v); };
    const auto d = [&](double v) { return derivativeEvenChebyshev(fixed.coefficients, v); };
    const double alpha = 1 / g(1);
    const auto x = linspace(-1, 1, 401);
    Figures out;
    for (const double order : s.list("orders", {2, 4})) {
        const int n = int(order);
        const auto u = [&](double v) { return d(v) * std::pow(v, n) - std::pow(g(v), n); };
        const auto base = [&](double v) { return d(v) * v - g(v); };
        const auto h = [&](double v) { return u(v) - base(v); };
        Numbers y, image;
        for (const double v : x) {
            y.push_back(h(v));
            const double w = v / alpha;
            const double inner = g(w);
            image.push_back(alpha * h(inner) + alpha * d(inner) * h(w)
                            + alpha * alpha * h(1) * (d(inner) * d(w) * w - g(inner)));
        }
        const double lambda = std::pow(alpha, 1 - n);
        Numbers scaled;
        for (const double v : y) scaled.push_back(lambda * v);
        Plot p("A change of coordinates is an eigenfunction: n = " + std::to_string(n), "x", "u(x)", "time");
        p.add(Line("u_n(x)", x, y, kBlue).width(2));
        p.add(Line("DR u_n", x, image, kGold).width(4));
        p.add(Line("\\alpha^{1-n} u_n", x, scaled, kRed).style("dash").width(2));
        p.note("eigenvalue \\alpha^{1-n} = " + num(lambda, 8));
        out.push_back(p);
    }
    return out;
}

// An eigenvalue lambda of x' = F(x) and its eigenfunction phase/modulus on a grid, by following the
// flow and dividing by e^{lambda t} (Laplace average): psi(x) = lim w . (flow_t(x) - x*) e^{-lambda t}.
Figures isostable(const Spec& s) {
    const auto rhs = s.strings("rhs");
    if (rhs.size() != 2) throw std::invalid_argument("rhs needs two formulas in x, y");
    const auto f = field(rhs, {"x", "y"}, s.constants());
    const auto star = s.list("fixed_point", {0, 0});
    std::array<double, 4> J{};
    for (int c = 0; c < 2; ++c) {
        double p[2]{star.at(0), star.at(1)}, m[2]{star.at(0), star.at(1)}, a[2], b[2];
        p[c] += 1e-6; m[c] -= 1e-6;
        f.evaluate(p, a); f.evaluate(m, b);
        J[c] = (a[0] - b[0]) / 2e-6; J[2 + c] = (a[1] - b[1]) / 2e-6;
    }
    const double trace = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2];
    const std::complex<double> root = std::sqrt(std::complex<double>(trace * trace / 4 - det));
    std::complex<double> lambda = trace / 2 + root;
    if (root.imag() == 0 && std::abs((trace / 2 - root).real()) < std::abs(lambda.real())) lambda = trace / 2 - root;
    if (!(lambda.real() < 0)) throw std::invalid_argument("isostables need a stable equilibrium");
    // Left eigenvector w (J - lambda) = 0.
    std::complex<double> w0 = J[2], w1 = lambda - J[0];
    if (std::abs(w0) + std::abs(w1) < 1e-12) { w0 = lambda - J[3]; w1 = J[1]; }
    const double norm = std::sqrt(std::norm(w0) + std::norm(w1));
    w0 /= norm; w1 /= norm;
    const int n = s.bounded("n", 121, 11, 301);
    const auto [a, b] = s.pair("x_range", -2, 2);
    const auto [c, d] = s.pair("y_range", -2, 2);
    const double h = s.number("dt", 0.02), horizon = std::min(18 / -lambda.real(), s.number("t_max", 200));
    const auto x = linspace(a, b, n), y = linspace(c, d, n);
    const double capture = s.number("capture", 0.02);
    Numbers logModulus, phase;
    for (const double yy : y)
        for (const double xx : x) {
            double z[2]{xx, yy}, t = 0;
            std::complex<double> value = std::nan("");
            while (t < horizon) {
                double k1[2], k2[2], k3[2], k4[2], u[2];
                f.evaluate(z, k1);
                for (int i = 0; i < 2; ++i) u[i] = z[i] + 0.5 * h * k1[i];
                f.evaluate(u, k2);
                for (int i = 0; i < 2; ++i) u[i] = z[i] + 0.5 * h * k2[i];
                f.evaluate(u, k3);
                for (int i = 0; i < 2; ++i) u[i] = z[i] + h * k3[i];
                f.evaluate(u, k4);
                for (int i = 0; i < 2; ++i) z[i] += h * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) / 6;
                t += h;
                const double dx = z[0] - star.at(0), dy = z[1] - star.at(1);
                if (std::hypot(dx, dy) < capture) {
                    value = (w0 * dx + w1 * dy) * std::exp(-lambda * t);
                    break;
                }
                if (!(std::abs(z[0]) < 1e4 && std::abs(z[1]) < 1e4)) break;
            }
            const double modulus = std::abs(value);   // zero on the fixed point itself: leave that node blank
            logModulus.push_back(modulus > 0 ? std::log(modulus) : std::nan(""));
            phase.push_back(std::arg(value));
        }
    const std::string eigen = "\\lambda = " + num(lambda.real(), 5)
        + (lambda.imag() != 0 ? (lambda.imag() > 0 ? " + " : " - ") + num(std::abs(lambda.imag()), 5) + " i" : "");
    Figures out;
    Plot modulus("Level sets of log |\\psi|: isostables", "x", "y");
    modulus.heat(x, y, logModulus, "ln |\\psi|", "viridis", 16);
    modulus.note(eigen);
    out.push_back(modulus);
    if (lambda.imag() != 0) {
        Plot angle("Level sets of arg \\psi: isochrons", "x", "y");
        angle.heat(x, y, phase, "arg \\psi", "viridis", 12);
        angle.note(eigen);
        out.push_back(angle);
    }
    return out;
}

// The lattice of eigenvalues n1 l1 + n2 l2 generated by two principal eigenvalues, or their multipliers.
Figures lattice(const Spec& s) {
    const auto first = s.list("first", {-0.2, 1}), second = s.list("second", {-0.2, -1});
    const int order = s.bounded("order", 5, 1, 12);
    const bool discrete = s.flag("discrete", false);
    const double step = s.number("delta_t", 0.5);
    const std::complex<double> l1(first.at(0), first.at(1)), l2(second.at(0), second.at(1));
    Plot p(s.text("title", discrete ? "Multipliers \\mu = e^{\\lambda \\Delta t}" : "The eigenvalue lattice"),
           discrete ? "Re \\mu" : "Re \\lambda", discrete ? "Im \\mu" : "Im \\lambda");
    p.square();
    std::vector<Numbers> xs(order + 1), ys(order + 1);
    for (int i = 0; i <= order; ++i)
        for (int j = 0; i + j <= order; ++j) {
            std::complex<double> z = double(i) * l1 + double(j) * l2;
            if (discrete) z = std::exp(z * step);
            xs[i + j].push_back(z.real()); ys[i + j].push_back(z.imag());
        }
    if (discrete) {
        Numbers cx, cy;
        for (const double t : linspace(0, 2 * kPi, 361)) { cx.push_back(std::cos(t)); cy.push_back(std::sin(t)); }
        p.add(Line("unit circle", cx, cy, kGrey).style("dash"));
    }
    for (int k = 0; k <= order; ++k)
        p.add(Line(k <= 4 ? "n_1 + n_2 = " + std::to_string(k) : "", xs[k], ys[k], cycleColor(std::size_t(k))).points());
    return {p};
}

// The odometer: eigenvalues of the period-2^k towers on the unit circle (roots of unity of order 2^k).
Figures dyadicSpectrum(const Spec& s) {
    const int levels = s.bounded("levels", 6, 1, 10);
    Figures out;
    for (int k = 1; k <= levels; ++k) {
        Plot p("Eigenvalues up to level " + std::to_string(k), "Re \\mu", "Im \\mu");
        p.square();
        Numbers cx, cy;
        for (const double t : linspace(0, 2 * kPi, 361)) { cx.push_back(std::cos(t)); cy.push_back(std::sin(t)); }
        p.add(Line("unit circle", cx, cy, kGrey).style("dash"));
        for (int j = 0; j <= k; ++j) {
            Numbers x, y;
            const int q = 1 << j;
            for (int m = j ? 1 : 0; m < q; m += j ? 2 : 1) {
                x.push_back(std::cos(2 * kPi * m / q)); y.push_back(std::sin(2 * kPi * m / q));
                if (!j) break;
            }
            p.add(Line("order " + std::to_string(q), x, y, cycleColor(std::size_t(j))).points());
        }
        p.range(-1.3, 1.3, -1.3, 1.3);
        out.push_back(p);
    }
    return out;
}

// Pseudospectrum of a matrix: the smallest singular value of z I - A, by inverse iteration.
Figures pseudospectrum(const Spec& s) {
    std::vector<std::vector<double>> A;
    for (const auto& row : s.at("matrix").array()) {
        A.emplace_back();
        for (const auto& v : row.array()) A.back().push_back(v.number());
    }
    const int m = int(A.size());
    if (m < 1 || m > 60) throw std::invalid_argument("the matrix must be 1 to 60 square");
    for (const auto& row : A) if (int(row.size()) != m) throw std::invalid_argument("the matrix is not square");
    const int n = s.bounded("n", 121, 11, 401);
    const auto [a, b] = s.pair("x_range", -2, 2);
    const auto [c, d] = s.pair("y_range", -2, 2);
    using Z = std::complex<double>;
    const auto solve = [m](std::vector<Z> M, std::vector<Z> v) {
        for (int k = 0; k < m; ++k) {
            int pivot = k;
            for (int i = k + 1; i < m; ++i) if (std::abs(M[i * m + k]) > std::abs(M[pivot * m + k])) pivot = i;
            if (std::abs(M[pivot * m + k]) < 1e-300) M[pivot * m + k] = 1e-300;
            for (int j = 0; j < m; ++j) std::swap(M[k * m + j], M[pivot * m + j]);
            std::swap(v[k], v[pivot]);
            for (int i = k + 1; i < m; ++i) {
                const Z factor = M[i * m + k] / M[k * m + k];
                for (int j = k; j < m; ++j) M[i * m + j] -= factor * M[k * m + j];
                v[i] -= factor * v[k];
            }
        }
        for (int i = m - 1; i >= 0; --i) {
            for (int j = i + 1; j < m; ++j) v[i] -= M[i * m + j] * v[j];
            v[i] /= M[i * m + i];
        }
        return v;
    };
    const auto x = linspace(a, b, n), y = linspace(c, d, n);
    Numbers z;
    for (const double yy : y)
        for (const double xx : x) {
            std::vector<Z> M(m * m), H(m * m), v(m, Z(1 / std::sqrt(double(m))));
            for (int i = 0; i < m; ++i)
                for (int j = 0; j < m; ++j) {
                    M[i * m + j] = (i == j ? Z(xx, yy) : Z(0)) - A[i][j];
                    H[j * m + i] = std::conj(M[i * m + j]);
                }
            double growth = 1;
            for (int it = 0; it < 12; ++it) {
                v = solve(M, solve(H, v));
                double norm = 0;
                for (const auto& q : v) norm += std::norm(q);
                norm = std::sqrt(norm);
                growth = norm;
                if (!(norm > 0) || !std::isfinite(norm)) break;
                for (auto& q : v) q /= norm;
            }
            const double smin = std::isfinite(growth) && growth > 0 ? 1 / std::sqrt(growth) : 1e-16;
            z.push_back(std::log10(std::max(smin, std::pow(10.0, s.number("floor_log10", -4)))));
        }
    Plot p(s.text("title", "Pseudospectrum"), "Re z", "Im z");
    p.heat(x, y, z, "log_{10} \\sigma_{min}(zI - A)", "viridis-reversed", 14);
    return {p};
}

}  // namespace

void registerKoopmanGenerators(Registry& r) {
    r["koenigs"] = koenigs;
    r["coordinate_modes"] = coordinateModes;
    r["isostable"] = isostable;
    r["lattice"] = lattice;
    r["dyadic_spectrum"] = dyadicSpectrum;
    r["pseudospectrum"] = pseudospectrum;
}

}  // namespace dynsyslab::core::gallery
