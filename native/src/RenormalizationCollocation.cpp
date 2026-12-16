// Period n-tupling renormalization (n = 2, 3) at an even critical degree z by Chebyshev collocation in y = |x|^z on [0, 1]. The
// power series in |x|^z used for degrees 2 and 4 (RenormalizationClasses.cpp) converges too slowly here.
// f(x) = F(|x|^z), F(0) = 1, (R F)(y) = f^n(s x) / s with |x|^z = y and s = f^n(0); for doubling F(|F(s^z y)|^z) / s (Feigenbaum 1978, J. Stat. Phys. 19:25; Collet,
// Eckmann & Lanford 1980, Commun. Math. Phys. 76:211; for higher degree, van der Weele, Capel & Kluiving 1987, Physica A
// 145:425). Collocation at Chebyshev nodes (Trefethen 2013, Approximation Theory and Approximation Practice); derivatives by
// the complex step (Squire & Trapp 1998, SIAM Rev. 40:110), exact here because z is even and R is analytic in the node values.
// W^u to second order and pulled back, K(u) = R^k (g + w eta + w^2 K2), w = u / delta^k (Cabre, Fontich & de la Llave 2003).
// Double precision; numerical, not a certificate.
#include <dynsyslab/core/RenormalizationClasses.hpp>

#include "RenormalizationClassSeries.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>

#include <stdexcept>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.14159265358979323846;
using Cx = std::complex<double>;
using Vec = std::vector<double>;
using Mat = std::vector<Vec>;

struct Grid {
    int N{}, z{}, n{2};
    Vec y;    // nodes on [0, 1]
    Mat T;    // T[k][j] = T_k(2 y_j - 1)
    Grid(int nodes, int degree, int tupling) : N(nodes), z(degree), n(tupling), y(std::size_t(nodes)), T(std::size_t(nodes), Vec(std::size_t(nodes))) {
        for (int j = 0; j < N; ++j) y[std::size_t(j)] = 0.5 - 0.5 * std::cos(kPi * (j + 0.5) / N);
        for (int k = 0; k < N; ++k)
            for (int j = 0; j < N; ++j) T[std::size_t(k)][std::size_t(j)] = std::cos(k * std::acos(2 * y[std::size_t(j)] - 1));
    }
    template <class S> std::vector<S> fit(const std::vector<S>& v) const {   // exact interpolation at the nodes
        std::vector<S> c(std::size_t(N), S(0));
        for (int k = 0; k < N; ++k) {
            for (int j = 0; j < N; ++j) c[std::size_t(k)] += v[std::size_t(j)] * T[std::size_t(k)][std::size_t(j)];
            c[std::size_t(k)] *= (k == 0 ? 1.0 : 2.0) / N;
        }
        return c;
    }
    template <class S> static S eval(const std::vector<S>& c, S y) {   // Clenshaw at t = 2y - 1
        const S t = S(2) * y - S(1);
        S b1(0), b2(0);
        for (std::size_t k = c.size(); k-- > 1;) { const S b0 = S(2) * t * b1 - b2 + c[k]; b2 = b1; b1 = b0; }
        return t * b1 - b2 + c[0];
    }
    template <class S> S pw(S a) const { S r(1); for (int i = 0; i < z; ++i) r *= a; return r; }
    template <class S> S critical(const std::vector<S>& c) const {   // s = f^n(0)
        S x = eval(c, S(0));
        for (int k = 1; k < n; ++k) x = eval(c, pw(x));
        return x;
    }
    template <class S> std::vector<S> R(const std::vector<S>& v) const {   // (R F)(y) = f^n(s x) / s, |x|^z = y
        const auto c = fit(v);
        const S s = critical(c), sz = pw(s);
        std::vector<S> out(static_cast<std::size_t>(N));
        for (int j = 0; j < N; ++j) {
            S x = eval(c, sz * S(y[std::size_t(j)]));
            for (int k = 1; k < n; ++k) x = eval(c, pw(x));
            out[std::size_t(j)] = x / s;
        }
        return out;
    }
    Vec DR(const Vec& v, const Vec& h) const {   // complex step
        constexpr double e = 1e-30;
        std::vector<Cx> w(v.size());
        for (std::size_t i = 0; i < v.size(); ++i) w[i] = Cx(v[i], e * h[i]);
        const auto r = R(w);
        Vec out(r.size());
        for (std::size_t i = 0; i < r.size(); ++i) out[i] = r[i].imag() / e;
        return out;
    }
    Mat jacobian(const Vec& v) const {
        Mat J(static_cast<std::size_t>(N), Vec(static_cast<std::size_t>(N)));
        for (int j = 0; j < N; ++j) {
            Vec h(std::size_t(N), 0.0); h[std::size_t(j)] = 1;
            const auto col = DR(v, h);
            for (int i = 0; i < N; ++i) J[std::size_t(i)][std::size_t(j)] = col[std::size_t(i)];
        }
        return J;
    }
};

Vec solve(Mat a, Vec b) {   // Gaussian elimination with partial pivoting
    const std::size_t n = b.size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i) if (std::abs(a[i][k]) > std::abs(a[p][k])) p = i;
        std::swap(a[k], a[p]); std::swap(b[k], b[p]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double m = a[i][k] / a[k][k];
            for (std::size_t j = k; j < n; ++j) a[i][j] -= m * a[k][j];
            b[i] -= m * b[k];
        }
    }
    for (std::size_t k = n; k-- > 0;) {
        for (std::size_t j = k + 1; j < n; ++j) b[k] -= a[k][j] * b[j];
        b[k] /= a[k][k];
    }
    return b;
}

// Accumulation point of 1 - a |x|^z from its superstable parameters, extrapolated geometrically: for doubling the periods 2^k;
// for tupling the last superstable orbit of period n before a = 2 (pattern R L^(n-2)), then its n-tupled copies, each the first
// zero after the last (the seed of RenormalizationSpectrum.cpp, in double).
double accumulation(int z, int n) {
    const auto orbit = [z](double a, int p) { double x = 0; for (int i = 0; i < p; ++i) x = 1 - a * std::pow(std::abs(x), z); return x; };
    const auto root = [&](double lo, double hi, int p) {
        const bool s0 = orbit(lo, p) > 0;
        for (int i = 0; i < 80; ++i) { const double m = 0.5 * (lo + hi); ((orbit(m, p) > 0) == s0 ? lo : hi) = m; }
        return 0.5 * (lo + hi);
    };
    std::vector<double> A{0};
    int period = n;
    if (n == 2) A.push_back(1);
    else {
        double at = 0;
        for (double s = 1; s < 2; s += 1e-4) if (orbit(s, n) * orbit(s + 1e-4, n) < 0) at = s;
        if (at == 0) throw std::runtime_error("class manifold (collocation): no superstable orbit of period n");
        A.push_back(root(at, at + 1e-4, n));
    }
    const int levels = n == 2 ? 7 : 4;
    for (int k = 2; k <= levels; ++k) {
        period *= n;
        const double last = A.back(), gap = n == 2 || k > 2 ? last - A[A.size() - 2] : 2 - last;
        const double step = gap * (n == 2 ? 0.002 : 5e-5);
        double q = last + step * (n == 2 ? 10 : 2);
        const bool s0 = orbit(q, period) > 0;
        bool found = false;
        for (int i = 0; i < 20000 && !found; ++i) {
            if ((orbit(q + step, period) > 0) != s0) { A.push_back(root(q, q + step, period)); found = true; }
            q += step;
        }
        if (!found) throw std::runtime_error("class manifold (collocation): the cascade was lost");
    }
    const std::size_t m = A.size();
    const double r = (A[m - 1] - A[m - 2]) / (A[m - 2] - A[m - 3]);
    return A[m - 1] + (A[m - 1] - A[m - 2]) * r / (1 - r);
}

// The map f(x) = F(|x|^z) and its slope, from Chebyshev coefficients of F.
struct ChebMap {
    Vec c, dc;   // F and dF/dy
    int z{};
    ChebMap(Vec coef, int degree) : c(std::move(coef)), dc(c.size(), 0.0), z(degree) {
        const std::size_t n = c.size();   // derivative coefficients (in t), then times dt/dy = 2
        for (std::size_t k = n - 1; k-- > 0;) dc[k] = (k + 2 < n ? dc[k + 2] : 0.0) + 2.0 * double(k + 1) * c[k + 1];
        if (n > 1) dc[0] *= 0.5;
        for (auto& x : dc) x *= 2;
    }
    double f(double x) const { return Grid::eval(c, std::pow(std::abs(x), z)); }
    double df(double x) const { return z * std::pow(x, z - 1) * Grid::eval(dc, std::pow(std::abs(x), z)); }
    double orbit(int n) const { double x = 0; for (int i = 0; i < n; ++i) x = f(x); return x; }
    double fixed() const { double x = 0.6; for (int i = 0; i < 60; ++i) x -= (f(x) - x) / (df(x) - 1); return x; }
};

}  // namespace

ClassManifold classManifoldCollocation(int z, int n, int nodes, double range, const std::vector<double>& at) {
    if (z < 2 || z % 2 != 0 || z > 16) throw std::invalid_argument("class manifold (collocation): even degree 2..16");
    if (n != 2 && n != 3) throw std::invalid_argument("class manifold (collocation): tupling 2 or 3");
    if (nodes < 20 || nodes > 80) throw std::invalid_argument("class manifold (collocation): nodes 20..80");
    const Grid G(nodes, z, n);
    const std::size_t N = std::size_t(nodes);
    const double ainf = accumulation(z, n);
    Vec v(N);
    for (std::size_t j = 0; j < N; ++j) v[j] = 1 - ainf * G.y[j];
    for (int i = 0; i < (n == 2 ? 6 : 2); ++i) v = G.R(v);
    for (int it = 0; it < 30; ++it) {   // Newton on R(v) = v
        auto J = G.jacobian(v);
        const auto Rv = G.R(v);
        Vec rhs(N);
        for (std::size_t i = 0; i < N; ++i) { J[i][i] -= 1; rhs[i] = v[i] - Rv[i]; }
        const auto dv = solve(J, rhs);
        double m = 0;
        for (std::size_t i = 0; i < N; ++i) { v[i] += dv[i]; m = std::max(m, std::abs(dv[i])); }
        if (m < 1e-13) break;
    }
    const auto J0 = G.jacobian(v);
    // delta and eta by power iteration on perturbations that keep F(0) = 1. Changing F(0) is a spurious direction of the
    // collocation whose eigenvalue exceeds delta from degree 6 (10.0 against 9.30), so it is projected out.
    Vec e0(N);   // F(0) as a linear functional of the node values
    for (std::size_t j = 0; j < N; ++j) { Vec u(N, 0.0); u[j] = 1; e0[j] = Grid::eval(G.fit(u), 0.0); }
    double e00 = 0; for (const double x : e0) e00 += x * x;
    const auto project = [&](Vec& w) { double d = 0; for (std::size_t i = 0; i < N; ++i) d += e0[i] * w[i]; for (std::size_t i = 0; i < N; ++i) w[i] -= d / e00 * e0[i]; };
    Vec eta(N, 1.0);
    project(eta);
    double delta = 0;
    for (int it = 0; it < 400; ++it) {
        Vec w(N, 0.0);
        for (std::size_t i = 0; i < N; ++i) for (std::size_t j = 0; j < N; ++j) w[i] += J0[i][j] * eta[j];
        project(w);
        std::size_t p = 0; for (std::size_t i = 0; i < N; ++i) if (std::abs(w[i]) > std::abs(w[p])) p = i;
        delta = w[p] / eta[p];
        const double scale = w[p];   // copied: w[p] itself changes in the loop
        for (auto& x : w) x /= scale;
        eta = w;
    }
    {   // normalize dF/dy(0) = 1, as the series path normalizes the |x|^z coefficient
        const ChebMap m(G.fit(eta), z);
        const double d0 = Grid::eval(m.dc, 0.0);
        for (auto& x : eta) x /= d0;
    }
    // Second order: (DR - delta^2) K2 = -(1/2) D^2 R[eta, eta], the second derivative by a central difference of DR.
    const double eps = 1e-5;
    Vec vp(N), vm(N);
    for (std::size_t i = 0; i < N; ++i) { vp[i] = v[i] + eps * eta[i]; vm[i] = v[i] - eps * eta[i]; }
    const auto Dp = G.DR(vp, eta), Dm = G.DR(vm, eta);
    Mat S = J0; Vec rhs(N);
    for (std::size_t i = 0; i < N; ++i) { S[i][i] -= delta * delta; rhs[i] = -0.5 * (Dp[i] - Dm[i]) / (2 * eps); }
    const auto K2 = solve(S, rhs);
    const int pull = n == 2 ? 4 : 2;
    const double shrink = std::pow(delta, pull);
    const auto mapAt = [&](double u) {
        const double w = u / shrink;
        Vec f(N);
        for (std::size_t i = 0; i < N; ++i) f[i] = v[i] + w * eta[i] + w * w * K2[i];
        for (int k = 0; k < pull; ++k) f = G.R(f);
        return ChebMap(G.fit(f), z);
    };
    ClassManifold out;
    out.degree = z; out.tupling = n; out.delta = delta; out.basis = "chebyshev_y";
    out.alpha = 1 / G.critical(G.fit(v));
    for (const double u : at) out.samples.push_back(mapAt(u).c);
    struct Spec { std::string name; std::function<double(const ChebMap&)> phi; };
    std::vector<Spec> specs{{"flip", [](const ChebMap& f) { return f.df(f.fixed()) + 1; }},
                            {"merge", [](const ChebMap& f) { return f.orbit(3) - f.fixed(); }}};
    for (int k = 2; k <= 2 * n; ++k) specs.push_back({"superstable_" + std::to_string(k), [k](const ChebMap& f) { return f.orbit(k); }});
    for (int k = 2; k <= n + 1; ++k) specs.push_back({"landing_" + std::to_string(k), [k](const ChebMap& f) { return f.orbit(k + 1) - f.orbit(k); }});
    const int steps = 240;
    std::vector<ChebMap> maps;
    std::vector<double> us;
    for (int i = 0; i <= steps; ++i) { us.push_back(-range + 2 * range * i / steps); maps.push_back(mapAt(us.back())); }
    for (const auto& sp : specs) {
        Vec vals;
        for (const auto& f : maps) vals.push_back(sp.phi(f));
        for (std::size_t i = 0; i + 1 < vals.size(); ++i) {
            if (!std::isfinite(vals[i]) || !std::isfinite(vals[i + 1]) || vals[i] * vals[i + 1] > 0) continue;
            if (std::abs(vals[i] - vals[i + 1]) > 1) continue;   // a pole, not a zero
            double a = us[i], b = us[i + 1], fa = vals[i];
            for (int it = 0; it < 55; ++it) {
                const double c = 0.5 * (a + b), fc = sp.phi(mapAt(c));
                if ((fc <= 0) == (fa <= 0)) { a = c; fa = fc; } else b = c;
            }
            const double u = 0.5 * (a + b), h = 1e-6;
            out.events.push_back({sp.name, u, 0, (sp.phi(mapAt(u + h)) - sp.phi(mapAt(u - h))) / (2 * h), mapAt(u).c});
        }
    }
    renormalization_class::finishEvents(out);
    return out;
}

}  // namespace dynsyslab::core
