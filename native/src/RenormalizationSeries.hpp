#pragma once
// Shared numerics of the period-doubling operator R f(x) = f(f(s x)) / s, s = f(1)... on even maps f(x) = sum_i c_i x^(2i),
// f(0) = 1, in double-double arithmetic (Feigenbaum 1978, J. Stat. Phys. 19:25; Lanford 1982, Bull. AMS 6:427). Used by
// UniversalAmplitudes.cpp and UniversalJets.cpp. The element type T of a map may be a number, a dual number or a jet; it needs
// +, * and inverse().
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <cmath>
#include <utility>
#include <vector>

namespace dynsyslab::core::renormalization_series {

using D = numerics::DoubleDouble;
inline D negative(D a) { return -a; }
inline D inverse(D a) { return D(1) / a; }
inline double leading(D a) { return a.hi; }

template <class T> struct Dual { T v{}, e{}; };   // value and directional derivative
template <class T> Dual<T> operator+(Dual<T> a, const Dual<T>& b) { a.v = a.v + b.v; a.e = a.e + b.e; return a; }
template <class T> Dual<T> operator*(const Dual<T>& a, const Dual<T>& b) { return {a.v * b.v, a.v * b.e + a.e * b.v}; }
template <class T> Dual<T> inverse(const Dual<T>& a) { const T i = inverse(a.v); return {i, negative(i * i * a.e)}; }

template <class T> using Map = std::vector<T>;   // sum c_i x^(2i)
template <class T> Map<T> product(const Map<T>& a, const Map<T>& b) {
    Map<T> r(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) for (std::size_t j = 0; i + j < a.size(); ++j) r[i + j] = r[i + j] + a[i] * b[j];
    return r;
}
template <class T> Map<T> renormalize(const Map<T>& f) {
    T scale = f[0];
    for (std::size_t i = 1; i < f.size(); ++i) scale = scale + f[i];
    const T square = scale * scale;
    Map<T> inner(f.size());
    inner[0] = f[0];
    T power = square;
    for (std::size_t i = 1; i < f.size(); ++i) { inner[i] = f[i] * power; power = power * square; }
    const auto argument = product(inner, inner);
    Map<T> r(f.size());
    r[0] = f.back();
    for (std::size_t i = f.size() - 1; i-- > 0;) { r = product(r, argument); r[0] = r[0] + f[i]; }
    const T back = inverse(scale);
    for (auto& c : r) c = c * back;
    return r;
}

using Matrix = std::vector<std::vector<D>>;
inline std::vector<D> solve(Matrix a, std::vector<D> b) {   // Gaussian elimination with partial pivoting
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t p = i;
        for (std::size_t k = i; k < n; ++k) if (abs(a[k][i]) > abs(a[p][i])) p = k;
        std::swap(a[i], a[p]); std::swap(b[i], b[p]);
        for (std::size_t k = i + 1; k < n; ++k) {
            const D m = a[k][i] / a[i][i];
            for (std::size_t j = i; j < n; ++j) a[k][j] -= m * a[i][j];
            b[k] -= m * b[i];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) b[i] -= a[i][j] * b[j];
        b[i] /= a[i][i];
    }
    return b;
}
inline Matrix shifted(Matrix a, D by) { for (std::size_t i = 0; i < a.size(); ++i) a[i][i] -= by; return a; }
inline Matrix linearization(const Map<D>& g) {   // DR(g) in the coefficients of x^2, x^4, ...: f(0) = 1 is fixed
    const std::size_t n = g.size() - 1;
    Matrix a(n, std::vector<D>(n));
    for (std::size_t j = 1; j <= n; ++j) {
        Map<Dual<D>> f(g.size());
        for (std::size_t i = 0; i <= n; ++i) f[i].v = g[i];
        f[j].e = D(1);
        const auto r = renormalize(f);
        for (std::size_t i = 1; i <= n; ++i) a[i - 1][j - 1] = r[i].e;
    }
    return a;
}
inline D eigenpair(const Matrix& a, double guess, std::vector<D>& v) {   // shifted inverse iteration; largest entry of v is 1
    D mu(guess);
    v.assign(a.size(), D(1));
    for (int it = 0; it < 14; ++it) {
        auto w = solve(shifted(a, mu), v);
        std::size_t p = 0;
        for (std::size_t i = 0; i < w.size(); ++i) if (abs(w[i]) > abs(w[p])) p = i;
        const D largest = w[p], step = v[p] / largest;
        for (auto& x : w) x = x / largest;
        v = w;
        if (it > 2) mu += step;
        if (it > 4 && std::abs(step.hi) < 1e-29) break;
    }
    return mu;
}
// The Feigenbaum fixed point with `terms` coefficients after f(0) = 1, by Newton's method from a short double guess.
inline Map<D> feigenbaumFixedPoint(std::size_t terms) {
    Map<D> g(terms + 1);
    const double start[]{1, -1.5276329970, 0.1048151943, 0.0267056734, -0.0035274096, 0.0000815810, 0.0000253610, -0.0000026868};
    for (std::size_t i = 0; i < std::size(start) && i <= terms; ++i) g[i] = D(start[i]);
    for (int it = 0; it < 9; ++it) {
        const auto r = renormalize(g);
        std::vector<D> b(terms);
        for (std::size_t i = 0; i < terms; ++i) b[i] = g[i + 1] - r[i + 1];
        const auto d = solve(shifted(linearization(g), D(1)), b);
        double largest = 0;
        for (std::size_t i = 0; i < terms; ++i) { g[i + 1] += d[i]; largest = std::max(largest, std::abs(d[i].hi)); }
        if (largest < 1e-30) break;
    }
    return g;
}

template <class T> T value(const Map<T>& f, const T& x) { const T t = x * x; T s = f.back(); for (std::size_t i = f.size() - 1; i-- > 0;) s = s * t + f[i]; return s; }
template <class T> T slope(const Map<T>& f, const T& x) {
    const T t = x * x;
    T s = f.back() * T(D(2.0 * double(f.size() - 1)));
    for (std::size_t i = f.size() - 2; i >= 1; --i) s = s * t + f[i] * T(D(2.0 * double(i)));
    return s * x;
}
template <class T> T fixedPoint(const Map<T>& f, const T& guess) {   // the fixed point of f near 0.55: Newton's method
    T x = guess;
    for (int i = 0; i < 80; ++i) {
        const T h = (value(f, x) + negative(x)) * inverse(slope(f, x) + T(D(-1)));
        x = x + negative(h);
        if (std::abs(leading(h)) < 1e-31) break;
    }
    // A jet needs as many further steps as its order: the leading part has converged, the rest gains one order per step.
    for (int i = 0; i < 6; ++i) x = x + negative((value(f, x) + negative(x)) * inverse(slope(f, x) + T(D(-1))));
    return x;
}
template <class T> T critical(const Map<T>& f, int n) { T x = f[0] * T(D(0)); while (n--) x = value(f, x); return x; }

}  // namespace dynsyslab::core::renormalization_series
