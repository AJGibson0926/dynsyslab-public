// Spectrum of the period n-tupling operator at a critical point of degree z (RenormalizationSpectrum.hpp).
#include <dynsyslab/core/RenormalizationSpectrum.hpp>

#include "RenormalizationClassSeries.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace renormalization_class;
using Vector = std::vector<D>;
using Matrix = std::vector<Vector>;

Vector solve(Matrix a, Vector b) {   // Gaussian elimination with partial pivoting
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
Matrix derivative(const Vector& g, int z, int n) {   // DR(g) on the coefficients 1..T
    const std::size_t T = g.size() - 1;
    Matrix a(T, Vector(T));
    for (std::size_t j = 1; j <= T; ++j) {
        Map<Dual> f(T + 1);
        for (std::size_t i = 0; i <= T; ++i) f[i].v = g[i];
        f[j].e = D(1);
        const auto r = renormalize(f, z, n);
        for (std::size_t i = 1; i <= T; ++i) a[i - 1][j - 1] = r[i].e;
    }
    return a;
}
double newtonStep(Vector& g, int z, int n) {
    const auto r = renormalize(g, z, n);
    Vector b(g.size() - 1);
    for (std::size_t i = 0; i < b.size(); ++i) b[i] = g[i + 1] - r[i + 1];
    auto a = derivative(g, z, n);
    for (std::size_t i = 0; i < b.size(); ++i) a[i][i] -= D(1);
    const auto x = solve(std::move(a), b);
    double largest = 0;
    for (std::size_t i = 0; i < b.size(); ++i) { g[i + 1] += x[i]; largest = std::max(largest, std::abs(x[i].hi)); }
    return largest;
}

// Real eigenvalues by reduction to Hessenberg form and the shifted QR iteration (Francis 1961; Martin, Peters & Wilkinson
// 1970, Numer. Math. 14:219; one complex shift per step here, carried out on the real matrix as a double step).
std::vector<double> realEigenvalues(Matrix a) {
    const int n = int(a.size());
    for (int m = 1; m < n - 1; ++m) {
        int p = m;
        for (int j = m; j < n; ++j) if (abs(a[j][m - 1]) > abs(a[p][m - 1])) p = j;
        if (a[p][m - 1].hi == 0) continue;
        std::swap(a[p], a[m]);
        for (auto& row : a) std::swap(row[p], row[m]);
        for (int i = m + 1; i < n; ++i) {
            const D y = a[i][m - 1] / a[m][m - 1];
            for (int j = m - 1; j < n; ++j) a[i][j] -= y * a[m][j];
            for (int j = 0; j < n; ++j) a[j][m] += y * a[j][i];
        }
    }
    std::vector<double> found;
    int last = n - 1, count = 0;
    while (last >= 0) {
        int l = last;
        while (l > 0 && std::abs(a[l][l - 1].hi) > 1e-31 * (std::abs(a[l][l].hi) + std::abs(a[l - 1][l - 1].hi))) --l;
        if (l == last) { found.push_back(a[last][last].toDouble()); --last; count = 0; continue; }
        const D half = D(0.5) * (a[last - 1][last - 1] - a[last][last]), w = a[last][last - 1] * a[last - 1][last], q = half * half + w;
        if (l == last - 1) {
            if (q.hi >= 0) {
                const D z = half + (half.hi >= 0 ? sqrt(q) : -sqrt(q));
                found.push_back((a[last][last] + z).toDouble());
                found.push_back((z.hi != 0 ? a[last][last] - w / z : a[last][last] + z).toDouble());
            }
            last -= 2; count = 0; continue;
        }
        if (++count > 400) throw std::runtime_error("renormalization spectrum: the QR iteration did not converge");
        D trace = a[last - 1][last - 1] + a[last][last], det = a[last - 1][last - 1] * a[last][last] - w;
        if (count % 11 == 0) { const D s = abs(a[last][last - 1]) + abs(a[last - 1][last - 2]); trace = D(1.5) * s; det = s * s; }
        // First column of (H - s1)(H - s2), then the bulge is chased down with 3x3 Householder reflections.
        D x = a[l][l] * (a[l][l] - trace) + a[l][l + 1] * a[l + 1][l] + det, y = a[l + 1][l] * (a[l][l] + a[l + 1][l + 1] - trace);
        D z = l + 2 <= last ? a[l + 1][l] * a[l + 2][l + 1] : D(0);
        for (int k = l; k < last; ++k) {
            const int rows = std::min(3, last - k + 1);
            D v[3]{x, y, rows == 3 ? z : D(0)};
            const D scale = abs(v[0]) + abs(v[1]) + abs(v[2]);
            if (scale.hi != 0) {
                for (auto& e : v) e /= scale;
                const D norm = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                v[0] += v[0].hi >= 0 ? norm : -norm;
                const D f = D(2) / (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                for (int j = std::max(k - 1, l); j <= last; ++j) {
                    D s(0);
                    for (int i = 0; i < rows; ++i) s += v[i] * a[k + i][j];
                    s *= f;
                    for (int i = 0; i < rows; ++i) a[k + i][j] -= s * v[i];
                }
                for (int i = l; i <= std::min(k + 3, last); ++i) {
                    D s(0);
                    for (int j = 0; j < rows; ++j) s += a[i][k + j] * v[j];
                    s *= f;
                    for (int j = 0; j < rows; ++j) a[i][k + j] -= s * v[j];
                }
            }
            x = a[k + 1][k];
            y = k + 2 <= last ? a[k + 2][k] : D(0);
            z = k + 3 <= last ? a[k + 3][k] : D(0);
        }
        for (int i = l + 2; i <= last; ++i) for (int j = l; j < i - 1; ++j) a[i][j] = D(0);
    }
    std::sort(found.begin(), found.end(), [](double p, double q) { return std::abs(p) > std::abs(q); });
    return found;
}

// The map 1 - a |x|^z at the accumulation of the superstable parameters of period n^k, renormalized a few times.
Vector startingMap(int z, int n, std::size_t terms) {
    const auto orbit = [&](D a, int steps) {
        D x(0);
        while (steps-- > 0) x = D(1) - a * power(x, z);
        return x;
    };
    const auto root = [&](D lo, D hi, int steps) {
        const bool sign = orbit(lo, steps).hi > 0;
        for (int k = 0; k < 100; ++k) { const D mid = D(0.5) * (lo + hi); ((orbit(mid, steps).hi > 0) == sign ? lo : hi) = mid; }
        return D(0.5) * (lo + hi);
    };
    std::vector<D> a{D(0)};
    int period = n;
    if (n == 2) a.push_back(D(1));
    else {   // the last superstable orbit of period n before a = 2: the pattern R L^(n-2)
        double at = 0;
        for (double s = 1; s < 2; s += 1e-4) if (orbit(D(s), n).hi * orbit(D(s + 1e-4), n).hi < 0) at = s;
        if (at == 0) throw std::runtime_error("renormalization spectrum: no superstable orbit found");
        a.push_back(root(D(at), D(at + 1e-4), n));
    }
    const int levels = n == 2 ? 8 : n == 3 ? 5 : 4;
    for (int k = 2; k <= levels; ++k) {
        period *= n;
        const D last = a.back(), gap = n == 2 || k > 2 ? last - a[a.size() - 2] : D(2) - last;
        const D step = gap * D(n == 2 ? 0.002 : 5e-5);
        D q = last + step * D(n == 2 ? 10 : 2);
        const bool sign = orbit(q, period).hi > 0;
        std::vector<D> zeros;
        // Doubling: the next zero. Tupling: the n-tupled copy of the pattern is the last zero inside the window of period n.
        D previous = q;
        for (int i = 0; i < (n == 2 ? 2000 : 4000); ++i) {
            const D next = previous + step;
            if ((orbit(next, period).hi > 0) != sign) { zeros.push_back(root(previous, next, period)); break; }
            previous = next;
        }
        if (zeros.empty()) throw std::runtime_error("renormalization spectrum: the cascade was lost");
        a.push_back(zeros.front());
    }
    const std::size_t m = a.size();
    const D ratio = (a[m - 1] - a[m - 2]) / (a[m - 2] - a[m - 3]);
    Vector f(terms + 1);
    f[0] = D(1);
    f[1] = -(a[m - 1] + (a[m - 1] - a[m - 2]) * ratio / (D(1) - ratio));
    for (int k = 0; k < (n > 2 ? 2 : z > 2 ? 4 : 6); ++k) f = renormalize(f, z, n);
    return f;
}
}  // namespace

namespace renormalization_class {
std::vector<D> fixedPoint(int z, int n, std::size_t terms) {
    auto g = startingMap(z, n, terms);
    double moved = 1;
    for (int k = 0; k < 20 && !(moved < 1e-27); ++k) moved = newtonStep(g, z, n);
    if (!(moved < 1e-20)) throw std::runtime_error("renormalization: Newton's method did not converge");
    return g;
}
std::vector<std::vector<D>> linearization(const std::vector<D>& g, int z, int n) { return derivative(g, z, n); }
std::vector<D> solveLinear(std::vector<std::vector<D>> a, std::vector<D> b) { return solve(std::move(a), std::move(b)); }
}  // namespace renormalization_class

RenormalizationSpectrum renormalizationSpectrum(int z, int n, std::size_t terms) {
    if ((z != 2 && z != 4) || (n != 2 && n != 3) || terms < 20 || terms > 60)
        throw std::invalid_argument("renormalization spectrum: degree 2 or 4, tupling 2 or 3, 20 to 60 terms");
    const auto g = renormalization_class::fixedPoint(z, n, terms);
    RenormalizationSpectrum out;
    out.alpha = inverse(criticalValue(g, z, n)).toDouble();
    for (const auto& c : g) out.fixedPoint.push_back(c.toDouble());
    const auto full = realEigenvalues(derivative(g, z, n));
    auto shorter = g;
    shorter.resize(g.size() - 8);
    for (int k = 0; k < 6; ++k) newtonStep(shorter, z, n);
    const auto check = realEigenvalues(derivative(shorter, z, n));
    for (const double v : full) {
        if (!std::any_of(check.begin(), check.end(), [&](double w) { return std::abs(v / w - 1) < 1e-7; })) continue;
        int order = 0;
        for (int k = z; k < 12 * z; k += z) if (std::abs(v / std::pow(out.alpha, -k) - 1) < 1e-6) order = k;
        out.values.push_back({v, order});
    }
    if (out.values.empty() || !(out.values[0].value > 1)) throw std::runtime_error("renormalization spectrum: no expanding eigenvalue found");
    out.delta = out.values[0].value;
    return out;
}

}  // namespace dynsyslab::core
