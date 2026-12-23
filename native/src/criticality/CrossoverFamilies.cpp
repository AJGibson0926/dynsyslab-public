// Period-doubling cascades of two-parameter families near the tricritical point (core/criticality/CriticalityLadder.hpp,
// Theorem LC6 of research/theory-compendium/CRITICALITY-LADDER.md): the quartic family x -> mu - eps x^2 - x^4 (Chang,
// Wortis & Wright 1981, Phys. Rev. A 24:2669, the tricritical crossover) and the planar quartic Henon-like family
// (x, y) -> (mu - eps x^2 - x^4 - b y, x).
//
// 1-D: the superstable parameter mu_n (f^(2^n)(0) = 0) is found by bisection on the kneading comparison with the periodic
// sequence A_n C (Milnor & Thurston 1988, LNM 1342:465; the family is a full family with negative Schwarzian, so the
// kneading is monotone in mu for eps >= 0), in double-double. Planar: the parameter where the period-2^n orbit has
// trace(DF^(2^n)) = 0, by Newton for the orbit (single shooting on F^p(z) = z) and the secant method in mu.
#include <dynsyslab/core/criticality/CriticalityLadder.hpp>
#include <dynsyslab/numerics/DoubleDouble.hpp>

#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core::criticality {
namespace {
using DD = numerics::DoubleDouble;
double toD(const DD& x) { return x.hi + x.lo; }

// A_n: the symbols (true = R) of x_1 .. x_(2^n - 1) of the superstable 2^n-cycle.
std::vector<bool> superstableWord(int n) {
    std::vector<bool> a;
    for (int k = 0; k < n; ++k) {
        if (a.empty()) { a.push_back(true); continue; }
        std::size_t r = 0; for (bool x : a) r += x;
        std::vector<bool> b = a; b.push_back(r % 2 == 0); b.insert(b.end(), a.begin(), a.end());
        a = std::move(b);
    }
    return a;
}

// Sign of (kneading of f_mu) - (A_n C) in the twisted order: +1 above (mu > mu_n), -1 below, 0 if equal.
int compareKneading(const DD& mu, double eps, const std::vector<bool>& word) {
    DD x(0);
    int parity = 0;
    const auto f = [&](const DD& v) { const DD v2 = v * v; return mu - DD(eps) * v2 - v2 * v2; };
    x = f(x);   // x_1
    for (std::size_t k = 0; k <= word.size(); ++k) {
        const int sym = x.hi > 0 ? 1 : x.hi < 0 ? -1 : 0;
        const int ref = k < word.size() ? (word[k] ? 1 : -1) : 0;   // the last symbol of A_n C is C
        if (sym != ref) return (parity % 2 == 0 ? 1 : -1) * (sym > ref ? 1 : -1);
        parity += sym > 0;
        x = f(x);
    }
    return 0;
}

DD superstable(int n, double eps, DD lo, DD hi) {
    const auto word = superstableWord(n);
    for (int it = 0; it < 220; ++it) {
        const DD mid = (lo + hi) * DD(0.5);
        if (toD(hi - lo) <= 1e-31 * std::abs(toD(mid)) + 1e-300) break;
        const int s = compareKneading(mid, eps, word);
        if (s == 0) return mid;
        if (s > 0) hi = mid; else lo = mid;
    }
    return (lo + hi) * DD(0.5);
}

void finishRatios(FamilyCascade& c) {
    for (std::size_t n = 1; n + 1 < c.mu.size(); ++n) c.ratio.push_back((c.mu[n] - c.mu[n - 1]) / (c.mu[n + 1] - c.mu[n]));
    const std::size_t m = c.mu.size();
    if (m >= 3) {
        const double d = (c.mu[m - 2] - c.mu[m - 3]) / (c.mu[m - 1] - c.mu[m - 2]);
        c.muInfinity = c.mu[m - 1] + (c.mu[m - 1] - c.mu[m - 2]) / (d - 1);
    }
}

// Planar map and its Jacobian.
struct P { double x, y; };
P step(const P& z, double mu, double eps, double b) { const double x2 = z.x * z.x; return {mu - eps * x2 - x2 * x2 - b * z.y, z.x}; }
double dfdx(double x, double eps) { return -2 * eps * x - 4 * x * x * x; }

// The period-p orbit through z (Newton on F^p(z) - z) and 1 + trace(DF^p) + det(DF^p): zero exactly where the orbit
// has the multiplier -1 (det DF = b, so det DF^p = b^p). Returns false if Newton fails.
bool periodicOrbit(P& z, int p, double mu, double eps, double b, double& flip) {
    for (int it = 0; it < 60; ++it) {
        P w = z;
        std::array<double, 4> M{1, 0, 0, 1};   // DF^p, row-major
        for (int k = 0; k < p; ++k) {
            const double a = dfdx(w.x, eps);
            M = {a * M[0] - b * M[2], a * M[1] - b * M[3], M[0], M[1]};   // J = [[a, -b], [1, 0]]; M <- J M
            w = step(w, mu, eps, b);
            if (!std::isfinite(w.x) || std::abs(w.x) > 1e3) return false;
        }
        const double gx = w.x - z.x, gy = w.y - z.y;
        flip = 1 + M[0] + M[3] + (M[0] * M[3] - M[1] * M[2]);
        if (std::abs(gx) + std::abs(gy) < 1e-12 * p) return true;
        const double a11 = M[0] - 1, a12 = M[1], a21 = M[2], a22 = M[3] - 1, det = a11 * a22 - a12 * a21;
        if (det == 0) return false;
        z.x -= (a22 * gx - a12 * gy) / det;
        z.y -= (-a21 * gx + a11 * gy) / det;
    }
    return false;
}

// The flip (period-doubling) parameter of the period-p orbit in [lo, lo + width]: march with Newton continuation from
// the attracting orbit z at lo until the flip function changes sign, then bisect. z returns the orbit at the flip.
double flipParameter(P& z, int p, double lo, double width, double eps, double b) {
    double f0 = 0;
    if (!periodicOrbit(z, p, lo, eps, b, f0)) throw std::runtime_error("planar cascade: no period-" + std::to_string(p) + " orbit");
    const int steps = 40;
    double m0 = lo;
    for (int i = 1; i <= steps; ++i) {
        const double m1 = lo + width * i / steps;
        P w = z; double f1 = 0;
        if (!periodicOrbit(w, p, m1, eps, b, f1)) throw std::runtime_error("planar cascade: continuation of the period-" + std::to_string(p) + " orbit failed");
        if ((f1 > 0) != (f0 > 0)) {
            double a = m0, c = m1;
            for (int it = 0; it < 80 && c - a > 1e-16 * std::abs(c); ++it) {
                const double m = 0.5 * (a + c);
                P u = z; double fm = 0;
                if (!periodicOrbit(u, p, m, eps, b, fm)) throw std::runtime_error("planar cascade: bisection lost the period-" + std::to_string(p) + " orbit");
                if ((fm > 0) == (f0 > 0)) { a = m; z = u; } else c = m;
            }
            return 0.5 * (a + c);
        }
        z = w; m0 = m1; f0 = f1;
    }
    throw std::runtime_error("planar cascade: no flip of the period-" + std::to_string(p) + " orbit in the window");
}
}  // namespace

FamilyCascade quarticCascade(double eps, int levels) {
    if (eps < 0) throw std::invalid_argument("quarticCascade: eps must be >= 0");
    FamilyCascade c;
    c.eps = eps;
    std::vector<DD> mu{DD(0)};   // n = 0: f(0) = 0
    // n = 1: the root of 1 - eps mu - mu^3 = 0 in (0, 1], by bisection on the kneading (bracket [0.01, 2]).
    mu.push_back(superstable(1, eps, DD(0.01), DD(2)));
    for (int n = 2; n <= levels; ++n) {
        const DD gap = mu[std::size_t(n - 1)] - mu[std::size_t(n - 2)];
        mu.push_back(superstable(n, eps, mu[std::size_t(n - 1)] + gap * DD(1e-3), mu[std::size_t(n - 1)] + gap));
    }
    for (const auto& m : mu) c.mu.push_back(toD(m));
    finishRatios(c);
    return c;
}

FamilyCascade planarQuarticCascade(double eps, double b, int levels) {
    // mu[n] is the flip parameter of the period-2^n orbit (multiplier -1), the Henon-like analogue of the doubling
    // points; their gap ratios tend to delta (Collet, Eckmann & Koch 1981, J. Stat. Phys. 25:1; de Carvalho, Lyubich &
    // Martens 2005, J. Stat. Phys. 121:611).
    FamilyCascade c;
    c.eps = eps; c.b = b;
    P z{0.05, 0.05};
    c.mu.push_back(flipParameter(z, 1, 0.05, 2.0, eps, b));
    double width = 1.0;
    for (int n = 1; n <= levels; ++n) {
        const int p = 1 << n;
        const double start = c.mu.back() + 0.03 * width;
        // Off the flip the p-orbit splits from the old one; settle onto it by forward iteration from a nudged point,
        // and check that Newton did not fall back onto the period-p/2 orbit.
        P w{z.x + 1e-2, z.y - 1e-2};
        for (int k = 0; k < 2000 * p; ++k) w = step(w, start, eps, b);
        double f0 = 0;
        if (!periodicOrbit(w, p, start, eps, b, f0)) throw std::runtime_error("planar cascade: no period-" + std::to_string(p) + " orbit");
        P h = w;
        for (int k = 0; k < p / 2; ++k) h = step(h, start, eps, b);
        if (std::abs(h.x - w.x) + std::abs(h.y - w.y) < 1e-9) throw std::runtime_error("planar cascade: fell back on the period-" + std::to_string(p / 2) + " orbit");
        const double mu = flipParameter(w, p, start, (n == 1 ? 1.0 : 0.9 * width), eps, b);
        width = mu - c.mu.back();
        c.mu.push_back(mu);
        z = w;
    }
    finishRatios(c);
    return c;
}

}  // namespace dynsyslab::core::criticality
