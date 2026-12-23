// Route A with double-double coefficients (experiment, docs/architecture/RK_ENCLOSURE.md): the iterate F^N, N = 2^k, of the
// coupled family as three Taylor-model components on a thin window. Coefficients are double-doubles (Dekker 1971; Hida, Li &
// Bailey 2001), the remainder is a double. Products add the weighted norm of the pairs beyond the degree caps and a rounding
// term 3e-28 ||a|| ||b|| (m 2^-104 with m <= 3000 terms). The map parameters are the double values of 1.2796264270109, 0.2, ...
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

namespace {
struct DD { double hi{0}, lo{0}; };
inline DD twoSum(double a, double b) { const double s = a + b, z = s - a; return {s, (a - (s - z)) + (b - z)}; }
inline DD add(DD a, DD b) { DD s = twoSum(a.hi, b.hi); s.lo += a.lo + b.lo; const double h = s.hi + s.lo; return {h, s.lo - (h - s.hi)}; }
inline DD mul(DD a, DD b) { const double p = a.hi * b.hi; const double e = std::fma(a.hi, b.hi, -p) + (a.hi * b.lo + a.lo * b.hi); const double h = p + e; return {h, e - (h - p)}; }
inline DD neg(DD a) { return {-a.hi, -a.lo}; }

struct Poly {   // total degree <= T in (x, y), degree <= Z in z, about centre; weights r^alpha
    int T, Z; std::array<double, 3> r;
    std::vector<DD> c; double err{0};
    std::vector<std::array<int, 3>> e; std::vector<double> w;
    Poly(int T_, int Z_, std::array<double, 3> r_) : T(T_), Z(Z_), r(r_) {
        for (int i = 0; i <= T; ++i) for (int j = 0; i + j <= T; ++j) for (int k = 0; k <= Z; ++k) {
            e.push_back({i, j, k}); w.push_back(std::pow(r[0], i) * std::pow(r[1], j) * std::pow(r[2], k));
        }
        c.assign(e.size(), DD{});
    }
    std::size_t idx(int i, int j, int k) const {   // position in the enumeration above
        const std::size_t before = std::size_t(i) * std::size_t(T + 1) - std::size_t(i) * std::size_t(i - 1) / 2;   // sum_{i'<i} (T - i' + 1)
        return (before + std::size_t(j)) * std::size_t(Z + 1) + std::size_t(k);
    }
    double norm() const { double s = 0; for (std::size_t q = 0; q < c.size(); ++q) s += (std::abs(c[q].hi) + std::abs(c[q].lo)) * w[q]; return s * (1 + 1e-12); }
};
Poly zeroLike(const Poly& a) { Poly r(a.T, a.Z, a.r); return r; }
Poly operator+(const Poly& a, const Poly& b) { Poly r = a; for (std::size_t q = 0; q < r.c.size(); ++q) r.c[q] = add(a.c[q], b.c[q]); r.err = a.err + b.err + 1e-31 * (a.norm() + b.norm()); return r; }
Poly scale(const Poly& a, double s) { Poly r = a; for (auto& x : r.c) x = mul(x, DD{s, 0}); r.err = std::abs(s) * a.err + 1e-31 * std::abs(s) * a.norm(); return r; }
Poly operator*(const Poly& a, const Poly& b) {
    Poly r = zeroLike(a); double tail = 0;
    for (std::size_t p = 0; p < a.c.size(); ++p) {
        if (a.c[p].hi == 0) continue;
        for (std::size_t q = 0; q < b.c.size(); ++q) {
            if (b.c[q].hi == 0) continue;
            const int i = a.e[p][0] + b.e[q][0], j = a.e[p][1] + b.e[q][1], k = a.e[p][2] + b.e[q][2];
            if (i + j > a.T || k > a.Z) { tail += (std::abs(a.c[p].hi) * std::abs(b.c[q].hi)) * a.w[p] * b.w[q]; continue; }
            const std::size_t at = a.idx(i, j, k);
            r.c[at] = add(r.c[at], mul(a.c[p], b.c[q]));
        }
    }
    const double na = a.norm(), nb = b.norm();
    r.err = a.err * (nb + b.err) + na * b.err + tail * (1 + 1e-9) + 3e-28 * na * nb;
    return r;
}
Poly constant(const Poly& like, double v) { Poly r = zeroLike(like); r.c[0] = DD{v, 0}; return r; }
Poly variable(const Poly& like, int k) { Poly r = zeroLike(like); std::array<int, 3> e{0, 0, 0}; e[std::size_t(k)] = 1; r.c[like.idx(e[0], e[1], e[2])] = DD{1, 0}; return r; }
}  // namespace

int main(int argc, char** argv) {
    const int T = argc > 1 ? std::atoi(argv[1]) : 24, Z = argc > 2 ? std::atoi(argv[2]) : 4;
    const double fy = argc > 3 ? std::atof(argv[3]) : 1e-3, a = 1.2796264270109;
    const double sigma[5] = {-0.6203944247, -0.2401015650, -0.3626840388, -0.3923191990, -0.3995};
    const auto F = [&](const double* w, double* o) { o[0] = 1 - a * w[0] * w[0] + 0.2 * w[1] + 0.3 * w[2] + 0.2 * w[0] * w[2]; o[1] = w[0]; o[2] = 0.05 * w[2] + 0.5 * w[1] + 0.1 * w[0] * w[0]; };
    std::vector<std::array<double, 3>> orbit;
    double w[3] = {0.5, 0.5, 0.1}, o[3];
    for (int i = 0; i < 2000; ++i) { F(w, o); std::copy(o, o + 3, w); }
    for (int i = 0; i < 4096; ++i) { orbit.push_back({w[0], w[1], w[2]}); F(w, o); std::copy(o, o + 3, w); }
    double s = 1;
    for (int k = 1; k <= 5; ++k) {
        s *= std::abs(sigma[k - 1]);
        const int N = 1 << k;
        std::size_t best = 0;
        for (std::size_t n = 0; n < std::size_t(2 * N); ++n) if (std::abs(orbit[n][0]) < std::abs(orbit[best][0])) best = n;
        const auto c = orbit[best];
        const double rho = 1.2 * s;
        const auto t0 = std::chrono::steady_clock::now();
        const Poly P0(T, Z, {rho, rho * fy, rho * fy});
        // variables are deviations from the centre c: x = c0 + dx
        Poly dx = variable(P0, 0), dy = variable(P0, 1), dz = variable(P0, 2);
        Poly m1 = dx, m2 = dy, m3 = dz;
        m1.c[0] = DD{c[0], 0}; m2.c[0] = DD{c[1], 0}; m3.c[0] = DD{c[2], 0};
        for (int i = 0; i < N; ++i) {
            const Poly x2 = m1 * m1;
            Poly n1 = constant(P0, 1) + scale(x2, -a) + scale(m2, 0.2) + scale(m3, 0.3) + scale(m1 * m3, 0.2);
            Poly n3 = scale(m3, 0.05) + scale(m2, 0.5) + scale(x2, 0.1);
            m3 = n3; m2 = m1; m1 = n1;
        }
        // d/dy of m1 on the polydisc shrunk by 0.9 in y: sup_m m t^(m-1) / r_y with t = 0.9 is 9 * 0.9^8
        double dnorm = 0;
        for (std::size_t q = 0; q < m1.c.size(); ++q) if (m1.e[q][1] >= 1) dnorm += double(m1.e[q][1]) * (std::abs(m1.c[q].hi)) * m1.w[q] / m1.r[1] * std::pow(0.9, m1.e[q][1] - 1);
        const double derr = m1.err * 9 * std::pow(0.9, 8) / (m1.r[1]) * (1 + 1e-9);
        const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::cout << "k=" << k << " N=" << N << " radius " << rho << " (y,z " << rho * fy << ") err F1=" << m1.err << " F3=" << m3.err
                  << " |d_y F1| ~ " << dnorm << " deriv err " << derr << "  (" << sec << " s)\n" << std::flush;
    }
    return 0;
}
