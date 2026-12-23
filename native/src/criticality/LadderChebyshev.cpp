// Double-double Chebyshev tools of the criticality ladder's float shooting (LadderInternal.hpp). psi on t = x^2 in [0, 1]
// as sum_k c_k T_k(2t - 1); values at the Chebyshev points of the first kind, coefficients by the discrete cosine transform,
// evaluation by Clenshaw's recurrence (Trefethen 2013, Approximation Theory and Approximation Practice, SIAM, ch. 3, 8;
// Clenshaw 1955, Math. Tables Aids Comput. 9:118). The renormalization psi(psi(s^2 t)^2) / s only evaluates psi on [0, 1].
#include "LadderInternal.hpp"

#include <Eigen/Dense>

#include <cmath>
#include <map>
#include <stdexcept>

namespace dynsyslab::core::criticality::detail {
namespace {
double toD(const DD& x) { return x.hi + x.lo; }
const DD kPi(3.141592653589793116, 1.2246467991473532e-16);

// cos x for |x| <= pi in double-double: Taylor series at x/4, then two double-angle steps.
DD ddCos(const DD& x) {
    const DD y = x * DD(0.25), y2 = y * y;
    DD term(1), sum(1);
    for (int k = 1; k < 30; ++k) { term = term * y2 / DD(double((2 * k - 1) * (2 * k))) * DD(-1); sum = sum + term; }
    for (int i = 0; i < 2; ++i) sum = DD(2) * sum * sum - DD(1);
    return sum;
}
// cos(pi m / (2N)), m = 0 .. 4N - 1.
const std::vector<DD>& cosTable(std::size_t N) {
    static std::map<std::size_t, std::vector<DD>> cache;
    auto& t = cache[N];
    if (t.empty()) {
        t.resize(4 * N);
        for (std::size_t m = 0; m < 4 * N; ++m) {
            // reduce to [0, pi]: cos(pi m / 2N) with m mod 4N; for m > 2N use cos(2 pi - x) = cos x
            const std::size_t r = m <= 2 * N ? m : 4 * N - m;
            t[m] = ddCos(kPi * DD(double(r)) / DD(double(2 * N)));
        }
    }
    return t;
}
DD node(std::size_t N, std::size_t j) { return (DD(1) + cosTable(N)[(2 * j + 1) % (4 * N)]) * DD(0.5); }
Cheb fit(const std::vector<DD>& v) {
    const std::size_t N = v.size();
    const auto& t = cosTable(N);
    Cheb c(N, DD(0));
    for (std::size_t k = 0; k < N; ++k) {
        DD s(0);
        for (std::size_t j = 0; j < N; ++j) s = s + v[j] * t[(k * (2 * j + 1)) % (4 * N)];
        c[k] = s * DD(2.0 / double(N));
    }
    c[0] = c[0] * DD(0.5);
    return c;
}
// T_k^(m)(1) for m <= 3.
DD derivativeAtOne(std::size_t k, int m) {
    const double q = double(k) * double(k);
    switch (m) {
    case 0: return DD(1);
    case 1: return DD(q);
    case 2: return DD(q) * DD(q - 1) / DD(3);
    default: return DD(q) * DD(q - 1) * DD(q - 4) / DD(15);
    }
}
std::vector<double> solveDouble(const std::vector<std::vector<double>>& A, const std::vector<double>& b) {
    const Eigen::Index n = Eigen::Index(b.size());
    Eigen::MatrixXd M(n, n); Eigen::VectorXd y(n);
    for (Eigen::Index i = 0; i < n; ++i) { for (Eigen::Index j = 0; j < n; ++j) M(i, j) = A[std::size_t(i)][std::size_t(j)]; y[i] = b[std::size_t(i)]; }
    const Eigen::VectorXd x = M.partialPivLu().solve(y);
    return std::vector<double>(x.data(), x.data() + x.size());
}
}  // namespace

DD chebValue(const Cheb& c, DD t) {
    const DD x = DD(2) * t - DD(1), x2 = DD(2) * x;
    DD b1(0), b2(0);
    for (std::size_t k = c.size(); k-- > 1;) { const DD b0 = c[k] + x2 * b1 - b2; b2 = b1; b1 = b0; }
    return c[0] + x * b1 - b2;
}
double chebValue(const Cheb& c, double t) {
    const double x = 2 * t - 1, x2 = 2 * x;
    double b1 = 0, b2 = 0;
    for (std::size_t k = c.size(); k-- > 1;) { const double b0 = toD(c[k]) + x2 * b1 - b2; b2 = b1; b1 = b0; }
    return toD(c[0]) + x * b1 - b2;
}

DD chebTaylor(const Cheb& c, int m, bool atOne) {
    DD s(0);
    for (std::size_t k = 0; k < c.size(); ++k) {
        DD d = derivativeAtOne(k, m);
        if (!atOne && (k + std::size_t(m)) % 2) d = DD(0) - d;   // T_k^(m)(-1) = (-1)^(k+m) T_k^(m)(1)
        s = s + c[k] * d;
    }
    // d/dt = 2 d/dx; divide by m!
    const double scale[4] = {1, 2, 2, 8.0 / 6.0};
    return s * DD(scale[m]);
}

void chebNormalize(Cheb& c) {
    // psi(0) = sum_k c_k (-1)^k = 1 through c_0. The set {psi(0) = 1} is R-invariant: R psi(0) = psi(psi(0)^2) / psi(1).
    DD rest(0);
    for (std::size_t k = 1; k < c.size(); ++k) rest = k % 2 ? rest - c[k] : rest + c[k];
    c[0] = DD(1) - rest;
}

std::vector<double> chebLift(const std::vector<double>& v) {
    std::vector<double> out(v.size() + 1, 0.0);
    double rest = 0;
    for (std::size_t k = 1; k < out.size(); ++k) { out[k] = v[k - 1]; rest += k % 2 ? -out[k] : out[k]; }
    out[0] = -rest;
    return out;
}

Cheb chebRenormalize(const Cheb& c) {
    const std::size_t N = c.size();
    const DD s = chebValue(c, DD(1)), s2 = s * s;
    std::vector<DD> v(N);
    for (std::size_t j = 0; j < N; ++j) {
        const DD a = chebValue(c, s2 * node(N, j));
        v[j] = chebValue(c, a * a) / s;
    }
    Cheb r = fit(v);
    chebNormalize(r);
    return r;
}

std::vector<std::vector<double>> chebJacobian(const Cheb& c) {
    // On the tangent space of {psi(0) = 1}: coordinates c_1 .. c_(N-1), c_0 following (chebNormalize).
    const std::size_t N = c.size();
    const Cheb r0 = chebRenormalize(c);
    std::vector<std::vector<double>> J(N - 1, std::vector<double>(N - 1, 0.0));
    const double h = 1e-13;
    for (std::size_t k = 1; k < N; ++k) {
        Cheb cp = c; cp[k] = cp[k] + DD(h);
        chebNormalize(cp);
        const Cheb r1 = chebRenormalize(cp);
        for (std::size_t i = 1; i < N; ++i) J[i - 1][k - 1] = toD((r1[i] - r0[i]) / DD(h));
    }
    return J;
}

Cheb chebFixedPoint(int z, int N) {
    const auto Phi = collocationSeed(z, 18);
    std::vector<DD> v(static_cast<std::size_t>(N));
    for (std::size_t j = 0; j < v.size(); ++j) {
        const double t = toD(node(std::size_t(N), j));
        const double u = std::pow(t, z / 2);
        double p = 0; for (std::size_t i = Phi.size(); i-- > 0;) p = p * u + Phi[i];
        v[j] = DD(p);
    }
    Cheb c = fit(v);
    chebNormalize(c);
    for (int it = 0; it < 8; ++it) {
        const Cheb r = chebRenormalize(c);
        auto J = chebJacobian(c);
        std::vector<double> F(c.size() - 1);
        double norm = 0;
        for (std::size_t i = 0; i + 1 < c.size(); ++i) { J[i][i] -= 1; F[i] = toD(r[i + 1] - c[i + 1]); norm = std::max(norm, std::abs(F[i])); }
        if (norm < 1e-29) break;
        const auto d = solveDouble(J, F);
        for (std::size_t i = 1; i < c.size(); ++i) c[i] = c[i] - DD(d[i - 1]);
        chebNormalize(c);
    }
    if (z >= 4) chebProject(c, z);
    return c;
}

void chebProject(Cheb& c, int order) {
    if (c.size() < 4) throw std::invalid_argument("chebProject: at least 4 coefficients");
    // t - t^2 = (1 - T_2) / 8;  t^2 - t^3 = (2 + T_1 - 2 T_2 - T_3) / 32.
    if (order >= 4) {
        const DD a2 = chebTaylor(c, 1, false);
        c[0] = c[0] - a2 / DD(8); c[2] = c[2] + a2 / DD(8);   // (1 - T_2) / 8 vanishes at t = 0: psi(0) is kept
    }
    if (order >= 6) {
        const DD a4 = chebTaylor(c, 2, false);
        c[0] = c[0] - a4 * DD(2.0 / 32); c[1] = c[1] - a4 / DD(32); c[2] = c[2] + a4 * DD(2.0 / 32); c[3] = c[3] + a4 / DD(32);
    }
}

int kneadingSide(const Cheb& c, std::size_t length) {
    // The Feigenbaum sequence: A_(n+1) = A_n c A_n, c = R when A_n holds an even number of R (Collet & Eckmann 1980,
    // Iterated maps of the interval, Birkhauser, II.3).
    static std::vector<bool> F{true};
    while (F.size() < length) {
        std::size_t r = 0; for (bool b : F) r += b;
        std::vector<bool> b = F; b.push_back(r % 2 == 0); b.insert(b.end(), F.begin(), F.end());
        F = std::move(b);
    }
    double x = chebValue(c, 0.0);   // x_1 = f(0)
    int parity = 0;
    for (std::size_t n = 0; n < length; ++n) {
        const int sym = x > 0 ? 1 : x < 0 ? -1 : 0;
        const int ref = F[n] ? 1 : -1;
        if (sym != ref) return (parity % 2 == 0 ? 1 : -1) * (sym > ref ? 1 : -1);
        parity += sym > 0;
        x = chebValue(c, x * x);
        if (!std::isfinite(x) || std::abs(x) > 1e6) return parity % 2 == 0 ? 1 : -1;
    }
    return 0;
}

double chebDistance(const Cheb& a, const Cheb& b) {
    double d = 0;
    for (std::size_t i = 0; i < std::max(a.size(), b.size()); ++i)
        d += std::abs(toD((i < a.size() ? a[i] : DD(0)) - (i < b.size() ? b[i] : DD(0))));
    return d;
}

}  // namespace dynsyslab::core::criticality::detail
