// Harmonic balance and Hill's method for the first flip of the driven pendulum: the numerical part (HillFlip.hpp).
#include <dynsyslab/core/HillFlip.hpp>
#include "HillFlipDetail.hpp"

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace hill {
using C = std::complex<double>;

Layout::Layout(int harmonics) : N(harmonics), nTheta(2 * harmonics + 1), nU(2 * harmonics + 2), size(4 * harmonics + 4) {}

namespace {
constexpr double kPi = 3.141592653589793;

// Coefficients (doubled indices -maxIndex..maxIndex) of the function with values v on the grid t_k = 4 pi k / G.
std::vector<C> analyze(const std::vector<C>& v, int maxIndex) {
    const std::size_t G = v.size();
    std::vector<C> out(std::size_t(2 * maxIndex + 1));
    for (int j = -maxIndex; j <= maxIndex; ++j) {
        C s = 0;
        for (std::size_t k = 0; k < G; ++k) s += v[k] * std::polar(1.0, -0.5 * j * 4 * kPi * double(k) / double(G));
        out[std::size_t(j + maxIndex)] = s / double(G);
    }
    return out;
}

std::vector<C> synthesize(const std::vector<C>& coef, int firstIndex, int stride, std::size_t G) {
    std::vector<C> v(G, 0.0);
    for (std::size_t k = 0; k < G; ++k) {
        const double t = 4 * kPi * double(k) / double(G);
        C s = 0;
        for (std::size_t i = 0; i < coef.size(); ++i) s += coef[i] * std::polar(1.0, 0.5 * double(firstIndex + stride * int(i)) * t);
        v[k] = s;
    }
    return v;
}

}  // namespace

Evaluation evaluate(const HillFlipSettings& s, double beta, const HillFlipPoint& p, bool derivative) {
    const Layout L(s.harmonics);
    const int N = L.N;
    const std::size_t G = std::size_t(32 * N + 64);
    const auto th = synthesize(p.theta, -2 * N, 2, G), uu = synthesize(p.u, -2 * N - 1, 2, G);
    std::vector<C> sn(G), cs(G), cu(G), su(G);
    for (std::size_t k = 0; k < G; ++k) {
        sn[k] = std::sin(th[k]);
        cs[k] = std::cos(th[k]);
        cu[k] = cs[k] * uu[k];
        su[k] = sn[k] * uu[k];
    }
    const int span = 4 * N + 2;
    const auto S = analyze(sn, 2 * N), CU = analyze(cu, 2 * N + 1), Cc = analyze(cs, span), SU = analyze(su, span);
    auto at = [](const std::vector<C>& c, int j) { const int m = int(c.size() / 2); return std::abs(j) <= m ? c[std::size_t(j + m)] : C(0); };
    const std::vector<C>& ref = p.reference.empty() ? p.u : p.reference;
    Evaluation e;
    e.value.assign(L.size, 0.0);
    e.beta.assign(L.size, 0.0);
    for (int n = -N; n <= N; ++n) {
        const std::size_t r = L.theta(n);
        e.value[r] = lin(2 * n, beta) * p.theta[std::size_t(n + N)] + s.a * at(S, 2 * n) - (std::abs(n) == 1 ? 0.5 * s.kappa * p.amplitude : 0.0);
        e.beta[r] = C(0, double(n)) * p.theta[std::size_t(n + N)];
    }
    for (int k = 0; k < L.nU; ++k) {
        const int j = L.uIndex(k);
        const std::size_t r = L.u(k);
        e.value[r] = lin(j, beta) * p.u[std::size_t(k)] + s.a * at(CU, j);
        e.beta[r] = C(0, 0.5 * j) * p.u[std::size_t(k)];
    }
    C ell = -1.0;
    for (int k = 0; k < L.nU; ++k) ell += std::conj(ref[std::size_t(k)]) * p.u[std::size_t(k)];
    e.value[L.size - 1] = ell;
    if (!derivative) return e;
    const std::size_t d = L.size;
    e.jacobian.assign(d * d, 0.0);
    auto J = [&](std::size_t r, std::size_t c) -> C& { return e.jacobian[r * d + c]; };
    for (int n = -N; n <= N; ++n) {
        const std::size_t r = L.theta(n);
        for (int k = -N; k <= N; ++k) J(r, L.theta(k)) = s.a * at(Cc, 2 * n - 2 * k);
        J(r, L.theta(n)) += lin(2 * n, beta);
        if (std::abs(n) == 1) J(r, d - 1) = -0.5 * s.kappa;
    }
    for (int m = 0; m < L.nU; ++m) {
        const std::size_t r = L.u(m);
        const int jm = L.uIndex(m);
        for (int k = 0; k < L.nU; ++k) J(r, L.u(k)) = s.a * at(Cc, jm - L.uIndex(k));
        J(r, L.u(m)) += lin(jm, beta);
        for (int k = -N; k <= N; ++k) J(r, L.theta(k)) = -s.a * at(SU, jm - 2 * k);
    }
    for (int k = 0; k < L.nU; ++k) J(d - 1, L.u(k)) = std::conj(ref[std::size_t(k)]);
    return e;
}

std::vector<C> solve(std::vector<C> a, std::vector<C> b) {
    const std::size_t n = b.size();
    for (std::size_t c = 0; c < n; ++c) {
        std::size_t piv = c;
        for (std::size_t r = c + 1; r < n; ++r) if (std::abs(a[r * n + c]) > std::abs(a[piv * n + c])) piv = r;
        if (std::abs(a[piv * n + c]) == 0) throw std::runtime_error("Hill flip: singular matrix");
        if (piv != c) { for (std::size_t k = 0; k < n; ++k) std::swap(a[piv * n + k], a[c * n + k]); std::swap(b[piv], b[c]); }
        for (std::size_t r = c + 1; r < n; ++r) {
            const C f = a[r * n + c] / a[c * n + c];
            if (f == C(0)) continue;
            for (std::size_t k = c; k < n; ++k) a[r * n + k] -= f * a[c * n + k];
            b[r] -= f * b[c];
        }
    }
    std::vector<C> x(n);
    for (std::size_t r = n; r-- > 0;) {
        C s = b[r];
        for (std::size_t k = r + 1; k < n; ++k) s -= a[r * n + k] * x[k];
        x[r] = s / a[r * n + r];
    }
    return x;
}

std::vector<C> inverse(const std::vector<C>& a, std::size_t n) {
    std::vector<C> inv(n * n);
    for (std::size_t c = 0; c < n; ++c) {
        std::vector<C> e(n, 0.0);
        e[c] = 1;
        const auto x = solve(a, e);
        for (std::size_t r = 0; r < n; ++r) inv[r * n + c] = x[r];
    }
    return inv;
}

void symmetrize(HillFlipPoint& p) {
    const std::size_t nt = p.theta.size(), nu = p.u.size();
    auto th = p.theta, u = p.u;
    for (std::size_t i = 0; i < nt; ++i) p.theta[i] = 0.5 * (th[i] + std::conj(th[nt - 1 - i]));
    for (std::size_t i = 0; i < nu; ++i) p.u[i] = 0.5 * (u[i] + std::conj(u[nu - 1 - i]));
}

}  // namespace hill

using hill::C;

std::vector<C> fourierFromSamples(const std::vector<double>& samples, int N) {
    const std::size_t M = samples.size();
    std::vector<C> out(std::size_t(2 * N + 1));
    for (int n = -N; n <= N; ++n) {
        C s = 0;
        for (std::size_t k = 0; k < M; ++k) s += samples[k] * std::polar(1.0, -2 * 3.141592653589793 * n * double(k) / double(M));
        out[std::size_t(n + N)] = s / double(M);
    }
    return out;
}

HillFlipPoint refineHillFlip(const HillFlipSettings& s, double beta, HillFlipPoint p, int iterations, double* residual) {
    const hill::Layout L(s.harmonics);
    if (p.reference.empty()) p.reference = p.u;
    for (int it = 0; it <= iterations; ++it) {
        const auto e = hill::evaluate(s, beta, p, it < iterations);
        double norm = 0;
        for (const auto& v : e.value) norm = std::max(norm, std::abs(v));
        if (residual) *residual = norm;
        if (it == iterations) break;
        const auto dz = hill::solve(e.jacobian, e.value);
        for (int n = -L.N; n <= L.N; ++n) p.theta[std::size_t(n + L.N)] -= dz[L.theta(n)];
        for (int k = 0; k < L.nU; ++k) p.u[std::size_t(k)] -= dz[L.u(k)];
        p.amplitude -= dz[L.size - 1].real();
        hill::symmetrize(p);
    }
    return p;
}

HillFlipPoint hillFlipTangent(const HillFlipSettings& s, double beta, const HillFlipPoint& p) {
    const hill::Layout L(s.harmonics);
    const auto e = hill::evaluate(s, beta, p, true);
    std::vector<C> rhs(L.size);
    for (std::size_t r = 0; r < L.size; ++r) rhs[r] = -e.beta[r];
    const auto t = hill::solve(e.jacobian, rhs);
    HillFlipPoint out;
    out.theta.resize(std::size_t(L.nTheta));
    out.u.resize(std::size_t(L.nU));
    for (int n = -L.N; n <= L.N; ++n) out.theta[std::size_t(n + L.N)] = t[L.theta(n)];
    for (int k = 0; k < L.nU; ++k) out.u[std::size_t(k)] = t[L.u(k)];
    out.amplitude = t[L.size - 1].real();
    hill::symmetrize(out);
    return out;
}

HillFlipPoint hillFlipSeed(const HillFlipSettings& s, double beta, std::vector<C> theta, double amplitude, int iterations) {
    const hill::Layout L(s.harmonics);
    if (int(theta.size()) != L.nTheta) throw std::invalid_argument("Hill flip seed: 2N + 1 coefficients of theta");
    HillFlipPoint p;
    p.theta = std::move(theta);
    p.u.assign(std::size_t(L.nU), 0.0);
    p.u[std::size_t(L.N)] = 1;
    p.u[std::size_t(L.N + 1)] = 1;
    p.amplitude = amplitude;
    // Harmonic balance alone first (theta rows and columns), then the Hill kernel by inverse iteration.
    for (int it = 0; it < 6; ++it) {
        const auto e = hill::evaluate(s, beta, p, true);
        std::vector<C> a(std::size_t(L.nTheta * L.nTheta)), b(std::size_t(L.nTheta));
        for (int r = 0; r < L.nTheta; ++r) {
            b[std::size_t(r)] = e.value[std::size_t(r)];
            for (int c = 0; c < L.nTheta; ++c) a[std::size_t(r * L.nTheta + c)] = e.jacobian[std::size_t(r) * L.size + std::size_t(c)];
        }
        const auto dz = hill::solve(a, b);
        for (int r = 0; r < L.nTheta; ++r) p.theta[std::size_t(r)] -= dz[std::size_t(r)];
        hill::symmetrize(p);
    }
    for (int it = 0; it < 30; ++it) {
        const auto e = hill::evaluate(s, beta, p, true);
        std::vector<C> h(std::size_t(L.nU * L.nU));
        for (int r = 0; r < L.nU; ++r)
            for (int c = 0; c < L.nU; ++c) h[std::size_t(r * L.nU + c)] = e.jacobian[L.u(r) * L.size + L.u(c)];
        auto next = hill::solve(h, p.u);
        double norm = 0;
        for (const auto& v : next) norm += std::norm(v);
        for (auto& v : next) v /= std::sqrt(norm);
        p.u = next;
    }
    // Make u real (u_{-m} = conj u_m): u = c u_real, so conj(u_{-m}) / u_m = conj(c) / c for every m.
    std::size_t big = 0;
    for (std::size_t k = 0; k < p.u.size(); ++k) if (std::abs(p.u[k]) > std::abs(p.u[big])) big = k;
    const C ratio = std::conj(p.u[p.u.size() - 1 - big]) / p.u[big];
    const C phase = std::polar(1.0, 0.5 * std::arg(ratio));
    for (auto& v : p.u) v *= phase;
    hill::symmetrize(p);
    double norm = 0;
    for (const auto& v : p.u) norm += std::norm(v);
    for (auto& v : p.u) v /= std::sqrt(norm);
    p.reference = p.u;
    return refineHillFlip(s, beta, p, iterations);
}

std::array<double, 2> hillFlipState(const HillFlipPoint& p) {
    const int N = int(p.theta.size() / 2);
    C x = 0, v = 0;
    for (int n = -N; n <= N; ++n) {
        x += p.theta[std::size_t(n + N)];
        v += C(0, double(n)) * p.theta[std::size_t(n + N)];
    }
    return {x.real(), v.real()};
}

HillFlipPoint continueHillFlip(const HillFlipSettings& s, double from, double to, HillFlipPoint p, std::size_t steps) {
    p = refineHillFlip(s, from, p, 3);
    for (std::size_t k = 0; k < steps; ++k) {
        const double b = from + (to - from) * double(k) / double(steps), next = from + (to - from) * double(k + 1) / double(steps);
        const auto t = hillFlipTangent(s, b, p);
        HillFlipPoint guess = p;
        for (std::size_t i = 0; i < p.theta.size(); ++i) guess.theta[i] += (next - b) * t.theta[i];
        for (std::size_t i = 0; i < p.u.size(); ++i) guess.u[i] += (next - b) * t.u[i];
        guess.amplitude += (next - b) * t.amplitude;
        p = refineHillFlip(s, next, guess, 4);
    }
    return p;
}

}  // namespace dynsyslab::core
