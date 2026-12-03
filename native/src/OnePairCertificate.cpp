// The one-pair tracking certificate (core/OnePairCertificate.hpp; TRACKING_PREDICTION.md, statement 13).
#include <dynsyslab/core/OnePairCertificate.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using cplx = std::complex<double>;

struct Design {
    double p{}, m{}, a0{}, a1{};
    double A[4]{};        // A0 on (Re nu, Im nu), row-major
    double normP{}, cond{}, maxP{};
    double gain{}, peak{};   // G = integral of |exp(A0 s)| ds, K0 = sup |exp(A0 s)| (the L-infinity small-gain bound)
};

// |exp(A0 s)| over s >= 0, stepped with a Taylor exponential of one small step: its integral and its supremum.
void impulseNorms(Design& d) {
    const double* A = d.A;
    const double scale = std::max({std::abs(A[0]), std::abs(A[1]), std::abs(A[2]), std::abs(A[3]), 1e-9});
    const double h = 0.01 / scale;
    double E[4] = {1, 0, 0, 1}, term[4] = {1, 0, 0, 1};
    for (int k = 1; k <= 12; ++k) {   // exp(A h), A h small
        const double t0 = term[0], t1 = term[1], t2 = term[2], t3 = term[3];
        term[0] = (t0 * A[0] + t1 * A[2]) * h / k; term[1] = (t0 * A[1] + t1 * A[3]) * h / k;
        term[2] = (t2 * A[0] + t3 * A[2]) * h / k; term[3] = (t2 * A[1] + t3 * A[3]) * h / k;
        for (int i = 0; i < 4; ++i) E[i] += term[i];
    }
    const auto norm = [](const double* M) {   // largest singular value of a 2x2 matrix
        const double a = M[0] * M[0] + M[2] * M[2], b = M[0] * M[1] + M[2] * M[3], c = M[1] * M[1] + M[3] * M[3];
        return std::sqrt((a + c) / 2 + std::sqrt((a - c) * (a - c) / 4 + b * b));
    };
    double Phi[4] = {1, 0, 0, 1}, previous = 1;
    d.gain = 0; d.peak = 1;
    for (long k = 0; k < 50000000; ++k) {
        const double P0 = Phi[0], P1 = Phi[1], P2 = Phi[2], P3 = Phi[3];
        Phi[0] = P0 * E[0] + P1 * E[2]; Phi[1] = P0 * E[1] + P1 * E[3]; Phi[2] = P2 * E[0] + P3 * E[2]; Phi[3] = P2 * E[1] + P3 * E[3];
        const double now = norm(Phi);
        d.gain += 0.5 * h * (previous + now); d.peak = std::max(d.peak, now); previous = now;
        if (now < 1e-12) break;
    }
}

// One-pair KLQR at loop rate w: the closed loop s^2 + a1 s + a0 (statement 2), and the Lyapunov matrix of A0.
Design design(cplx lambda, double w) {
    Design d;
    const double s = lambda.real(), o = std::abs(lambda.imag()), L = std::abs(lambda), rho = w * w;
    if (!(o > 0)) throw std::invalid_argument("one-pair certificate: the eigenvalue must be complex");
    d.a0 = L * std::sqrt(L * L + rho);
    d.a1 = std::sqrt(rho + 2 * d.a0 + 2 * (s * s - o * o));
    d.p = d.a1 + 2 * s;
    d.m = (d.a0 - L * L + s * d.p) / o;
    const double m = lambda.imag() > 0 ? d.m : -d.m, w0 = lambda.imag();
    d.A[0] = s - d.p; d.A[1] = -w0 - m; d.A[2] = w0; d.A[3] = s;
    // A0' P + P A0 = -I, P = [[x, y], [y, z]]: three linear equations.
    const double a = d.A[0], b = d.A[1], c = d.A[2], e = d.A[3];
    const double M[3][3] = {{2 * a, 2 * c, 0}, {b, a + e, c}, {0, 2 * b, 2 * e}}, r[3] = {-1, 0, -1};
    const auto det3 = [](const double X[3][3]) {
        return X[0][0] * (X[1][1] * X[2][2] - X[1][2] * X[2][1]) - X[0][1] * (X[1][0] * X[2][2] - X[1][2] * X[2][0])
             + X[0][2] * (X[1][0] * X[2][1] - X[1][1] * X[2][0]);
    };
    const double D = det3(M);
    double sol[3];
    for (int k = 0; k < 3; ++k) {
        double X[3][3];
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) X[i][j] = j == k ? r[i] : M[i][j];
        sol[k] = det3(X) / D;
    }
    const double x = sol[0], y = sol[1], z = sol[2];
    const double mean = (x + z) / 2, spread = std::sqrt((x - z) * (x - z) / 4 + y * y);
    const double hi = mean + spread, lo = mean - spread;
    if (!(lo > 0)) throw std::invalid_argument("one-pair certificate: the design loop is not stable");
    d.normP = hi; d.maxP = hi; d.cond = hi / lo;
    impulseNorms(d);
    return d;
}

struct Probe {
    const ODESystem& plant;
    const OnePairCertificateInput& in;
    const Design& d;
    std::size_t n;
    // nu = (psi(x) - psi_d) / b_d, the error in units of the target's input direction b_d = b(x_d(t)).
    cplx nu(const std::vector<double>& x, cplx psiD, cplx bD) const { return (in.psi(x.data()) - psiD) / bD; }
    cplx gradDot(const std::function<cplx(const double*)>& f, const std::vector<double>& x, const std::vector<double>& F) const {
        cplx out = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const double h = 1e-6 * in.scale[j];
            auto up = x, down = x; up[j] += h; down[j] -= h;
            out += (f(up.data()) - f(down.data())) / (2 * h) * F[j];
        }
        return out;
    }
    cplx pm() const { return cplx(d.p, -(in.lambda.imag() > 0 ? d.m : -d.m)); }   // p - i m (m signed with the frequency)
    // At a state of the tube: |sin arg beta|, beta = b(x)/b_d (the input direction's spread across the tube), and |eta|, where
    //   nu' = A0 nu - (b_d'/b_d) nu - Delta + eta,  Delta = beta Re[(p - i m) nu / beta] - Re[(p - i m) nu],
    // so eta = (psi' - psi_d')/b_d - A0 nu + Delta is everything else (residual, feedforward error, the law's own form).
    std::pair<double, double> rates(double t, const std::vector<double>& x, cplx psiD, cplx psiDDot, cplx bD) const {
        const double u = in.law(0, t, x.data());
        std::vector<double> F(n);
        plant.rhsWithInput(t, x.data(), u, F.data());
        const cplx beta = in.inputMap(x.data()) / bD, v = nu(x, psiD, bD), z = pm() * v;
        const cplx psiDot = gradDot(in.psi, x, F);
        const cplx a0nu = in.lambda * v - z.real();
        const cplx Delta = beta * (z / beta).real() - z.real();
        return {std::abs(std::sin(std::arg(beta))), std::abs((psiDot - psiDDot) / bD - a0nu + Delta)};
    }
};

// The known turning of the target's input direction, c(t) = b_d'/b_d, belongs in the nominal loop: nu' = (A0 - c(t)) nu
// (c acting as complex multiplication) is linear and time-varying, and its transition matrix Phi(t, s) is integrated along
// the target (RK4). Returns G = sup_t int_start^t |Phi(t, s)| ds and K = sup_t |Phi(t, start)| for the small-gain bound.
std::pair<double, double> varyingGains(const Design& d, const std::function<cplx(double)>& bT, double start, double stop, double w) {
    const double span = stop - start;
    std::size_t N = std::size_t(std::ceil(span / std::min(0.02 / std::max(w, 1.0), span / 1000)));
    N = std::clamp<std::size_t>(N, 1000, 6000);
    const double hf = span / double(N), h = 1e-5;
    const auto turn = [&](double t) { const cplx b = bT(t); return (bT(t + h) - bT(t - h)) / (2 * h) / b; };
    const auto rhs = [&](double t, const double* P, double* out) {   // (A0 - M(t)) P, 2 x 2 row-major
        const cplx c = turn(t);
        const double M[4] = {d.A[0] - c.real(), d.A[1] + c.imag(), d.A[2] - c.imag(), d.A[3] - c.real()};
        for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) out[i * 2 + j] = M[i * 2] * P[j] + M[i * 2 + 1] * P[2 + j];
    };
    std::vector<double> Phi((N + 1) * 4), inverse((N + 1) * 4);
    double P[4] = {1, 0, 0, 1};
    const auto store = [&](std::size_t k) {
        std::copy(P, P + 4, &Phi[k * 4]);
        const double det = P[0] * P[3] - P[1] * P[2];
        inverse[k * 4] = P[3] / det; inverse[k * 4 + 1] = -P[1] / det; inverse[k * 4 + 2] = -P[2] / det; inverse[k * 4 + 3] = P[0] / det;
    };
    store(0);
    for (std::size_t k = 0; k < N; ++k) {
        const double t = start + hf * double(k);
        double k1[4], k2[4], k3[4], k4[4], tmp[4];
        rhs(t, P, k1);
        for (int i = 0; i < 4; ++i) tmp[i] = P[i] + 0.5 * hf * k1[i];
        rhs(t + 0.5 * hf, tmp, k2);
        for (int i = 0; i < 4; ++i) tmp[i] = P[i] + 0.5 * hf * k2[i];
        rhs(t + 0.5 * hf, tmp, k3);
        for (int i = 0; i < 4; ++i) tmp[i] = P[i] + hf * k3[i];
        rhs(t + hf, tmp, k4);
        for (int i = 0; i < 4; ++i) P[i] += hf / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        store(k + 1);
    }
    const auto norm = [](const double* M) {
        const double a = M[0] * M[0] + M[2] * M[2], b = M[0] * M[1] + M[2] * M[3], c = M[1] * M[1] + M[3] * M[3];
        return std::sqrt((a + c) / 2 + std::sqrt((a - c) * (a - c) / 4 + b * b));
    };
    double G = 0, K = 1;
    for (std::size_t k = 0; k <= N; ++k) {   // Phi(t_k, t_j) = Phi_k Phi_j^-1
        const double* A = &Phi[k * 4];
        K = std::max(K, norm(A));
        double integral = 0, previous = 0;
        for (std::size_t j = 0; j <= k; ++j) {
            const double* B = &inverse[j * 4];
            const double M[4] = {A[0] * B[0] + A[1] * B[2], A[0] * B[1] + A[1] * B[3], A[2] * B[0] + A[3] * B[2], A[2] * B[1] + A[3] * B[3]};
            const double now = norm(M);
            if (j) integral += 0.5 * hf * (previous + now);
            previous = now;
        }
        G = std::max(G, integral);
    }
    return {G, K};
}

bool inside(const OnePairCertificateInput& in, const std::vector<double>& x) {
    for (std::size_t j = 0; j < x.size(); ++j)
        if ((j < in.lower.size() && x[j] < in.lower[j]) || (j < in.upper.size() && x[j] > in.upper[j]) || !std::isfinite(x[j])) return false;
    return true;
}

}  // namespace

OnePairCertificate certifyOnePair(const ODESystem& plant, const OnePairCertificateInput& in) {
    const std::size_t n = plant.descriptor().stateDimension;
    if (n != 2) throw std::invalid_argument("one-pair certificate: two states only");
    if (in.scale.size() != n || in.initialState.size() != n) throw std::invalid_argument("one-pair certificate: scale and initial state per state");
    const auto d = design(in.lambda, in.loopRate);
    const Probe probe{plant, in, d, n};
    OnePairCertificate out;
    out.design = {d.p, d.m, d.a0, d.a1};
    out.gamma = 1 / (2 * d.normP);
    out.gain = d.gain;
    std::vector<double> times;
    for (double t = in.start; t <= in.stop + 1e-9 * std::max(1.0, std::abs(in.stop)); t += in.step) times.push_back(t);
    const auto psiTarget = [&](double t) { return in.psi(in.target(t).data()); };
    const auto bTarget = [&](double t) { return in.inputMap(in.target(t).data()); };
    out.nuStart = std::abs(probe.nu(in.initialState, psiTarget(in.start), bTarget(in.start)));
    const double sq = std::sqrt(d.cond);
    // The smallest radius worth testing: nu one thousandth of a scale unit from the target.
    auto nudge = in.target(in.start); nudge[0] += 1e-3 * in.scale[0];
    double r = std::max(1.0001 * sq * out.nuStart, std::abs(probe.nu(nudge, psiTarget(in.start), bTarget(in.start))));
    // Distance along the ray (cos a, sin a) * scale at which |nu| reaches `radius`, bracketed from `guess` (the distance found
    // at another radius, scaled; nu is close to linear near the target), then bisected; -1 when the tube leaves the domain.
    const auto reach = [&](const std::vector<double>& xd, cplx psiD, cplx bD, double angle, double radius, double guess) {
        const double dir[2] = {std::cos(angle) * in.scale[0], std::sin(angle) * in.scale[1]};
        const auto at = [&](double s) { return std::vector<double>{xd[0] + s * dir[0], xd[1] + s * dir[1]}; };
        const auto size = [&](double s) { const auto x = at(s); return inside(in, x) ? std::abs(probe.nu(x, psiD, bD)) : INFINITY; };
        double hi = guess > 0 ? guess : 1e-4, lo;
        if (size(hi) < radius) {
            lo = hi;
            // Double until the radius or the domain edge (size infinite) is passed; the bisection finds which comes first.
            for (int k = 0;; ++k) { hi *= 2; if (size(hi) >= radius) break; lo = hi; if (k == 60) return -1.0; }
        } else {
            if (!std::isfinite(size(hi))) { lo = 0; } else lo = hi / 2;
            for (int k = 0; lo > 0 && size(lo) >= radius; ++k) { hi = lo; lo /= 2; if (k == 60) return -1.0; }
        }
        for (int k = 0; k < 30; ++k) { const double mid = 0.5 * (lo + hi); (size(mid) < radius ? lo : hi) = mid; }
        return std::isfinite(size(hi)) ? hi : -1.0;
    };
    const auto [varyingG, varyingK] = varyingGains(d, bTarget, in.start, in.stop, in.loopRate);
    out.varyingGain = varyingG;
    std::vector<double> memo(times.size() * in.rays, 0.0);
    double memoRadius = r;
    for (int iteration = 0; iteration < 40; ++iteration) {
        double delta = 0, eta = 0, deltaSpread = 0;
        std::vector<double> turning, forcing;
        bool failed = false;
        std::string why;
        for (std::size_t i = 0; i < times.size() && !failed; ++i) {
            const double t = times[i];
            const auto xd = in.target(t);
            const cplx psiD = in.psi(xd.data());
            const double h = 1e-4;
            const cplx psiDDot = (psiTarget(t + h) - psiTarget(t - h)) / (2 * h);
            const cplx bD = bTarget(t), bDDot = (bTarget(t + h) - bTarget(t - h)) / (2 * h);
            auto [s0, e0] = probe.rates(t, xd, psiD, psiDDot, bD);
            double spread = s0, te = e0;
            for (std::size_t k = 0; k < in.rays; ++k) {
                const double angle = 2 * 3.14159265358979323846 * double(k) / double(in.rays);
                auto& guess = memo[i * in.rays + k];
                const double s = reach(xd, psiD, bD, angle, r, guess * r / memoRadius);
                if (s < 0) {
                    failed = true;
                    why = "leaves the trusted domain at t = " + std::to_string(t) + " (ray " + std::to_string(k) + ")";
                    break;
                }
                guess = s;
                double previous = 0;
                for (const double f : {0.25, 0.5, 0.75, 1.0}) {   // |nu| must grow along the ray: the tube is star-shaped
                    const std::vector<double> x{xd[0] + f * s * std::cos(angle) * in.scale[0], xd[1] + f * s * std::sin(angle) * in.scale[1]};
                    const double v = std::abs(probe.nu(x, psiD, bD));
                    if (v < previous * (1 - 1e-6)) {
                        failed = true;
                        why = "is not star-shaped about the target at t = " + std::to_string(t) + " (|nu| falls along ray " + std::to_string(k) + ")";
                        break;
                    }
                    previous = v;
                    const auto [s1, te1] = probe.rates(t, x, psiD, psiDDot, bD);
                    spread = std::max(spread, s1); te = std::max(te, te1);
                }
                if (failed) break;
            }
            if (failed) break;
            // The turning rate: the target's input direction turning along it, plus its spread across the tube times |p - i m|.
            const double tb = std::abs(bDDot / bD) + std::abs(probe.pm()) * spread;
            turning.push_back(tb); forcing.push_back(te);
            delta = std::max(delta, tb); eta = std::max(eta, te);
            deltaSpread = std::max(deltaSpread, std::abs(probe.pm()) * spread);
        }
        memoRadius = r;
        if (failed) { out.reason = "the tube |nu| <= " + std::to_string(r) + " " + why; out.radius = r; return out; }
        out.delta = delta; out.etaMax = eta; out.radius = r; out.time = times; out.turning = turning; out.forcing = forcing;
        // Two rigorous bounds on |nu| for all time; the smaller valid one is used.
        //   Lyapunov (V = nu' P nu): needs delta < gamma = 1/(2|P|); ends below 2 sqrt(cond P) nu*, nu* = 2|P| eta/(1 - 2|P| delta).
        //   L-infinity small gain: nu = exp(A0 t) nu0 + int exp(A0 (t-s)) w, |w| <= delta |nu| + eta, so
        //   |nu| <= (K0 |nu0| + G eta) / (1 - G delta) when G delta < 1 (Desoer & Vidyasagar 1975, Feedback Systems, ch. 3).
        //   Time-varying small gain: the target's own turning in the nominal loop (varyingGains); only the spread across the
        //   tube is a perturbation: |nu| <= (K |nu0| + G eta)/(1 - G deltaSpread) when G deltaSpread < 1.
        const bool lyapunov = delta < out.gamma, smallGain = d.gain * delta < 1, varying = varyingG * deltaSpread < 1;
        out.spread = deltaSpread;
        if (!lyapunov && !smallGain && !varying) {
            out.reason = "the input direction turns too fast: sup |b'/b| = " + std::to_string(delta) + " >= gamma = " + std::to_string(out.gamma)
                       + " and >= 1/G = " + std::to_string(1 / d.gain);
            return out;
        }
        double bound = INFINITY;
        if (lyapunov) {
            bound = std::max(2 * sq * 2 * d.normP * eta / (1 - 2 * d.normP * delta), 1.0001 * sq * out.nuStart);
            out.decayRate = (1 - 2 * d.normP * delta) / (2 * d.maxP);
        }
        if (smallGain) bound = std::min(bound, 1.0001 * (d.peak * out.nuStart + d.gain * eta) / (1 - d.gain * delta));
        if (varying) bound = std::min(bound, 1.0001 * (varyingK * out.nuStart + varyingG * eta) / (1 - varyingG * deltaSpread));
        out.nuUltimate = bound;
        const double need = bound;
        if (need <= r) { out.certified = true; break; }
        r = std::max(2 * r, 1.3 * need);
        if (iteration == 39) out.reason = "the radius did not settle";
    }
    if (!out.certified) return out;
    // The tube's reach in each state at the ultimate radius: where the error ends up.
    out.halfWidth.assign(times.size() * n, 0.0);
    for (std::size_t i = 0; i < times.size(); ++i) {
        const auto xd = in.target(times[i]);
        const cplx psiD = in.psi(xd.data()), bD = in.inputMap(xd.data());
        for (std::size_t k = 0; k < in.rays; ++k) {
            const double angle = 2 * 3.14159265358979323846 * double(k) / double(in.rays);
            const double s = reach(xd, psiD, bD, angle, std::max(out.nuUltimate, 1e-300), memo[i * in.rays + k] * out.nuUltimate / memoRadius);
            if (s < 0) continue;
            out.halfWidth[i * n] = std::max(out.halfWidth[i * n], std::abs(s * std::cos(angle) * in.scale[0]));
            out.halfWidth[i * n + 1] = std::max(out.halfWidth[i * n + 1], std::abs(s * std::sin(angle) * in.scale[1]));
        }
    }
    return out;
}

}  // namespace dynsyslab::core
