// Validated complex period map of the driven oscillator (ComplexPeriodMap.hpp).
#include <dynsyslab/core/ComplexPeriodMap.hpp>

#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::CMat2;
using numerics::CVec2;
using numerics::Interval;
using numerics::PointCMat2;
using Complex = std::complex<double>;

constexpr double kSafe = 1 + 1e-9;   // as in ComplexTaylorModel.cpp: sums of nonnegative doubles made upper bounds

// ---- complex box arithmetic for the a priori enclosure, the remainder and the Jacobian (pointwise, cheap) ----

CInterval cube(const CInterval& x) { return x * x * x; }
CInterval restoring(const DrivenSineOscillator& o, const CInterval& x) {
    CInterval f = Interval(o.a) * numerics::sin(x) - CInterval(o.bias);
    if (o.linear != 0) f += Interval(o.linear) * x;
    if (o.cubic != 0) f += Interval(o.cubic) * cube(x);
    return f;
}
CInterval stiffness(const DrivenSineOscillator& o, const CInterval& x) {
    CInterval f = Interval(o.a) * numerics::cos(x) + CInterval(o.linear);
    if (o.cubic != 0) f += Interval(3 * o.cubic) * (x * x);
    return f;
}

struct BoxJet { std::vector<CInterval> x, v, dx[2], dv[2]; };

// Taylor coefficients 0..n in s of the solution at time t + s (t an interval: valid for every time in it) through (x0, v0), and
// of the variational columns started from phi when given; the amplitude is any value in the box amp. The recurrences are those
// of ValidatedOscillator.cpp in complex interval arithmetic.
BoxJet boxJet(const DrivenSineOscillator& o, const CInterval& amp, const CInterval& x0, const CInterval& v0, const CMat2* phi,
              Interval t, std::size_t n) {
    BoxJet j;
    const CInterval zero(0.0);
    j.x.assign(n + 1, zero); j.v = j.x;
    std::vector<CInterval> s(n + 1, zero), c(n + 1, zero), x2(n + 1, zero), x3(n + 1, zero), slope(n + 1, zero);
    const bool polynomial = o.linear != 0 || o.cubic != 0 || o.bias != 0;
    j.x[0] = x0; j.v[0] = v0;
    const int columns = phi ? 2 : 0;
    for (int m = 0; m < columns; ++m) {
        j.dx[m].assign(n + 1, zero); j.dv[m] = j.dx[m];
        j.dx[m][0] = (*phi)[0 * 2 + m];
        j.dv[m][0] = (*phi)[1 * 2 + m];
    }
    const Interval theta = Interval(o.omega) * t + Interval(o.phase);
    const Interval cf = numerics::cos(theta), sf = numerics::sin(theta);
    Interval scale = Interval(o.kappa);   // kappa omega^k / k!
    for (std::size_t k = 0; k < n; ++k) {
        if (k == 0) { s[0] = numerics::sin(x0); c[0] = numerics::cos(x0); }
        else {
            CInterval ss = zero, cc = zero;
            for (std::size_t i = 1; i <= k; ++i) {
                const CInterval ix = Interval(double(i)) * j.x[i];
                ss += ix * c[k - i];
                cc += ix * s[k - i];
            }
            const Interval inv = Interval(1) / Interval(double(k));
            s[k] = inv * ss;
            c[k] = -(inv * cc);
        }
        CInterval force = Interval(o.a) * s[k];
        slope[k] = Interval(o.a) * c[k];
        if (polynomial) {
            for (std::size_t i = 0; i <= k; ++i) x2[k] += j.x[i] * j.x[k - i];
            for (std::size_t i = 0; i <= k; ++i) x3[k] += x2[i] * j.x[k - i];
            force += Interval(o.linear) * j.x[k] + Interval(o.cubic) * x3[k] - CInterval(k == 0 ? o.bias : 0.0);
            slope[k] += CInterval(k == 0 ? o.linear : 0.0) + Interval(3 * o.cubic) * x2[k];
        }
        const Interval phase = k % 4 == 0 ? cf : k % 4 == 1 ? -sf : k % 4 == 2 ? -cf : sf;
        const CInterval forcing = (scale * phase) * amp;
        const Interval inv = Interval(1) / Interval(double(k + 1));
        j.x[k + 1] = inv * j.v[k];
        j.v[k + 1] = inv * (-(o.beta * j.v[k]) - force + forcing);
        for (int m = 0; m < columns; ++m) {
            CInterval conv = zero;
            for (std::size_t i = 0; i <= k; ++i) conv += slope[i] * j.dx[m][k - i];
            j.dx[m][k + 1] = inv * j.dv[m][k];
            j.dv[m][k + 1] = inv * (-(o.beta * j.dv[m][k]) - conv);
        }
        scale = scale * Interval(o.omega) / Interval(double(k + 1));
    }
    return j;
}

CInterval horner(const std::vector<CInterval>& coef, std::size_t n, Interval h) {
    CInterval acc = coef[n];
    for (std::size_t k = n; k-- > 0;) acc = h * acc + coef[k];
    return acc;
}

struct BoxStep { CVec2 remainder; CMat2 jacobian; };

// For every initial state in the box X and amplitude in amp: the Lagrange remainder of the order-K series over [t0, t0 + h]
// and an enclosure of the Jacobian of the step map.
BoxStep boxStep(const DrivenSineOscillator& o, const CInterval& amp, Interval t0, Interval h, const CVec2& X, std::size_t K) {
    const Interval H(0, h.hi), T = t0 + H;
    const CInterval force = (Interval(o.kappa) * numerics::cos(Interval(o.omega) * T + Interval(o.phase))) * amp;
    auto field = [&](const CVec2& b) { return CVec2{b[1], -(o.beta * b[1]) - restoring(o, b[0]) + force}; };
    auto inside = [](const CVec2& a, const CVec2& b) { return numerics::interiorSubset(a[0], b[0]) && numerics::interiorSubset(a[1], b[1]); };
    // A priori enclosure (Picard-Lindeloef on the real 4-dimensional system).
    CVec2 f = field(X), B{X[0] + H * f[0], X[1] + H * f[1]};
    B = {numerics::inflate(B[0], 0.5, 1e-13), numerics::inflate(B[1], 0.5, 1e-13)};
    bool ok = false;
    auto finite = [](const CInterval& z) { return std::isfinite(numerics::radius(z)) && numerics::radius(z) < 30; };   // cosh(30) ~ 5e12: no overflow
    for (int it = 0; it < 40 && !ok && finite(B[0]) && finite(B[1]); ++it) {
        f = field(B);
        const CVec2 next{X[0] + H * f[0], X[1] + H * f[1]};
        if (inside(next, B)) { B = next; ok = true; }
        else B = {numerics::inflate(next[0], 0.2, 1e-13), numerics::inflate(next[1], 0.2, 1e-13)};
    }
    if (!ok) throw std::runtime_error("complex period map: no a priori enclosure; use more steps per period or a smaller polydisc");
    // A priori enclosure of the variational matrix, Phi' = J(B) Phi, Phi(0) = I.
    const CMat2 J{CInterval(0.0), CInterval(1.0), -stiffness(o, B[0]), CInterval(-o.beta)};
    const CMat2 I{CInterval(1.0), CInterval(0.0), CInterval(0.0), CInterval(1.0)};
    auto picard = [&](const CMat2& P) { const CMat2 jp = numerics::multiply(J, P); CMat2 out; for (int i = 0; i < 4; ++i) out[i] = I[i] + H * jp[i]; return out; };
    CMat2 P = picard(I);
    for (auto& e : P) e = numerics::inflate(e, 0.5, 1e-13);
    ok = false;
    for (int it = 0; it < 40 && !ok && finite(P[0]) && finite(P[1]) && finite(P[2]) && finite(P[3]); ++it) {
        const CMat2 next = picard(P);
        bool in = true;
        for (int i = 0; i < 4; ++i) in = in && numerics::interiorSubset(next[i], P[i]);
        if (in) { P = next; ok = true; }
        else for (int i = 0; i < 4; ++i) P[i] = numerics::inflate(next[i], 0.2, 1e-13);
    }
    if (!ok) throw std::runtime_error("complex period map: no a priori enclosure of the variational equation");
    const BoxJet r = boxJet(o, amp, B[0], B[1], &P, T, K + 1);
    Interval hn(1);
    for (std::size_t k = 0; k <= K; ++k) hn = hn * h;
    const BoxJet d = boxJet(o, amp, X[0], X[1], &I, t0, K);
    BoxStep out;
    out.remainder = {hn * r.x[K + 1], hn * r.v[K + 1]};
    for (int m = 0; m < 2; ++m) {
        out.jacobian[0 * 2 + m] = horner(d.dx[m], K, h) + hn * r.dx[m][K + 1];
        out.jacobian[1 * 2 + m] = horner(d.dv[m], K, h) + hn * r.dv[m][K + 1];
    }
    return out;
}

// ---- the polynomial part: the Taylor series of the step in model arithmetic ----

std::array<CTM, 2> modelStep(const DrivenSineOscillator& o, const CTM& amp, const CTM& X, const CTM& V, Interval t0, Interval h,
                             std::size_t K) {
    const int d = X.degree(), dp = X.paramDegree();
    const CTM zero(d, dp);
    std::vector<CTM> x(K + 1, zero), v(K + 1, zero), s(K, zero), c(K, zero), x2, x3;
    const bool polynomial = o.linear != 0 || o.cubic != 0 || o.bias != 0;
    if (polynomial) { x2.assign(K, zero); x3.assign(K, zero); }
    x[0] = X; v[0] = V;
    x[0].error = 0; v[0].error = 0;
    const Interval theta = Interval(o.omega) * t0 + Interval(o.phase);
    const Interval cf = numerics::cos(theta), sf = numerics::sin(theta);
    Interval scale = Interval(o.kappa);
    std::vector<CTM> ix(K + 1, zero);   // i x_i
    for (std::size_t k = 0; k < K; ++k) {
        if (k == 0) sinCos(x[0], s[0], c[0]);
        else {
            ix[k] = CInterval(Interval(double(k))) * x[k];
            CTM ss = zero, cc = zero;
            for (std::size_t i = 1; i <= k; ++i) {
                ss = ss + ix[i] * c[k - i];
                cc = cc + ix[i] * s[k - i];
            }
            const Interval inv = Interval(1) / Interval(double(k));
            s[k] = CInterval(inv) * ss;
            c[k] = CInterval(-inv) * cc;
        }
        CTM force = CInterval(Interval(o.a)) * s[k];
        if (polynomial) {
            for (std::size_t i = 0; i <= k; ++i) x2[k] = x2[k] + x[i] * x[k - i];
            for (std::size_t i = 0; i <= k; ++i) x3[k] = x3[k] + x2[i] * x[k - i];
            if (o.linear != 0) force = force + CInterval(Interval(o.linear)) * x[k];
            if (o.cubic != 0) force = force + CInterval(Interval(o.cubic)) * x3[k];
            if (k == 0 && o.bias != 0) force = force + CInterval(-o.bias);
        }
        const Interval phase = k % 4 == 0 ? cf : k % 4 == 1 ? -sf : k % 4 == 2 ? -cf : sf;
        const CTM forcing = CInterval(scale * phase) * amp;
        const Interval inv = Interval(1) / Interval(double(k + 1));
        x[k + 1] = CInterval(inv) * v[k];
        v[k + 1] = CInterval(inv) * (CInterval(-o.beta) * v[k] - force + forcing);
        scale = scale * Interval(o.omega) / Interval(double(k + 1));
    }
    CTM nx = x[K], nv = v[K];
    for (std::size_t k = K; k-- > 0;) {
        nx = CInterval(h) * nx + x[k];
        nv = CInterval(h) * nv + v[k];
    }
    return {nx, nv};
}

// ---- Lohner transport ----

PointCMat2 orthonormalBasis(const PointCMat2& m) {   // complex Gram-Schmidt on the columns; the identity if degenerate
    Complex c0[2] = {m[0], m[2]}, c1[2] = {m[1], m[3]};
    const double n0 = std::sqrt(std::norm(c0[0]) + std::norm(c0[1]));
    if (!(n0 > 0) || !std::isfinite(n0)) return {1, 0, 0, 1};
    c0[0] /= n0; c0[1] /= n0;
    const Complex dot = std::conj(c0[0]) * c1[0] + std::conj(c0[1]) * c1[1];
    c1[0] -= dot * c0[0]; c1[1] -= dot * c0[1];
    const double n1 = std::sqrt(std::norm(c1[0]) + std::norm(c1[1]));
    if (!(n1 > 0) || n1 < 1e-300) return {c0[0], -std::conj(c0[1]), c0[1], std::conj(c0[0])};
    return {c0[0], c1[0] / n1, c0[1], c1[1] / n1};
}

double pointMagnitude(Complex c) { return std::hypot(c.real(), c.imag()) * (1 + 1e-15); }

// |(C r)_i| <= sum_j |C_ij| rho_j
std::array<double, 2> lohnerBound(const PointCMat2& C, const std::array<double, 2>& rho) {
    return {(pointMagnitude(C[0]) * rho[0] + pointMagnitude(C[1]) * rho[1]) * kSafe,
            (pointMagnitude(C[2]) * rho[0] + pointMagnitude(C[3]) * rho[1]) * kSafe};
}

}  // namespace

constexpr double kMaxSpread = 20;   // range radius beyond which sin and cos of the box exceed e^20

ComplexPeriodMapResult encloseComplexPeriodMap(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude,
                                               const CTM& x0, const CTM& v0, const ComplexPeriodMapOptions& options) {
    if (!(osc.omega > 0) || options.stepsPerPeriod < 4 || options.order < 4 || options.periods < 1)
        throw std::invalid_argument("complex period map: bad settings");
    if (x0.degree() != options.degree || v0.degree() != options.degree || x0.paramDegree() != options.paramDegree ||
        v0.paramDegree() != options.paramDegree)
        throw std::invalid_argument("complex period map: the initial models must have the options' degrees");
    const auto start = std::chrono::steady_clock::now();
    const int d = options.degree, dp = options.paramDegree;
    const std::size_t K = options.order;
    const CTM amp = CTM::variable(d, dp, 2, amplitude.center, amplitude.radius);
    const CInterval ampBox = numerics::disc(amplitude.center, amplitude.radius);
    const Interval h = Interval(2) * numerics::piInterval() / Interval(osc.omega) / Interval(double(options.stepsPerPeriod));
    ComplexPeriodMapResult out;
    CTM X = x0, V = v0;
    PointCMat2 C{1, 0, 0, 1};
    std::array<double, 2> rho{x0.error, v0.error};
    X.error = 0; V.error = 0;
    for (std::size_t period = 0; period < options.periods; ++period) {
        for (std::size_t i = 0; i < options.stepsPerPeriod; ++i) {
            const Interval t0 = Interval(double(i)) * h;   // the forcing is 2 pi / omega periodic
            const std::array<double, 2> lb = lohnerBound(C, rho);
            const CVec2 range{X.range() + numerics::disc(0, lb[0]), V.range() + numerics::disc(0, lb[1])};
            // The range is an l1 bound: on a wide complex polydisc it can grow far beyond the true image, and sin of a box
            // grows like exp|Im x|; past this the bounds overflow, so stop with the place where it happened.
            const double spread = std::max(numerics::radius(range[0]), numerics::radius(range[1]));
            if (!std::isfinite(spread) || spread > kMaxSpread)
                throw std::runtime_error("complex period map: the range bound left the analytic domain (radius " +
                                         std::to_string(spread) + ") at period " + std::to_string(period + 1) + ", step " +
                                         std::to_string(i + 1));
            BoxStep box;
            std::array<CTM, 2> next;
            const char* stage = "a priori box";
            try {
                box = boxStep(osc, ampBox, t0, h, range, K);
                stage = "model step";
                next = modelStep(osc, amp, X, V, t0, h, K);
            } catch (const std::exception& e) {
                throw std::runtime_error(std::string("complex period map: ") + stage + " failed at period " +
                                         std::to_string(period + 1) + ", step " + std::to_string(i + 1) + " (range radius " +
                                         std::to_string(spread) + "): " + e.what());
            }
            const std::array<double, 2> local{(next[0].error + box.remainder[0].magUpper()) * kSafe,
                                              (next[1].error + box.remainder[1].magUpper()) * kSafe};
            out.localError += std::max(local[0], local[1]);
            // E' = M C r + L with M in the box Jacobian; E' = Q r', r' = Q^{-1} M C r + Q^{-1} L.
            const CMat2 A = numerics::multiply(box.jacobian, numerics::enclose(C));
            const PointCMat2 Q = orthonormalBasis(numerics::midpoint(A));
            const CMat2 Qi = numerics::inverseEnclosure(Q);
            const CMat2 QA = numerics::multiply(Qi, A);
            std::array<double, 2> r{};
            for (int row = 0; row < 2; ++row)
                r[row] = (QA[row * 2].magUpper() * rho[0] + QA[row * 2 + 1].magUpper() * rho[1] +
                          Qi[row * 2].magUpper() * local[0] + Qi[row * 2 + 1].magUpper() * local[1]) * kSafe;
            rho = r;
            C = Q;
            X = next[0]; V = next[1];
            X.error = 0; V.error = 0;
            if (!std::isfinite(rho[0]) || !std::isfinite(rho[1])) throw std::runtime_error("complex period map: the enclosure blew up");
        }
        const std::array<double, 2> e = lohnerBound(C, rho);
        out.errorAfterPeriod.push_back(std::max(e[0], e[1]));
        out.secondsAfterPeriod.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    const std::array<double, 2> e = lohnerBound(C, rho);
    out.x = X; out.v = V;
    out.x.error = e[0]; out.v.error = e[1];
    return out;
}

std::array<CTM, 2> chartModels(const PolydiscChart& chart, int degree, int paramDegree) {
    std::array<CTM, 2> out;
    for (int row = 0; row < 2; ++row) {
        CTM m(degree, paramDegree);
        m.coefficient(0, 0) = chart.center[row];
        m.coefficient(1, 0) = chart.matrix[row * 2];
        m.coefficient(0, 1) = chart.matrix[row * 2 + 1];
        out[row] = m;
    }
    return out;
}

std::array<CTM, 2> toChart(const PolydiscChart& chart, const CTM& x, const CTM& v) {
    const CMat2 inv = numerics::inverseEnclosure(chart.matrix);
    const CTM dx = x + CInterval(-chart.center[0]), dv = v + CInterval(-chart.center[1]);
    return {inv[0] * dx + inv[1] * dv, inv[2] * dx + inv[3] * dv};
}

}  // namespace dynsyslab::core
