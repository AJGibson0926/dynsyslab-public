// The critical point and critical value of the forward chart's 1-D part as Taylor models in the amplitude parameter
// (core/FamilyCertificate.hpp; docs/architecture/FAMILY_CERTIFICATE.md). The derivative of F2 along the line comes from the
// chain rule as in ForwardChartCritical.cpp; its zero is enclosed for every complex parameter of the disc by a Newton-Kantorovich
// (Krawczyk) contraction (Krawczyk 1969, Computing 4:187; Moore, Kearfott & Cloud, Introduction to Interval Analysis, SIAM
// 2009, ch. 8). Derivatives of model remainders use Cauchy's estimate (Ahlfors 1979); the enclosures are the Taylor models
// of core/ComplexPeriodMap.hpp (Makino & Berz 2003; Lohner 1987).
#include <dynsyslab/core/FamilyCertificate.hpp>

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;
constexpr double kSafe = 1 + 1e-9;
constexpr double kPi = 3.14159265358979323846;

// The z1-derivative of a model's polynomial (the remainder is the caller's, by Cauchy).
CTM derivativeZ1(const CTM& m) {
    CTM out(m.degree(), m.paramDegree());
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 1; t <= m.degree(); ++t)
            for (int i = 1; i <= t; ++i) out.coefficient(i - 1, t - i, l) = m.coefficient(i, t - i, l) * double(i);
    out.error = 1.2e-16 * out.l1Norm();
    return out;
}
CInterval cinterval(const Interval& x) { return CInterval(x, Interval(0)); }
}  // namespace

FamilyCritical familyCriticalPoint(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude, const ForwardChartFrame& frame,
                                   const LinePiece& piece, double workRadius, double theta, double gammaRadius, double gammaPerp,
                                   const ComplexPeriodMapOptions& gammaOptions) {
    if (!piece.hasF2) throw std::invalid_argument("family critical point: the piece needs F2");
    if (!(theta > 0 && theta < 1)) throw std::invalid_argument("family critical point: theta in (0, 1)");
    const auto clock = std::chrono::steady_clock::now();
    const int d = piece.x.degree(), dp = piece.x.paramDegree();
    FamilyCritical r;
    // 1. numerical critical point of the F2 model at p = 0
    const CTM f1 = derivativeZ2(piece.f2), f11 = derivativeZ2(f1);
    double z = 0;
    for (int it = 0; it < 60; ++it) z -= f1.evaluate(0, z, 0).mid().real() / f11.evaluate(0, z, 0).mid().real();
    const double edge = 1 - (std::abs(z) + workRadius);
    if (!(edge > 0)) throw std::runtime_error("family critical point: the working disc leaves the piece");
    r.z0 = z; r.workRadius = workRadius;
    // 2. the state and its zeta-derivative on the working disc |z2 - z| <= workRadius (zeta its coordinate)
    const auto R = [&](const CTM& m) { return restrictModel(m, 0, 0, z, workRadius); };
    std::array<CTM, 2> S, T;
    for (int i = 0; i < 2; ++i) {
        S[i] = R(piece.state[i]);
        T[i] = R(derivativeZ2(piece.state[i]));
        T[i].error = (T[i].error + piece.state[i].error / edge) * kSafe;   // Cauchy on the piece
        T[i] = cinterval(Interval(workRadius)) * T[i];                     // per unit zeta
    }
    // 3. P^N on a thin polydisc about F(p(s*)) at p = 0, with the amplitude kept: A = pi o F there
    PolydiscChart gamma;
    double t0 = T[0].coefficients()[0].real(), t1 = T[1].coefficients()[0].real();
    for (int i = 0; i < 2; ++i) gamma.center[i] = S[i].coefficients()[0].real();
    const double tn = std::hypot(t0, t1);
    t0 /= tn; t1 /= tn;
    gamma.matrix = {gammaRadius * t0, -gammaPerp * t1, gammaRadius * t1, gammaPerp * t0};
    ComplexPeriodMapOptions go = gammaOptions;
    go.paramDegree = dp;
    const auto start = chartModels(gamma, go.degree, dp);
    const auto image = encloseComplexPeriodMap(osc, amplitude, start[0], start[1], go);
    PolydiscChart out;
    out.center = {frame.origin[0], frame.origin[1]};
    out.matrix = {frame.u[0], frame.e[0], frame.u[1], frame.e[1]};
    const CTM a = reshapeModel(toChart(out, image.x, image.v)[0], d, dp);   // A on the polydisc (w1, w2, p)
    const numerics::CMat2 Mi = numerics::inverseEnclosure(gamma.matrix);
    std::array<CTM, 2> W, MT;
    for (int i = 0; i < 2; ++i) {
        W[i] = Mi[2 * i] * (S[0] + CInterval(-gamma.center[0].real())) + Mi[2 * i + 1] * (S[1] + CInterval(-gamma.center[1].real()));
        MT[i] = Mi[2 * i] * T[0] + Mi[2 * i + 1] * T[1];
    }
    const double w1 = W[0].supBound(), w2 = W[1].supBound();
    if (!(w1 < 0.9 && w2 < 0.9))
        throw std::runtime_error("family critical point: the line leaves the gradient polydisc (" + std::to_string(w1) + ", " + std::to_string(w2) + ")");
    CTM g1 = compose(derivativeZ1(a), W[0], W[1]), g2 = compose(derivativeZ2(a), W[0], W[1]);
    g1.error = (g1.error + a.error / (1 - w1)) * kSafe;   // Cauchy in w1 (w2, p fixed)
    g2.error = (g2.error + a.error / (1 - w2)) * kSafe;
    r.gradientError = std::max(a.error / (1 - w1), a.error / (1 - w2));
    const CTM G = g1 * MT[0] + g2 * MT[1];                 // d/dzeta A(F(p(s))) on the working disc, all |p| <= 1
    r.derivativeModelError = G.error;
    r.tangentError = std::max(T[0].error, T[1].error);
    const CTM Aline = compose(a, W[0], W[1]);
    // 4. zeta_n(p): Newton at points of |p| = 1, then the Fourier coefficients up to p^dp (real by symmetry)
    const CTM Gz = derivativeZ2(G);
    constexpr int K = 16;
    std::vector<Complex> zs(K);
    for (int k = 0; k < K; ++k) {
        const Complex p = std::polar(1.0, 2 * kPi * k / K);
        Complex zeta = 0;
        for (int it = 0; it < 40; ++it) {
            zeta -= G.evaluate(0, zeta, p).mid() / Gz.evaluate(0, zeta, p).mid();
            if (!(std::abs(zeta) < 0.95)) throw std::runtime_error("family critical point: the zero leaves the working disc at |p| = 1");
        }
        zs[k] = zeta;
    }
    r.zeta = CTM(d, dp);
    for (int l = 0; l <= dp; ++l) {
        Complex s = 0;
        for (int k = 0; k < K; ++k) s += zs[k] * std::polar(1.0, -2 * kPi * k * l / K);
        r.zeta.coefficient(0, 0, l) = Complex((s / double(K)).real(), 0);
    }
    // 5. the contraction
    const CTM zero = CTM::constant(d, dp, Complex(0));
    const CTM Gn = compose(G, zero, r.zeta);
    r.residual = Gn.supBound();
    CTM Gzt = restrictModel(Gz, 0, 0, 0, theta);
    Gzt.error = (Gzt.error + G.error / (1 - theta)) * kSafe;
    const Complex dval = Gz.evaluate(0, r.zeta.coefficients()[0], 0).mid();
    r.derivative = std::abs(dval);
    r.contraction = (Gzt + CInterval(-dval)).supBound() / r.derivative * kSafe;
    if (!(r.contraction < 1)) throw std::runtime_error("family critical point: no contraction (b = " + std::to_string(r.contraction) + ")");
    r.epsilon = r.residual / (r.derivative * (1 - r.contraction)) * kSafe;
    if (!(r.zeta.supBound() + r.epsilon <= theta)) throw std::runtime_error("family critical point: the zero is not inside |zeta| <= theta");
    // 6. c(p) = X(s*(p)) and v(p) = (A(F(p(s*))) - piC) / lambda
    const CTM XR = R(piece.x);
    CTM Xz = restrictModel(derivativeZ2(XR), 0, 0, 0, theta);
    Xz.error = (Xz.error + XR.error / (1 - theta)) * kSafe;
    r.c = compose(XR, zero, r.zeta);
    r.c.error = (r.c.error + Xz.supBound() * r.epsilon) * kSafe;
    CTM An = compose(Aline, zero, r.zeta);
    An.error = (An.error + Gzt.supBound() * r.epsilon * r.epsilon) * kSafe;
    r.v = cinterval(Interval(1) / Interval(frame.lambda)) * (An + CInterval(-frame.piC));
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count();
    return r;
}

}  // namespace dynsyslab::core
