// The critical point of the forward chart's one-dimensional part, enclosed by the chain rule (core/ForwardChart.hpp;
// docs/architecture/FORWARD_CHART_CERTIFICATE.md). Derivatives of a model's remainder are bounded by Cauchy's estimate on the
// polydisc; the polynomial parts are evaluated in complex interval arithmetic (numerics/ComplexInterval.hpp). The enclosures
// are those of core/ComplexPeriodMap.hpp (Lohner 1987; Makino & Berz 2003).
#include <dynsyslab/core/ForwardChart.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;
constexpr double kSafe = 1 + 1e-9;

double falling(int n, int k) { double f = 1; for (int i = 0; i < k; ++i) f *= double(n - i); return f; }
// The (d1, d2) partial derivative of the polynomial of m over the boxes w1, w2 (inside the unit disc), for every |p| <= 1:
// the p^0 part in interval arithmetic, the parts of positive p-degree by the sum of their coefficients' moduli.
CInterval partial(const CTM& m, int d1, int d2, const CInterval& w1, const CInterval& w2) {
    const int d = m.degree();
    std::vector<CInterval> p1(std::size_t(d) + 1, CInterval(1.0)), p2 = p1;
    for (int k = 1; k <= d; ++k) { p1[k] = p1[k - 1] * w1; p2[k] = p2[k - 1] * w2; }
    CInterval sum(0.0);
    double rest = 0;
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= d; ++t)
            for (int j = 0; j <= t; ++j) {
                const int i = t - j;
                if (i < d1 || j < d2) continue;
                const Complex c = m.coefficient(i, j, l);
                if (c == Complex(0)) continue;
                const double f = falling(i, d1) * falling(j, d2);
                if (l == 0) sum += CInterval(c) * CInterval(f) * p1[i - d1] * p2[j - d2];
                else rest += std::abs(c) * f * (1 + 1e-15);
            }
    return sum + numerics::disc(0, rest * kSafe);
}
double magOf(const CInterval& z) { return z.magUpper(); }
Interval realPart(const CInterval& z) { return z.re; }
CInterval box(const Interval& z) { return CInterval(z, Interval(0)); }
}  // namespace

RefinedCritical refineCriticalPoint(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude, const ForwardChartFrame& frame,
                                    const LinePiece& piece, double center, double radius, double gammaRadius,
                                    double gammaPerp, const ComplexPeriodMapOptions& gammaOptions) {
    if (!piece.hasF2) throw std::invalid_argument("forward chart: the critical piece needs F2");
    const CTM& f2 = piece.f2;
    // 1. numerical critical point of the F2 model (p = 0)
    double z = 0;
    for (int it = 0; it < 60; ++it) {
        const double d1 = partial(f2, 0, 1, CInterval(0.0), CInterval(z)).mid().real();
        const double d2 = partial(f2, 0, 2, CInterval(0.0), CInterval(z)).mid().real();
        z -= d1 / d2;
    }
    if (!(std::abs(z) < 0.5)) throw std::runtime_error("forward chart: the critical point is not in the central part of the piece");
    // 2. P^N on a thin polydisc q_c + M (z1, z2) about F(p(s*)): the first axis along the tangent of F o p (radius gammaRadius),
    // the second across it (radius gammaPerp, enough to hold F(p(s)) for every slice and every s near s*)
    PolydiscChart gamma;
    double t0 = 0, t1 = 0;
    for (int i = 0; i < 2; ++i) gamma.center[i] = partial(piece.state[i], 0, 0, CInterval(0.0), CInterval(z)).mid().real();
    t0 = partial(piece.state[0], 0, 1, CInterval(0.0), CInterval(z)).mid().real();
    t1 = partial(piece.state[1], 0, 1, CInterval(0.0), CInterval(z)).mid().real();
    const double tn = std::hypot(t0, t1);
    t0 /= tn; t1 /= tn;
    gamma.matrix = {gammaRadius * t0, -gammaPerp * t1, gammaRadius * t1, gammaPerp * t0};
    const auto start = chartModels(gamma, gammaOptions.degree, gammaOptions.paramDegree);
    const auto image = encloseComplexPeriodMap(osc, amplitude, start[0], start[1], gammaOptions);
    PolydiscChart out;
    out.center = {frame.origin[0], frame.origin[1]};
    out.matrix = {frame.u[0], frame.e[0], frame.u[1], frame.e[1]};
    const CTM a = toChart(out, image.x, image.v)[0];   // A = pi o F on the polydisc
    const numerics::CMat2 Mi = numerics::inverseEnclosure(gamma.matrix);
    const auto toW = [&](const std::array<CInterval, 2>& q) {   // state -> polydisc coordinates
        const CInterval d0 = q[0] - CInterval(gamma.center[0].real()), d1 = q[1] - CInterval(gamma.center[1].real());
        return std::array<CInterval, 2>{Mi[0] * d0 + Mi[1] * d1, Mi[2] * d0 + Mi[3] * d1};
    };
    RefinedCritical r;
    // tangent d/ds F(p(s)) and gradient of A at a real point z of the piece
    const auto G = [&](double zz, double& gradErr, double& tanErr) {
        const double far = std::abs(zz);
        std::array<CInterval, 2> T, Q;
        for (int i = 0; i < 2; ++i) {
            const double eps = piece.state[i].error;
            T[i] = (partial(piece.state[i], 0, 1, CInterval(0.0), CInterval(zz)) + numerics::disc(0, eps / (1 - far) * kSafe)) *
                   CInterval(Interval(1) / Interval(radius));
            Q[i] = partial(piece.state[i], 0, 0, CInterval(0.0), CInterval(zz)) + numerics::disc(0, eps);
            tanErr = std::max(tanErr, eps / (1 - far) / radius);
        }
        const auto W = toW(Q);
        const auto MT = toW({T[0] + CInterval(gamma.center[0].real()), T[1] + CInterval(gamma.center[1].real())});   // M^{-1} T
        const double w1 = magOf(W[0]), w2 = magOf(W[1]);
        if (!(w1 < 0.5 && w2 < 0.5)) throw std::runtime_error("forward chart: F(p(s)) leaves the gradient polydisc");
        // Cauchy in each variable separately (the other fixed): |d_k E| <= err / (1 - |w_k|)
        const double c1 = a.error / (1 - w1) * kSafe, c2 = a.error / (1 - w2) * kSafe;
        gradErr = std::max(gradErr, c1 / gammaRadius);
        const CInterval g1 = partial(a, 1, 0, W[0], W[1]) + numerics::disc(0, c1);
        const CInterval g2 = partial(a, 0, 1, W[0], W[1]) + numerics::disc(0, c2);
        return realPart(g1 * MT[0] + g2 * MT[1]);
    };
    // second derivative of F2 (in z) on an interval, from the F2 model (Cauchy for the remainder)
    const auto secondNonzero = [&](const Interval& Z) {
        const double far = std::max(std::abs(Z.lo), std::abs(Z.hi));
        const CInterval d2 = partial(f2, 0, 2, CInterval(0.0), box(Z)) + numerics::disc(0, 2 * f2.error / ((1 - far) * (1 - far)) * kSafe);
        return d2.re.lo > 0 || d2.re.hi < 0;
    };
    for (double delta = 1e-8; delta < 0.05; delta *= 1.4) {
        const Interval Z(numerics::roundDown(z - delta), numerics::roundUp(z + delta));
        double ge = 0, te = 0;
        const Interval gl = G(Z.lo, ge, te), gh = G(Z.hi, ge, te);
        const bool change = (gl.lo > 0 && gh.hi < 0) || (gl.hi < 0 && gh.lo > 0);
        if (!change || !secondNonzero(Z)) continue;
        r.gradientError = ge; r.tangentError = te;
        r.s = Interval(numerics::roundDown(center + radius * Z.lo), numerics::roundUp(center + radius * Z.hi));
        // c = X(s*) over the interval; v = A(F(p(s*))) from the gradient polydisc
        const Complex mid(0.5 * (Z.lo + Z.hi), 0);
        const double rad = 0.5 * (Z.hi - Z.lo) * (1 + 1e-9) + 1e-300;
        const CTM xs = restrictModel(piece.x, 0, 0, mid, rad);
        const double xr = (xs.nonConstantNorm() + xs.error) * kSafe;
        r.c = Interval(numerics::roundDown(xs.coefficients()[0].real() - xr), numerics::roundUp(xs.coefficients()[0].real() + xr));
        std::array<CInterval, 2> Q;
        for (int i = 0; i < 2; ++i) Q[i] = partial(piece.state[i], 0, 0, CInterval(0.0), box(Z)) + numerics::disc(0, piece.state[i].error);
        const auto W = toW(Q);
        const double wmax = std::max(magOf(W[0]), magOf(W[1]));
        if (!(wmax < 1)) throw std::runtime_error("forward chart: F(p(s*)) leaves the gradient polydisc");
        const Interval av = realPart(partial(a, 0, 0, W[0], W[1]) + numerics::disc(0, a.error));
        r.v = (av - Interval(frame.piC)) / Interval(frame.lambda);
        return r;
    }
    throw std::runtime_error("forward chart: the critical point could not be isolated by the chain rule");
}

}  // namespace dynsyslab::core
