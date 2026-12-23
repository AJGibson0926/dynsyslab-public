// Validated pieces of the forward chart (core/ForwardChart.hpp; docs/architecture/FORWARD_CHART_CERTIFICATE.md).
//
// g is the certified Feigenbaum fixed point of CertifiedRenormalization.cpp (Lanford, Bull. AMS 6:427, 1982, redone in
// double-double balls); its use on the domain D_out of Chapter Q follows the functional equation g = alpha g o g o (1/alpha).
// Models are those of core/ComplexTaylorModel.hpp (Makino & Berz, Int. J. Pure Appl. Math. 4:379, 2003); the arguments on
// the boundary use the argument principle and Cauchy's estimate for the remainder.
#include <dynsyslab/core/ForwardChart.hpp>

#include "certify/Certificates.hpp"

#include <algorithm>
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

CInterval cinterval(const Interval& x) { return CInterval(x, Interval(0)); }
// Lower and upper bounds of |z| over a complex box.
double magLower(const CInterval& z) {
    const auto low = [](const Interval& x) { return x.lo > 0 ? x.lo : (x.hi < 0 ? -x.hi : 0.0); };
    const double a = low(z.re), b = low(z.im);
    return numerics::roundDown(std::sqrt(numerics::roundDown(numerics::roundDown(a * a) + numerics::roundDown(b * b))));
}
// The range of a model as a centre and a radius: |m - centre| <= radius on the polydisc.
struct Disc { Complex centre; double radius; };
Disc discOf(const CTM& m) {
    const CInterval c0(m.coefficients()[0]);
    return {m.coefficients()[0], (m.nonConstantNorm() + m.error) * kSafe};
}
// Lower and upper bounds of |m^2 - c| over the polydisc.
std::array<double, 2> squareDistance(const CTM& w, double c) {
    const CTM z = w * w + CInterval(-c);
    const Disc d = discOf(z);
    const double m = std::abs(d.centre);
    return {(m * (1 - 1e-15) - d.radius) / kSafe, (m * (1 + 1e-15) + d.radius) * kSafe};
}
}  // namespace

namespace {
FeigenbaumG computeFeigenbaumG() {
    using namespace certify;
    const Setup s = defaultSetup(34);
    const FixedPoint fp = certifyFixedPoint(s);
    const std::size_t L = fp.phi.a.size();
    const certify::Interval c(s.k.c);
    FeigenbaumG g;
    g.c = s.k.c;
    g.rho = s.A.D.rho;
    // psi(c + w) = 1 + (c + w) phi(w): q_0 = 1 + c a_0, q_k = c a_k + a_{k-1}, q_L = a_{L-1}.
    g.q.resize(L + 1);
    for (std::size_t k = 0; k <= L; ++k) {
        certify::Interval q(0);
        if (k < L) q = q + c * fp.phi.a[k];
        if (k > 0) q = q + fp.phi.a[k - 1];
        if (k == 0) q = q + certify::Interval(1);
        g.q[k] = cinterval(q.toDouble());
    }
    g.err = numerics::roundUp((s.k.c + s.A.D.rho) * fp.phi.err * kSafe);
    const certify::Interval g1 = certify::Interval(1) + s.A.D.eval(fp.phi, certify::Interval(1) - c);
    g.alpha = (certify::Interval(1) / g1).toDouble();
    return g;
}
}  // namespace

FeigenbaumG certifiedFeigenbaumG() {
    static const FeigenbaumG g = computeFeigenbaumG();   // certified once per process
    return g;
}

CTM psiOf(const FeigenbaumG& g, const CTM& Z) {
    const int d = Z.degree(), dp = Z.paramDegree();
    const Complex zeta = Z.coefficients()[0];
    CTM V = Z;
    V.coefficients()[0] = 0;
    const CInterval w0 = CInterval(zeta) - CInterval(g.c);
    if (!(w0.magUpper() + V.supBound() < g.rho))
        throw std::domain_error("forward chart: psi argument leaves its disc (|w0| " + std::to_string(w0.magUpper()) + " + spread " +
                                std::to_string(V.supBound()) + ")");
    // Taylor shift of the coefficients to the centre w0 (repeated synthetic division, in interval arithmetic).
    std::vector<CInterval> b = g.q;
    const std::size_t n = b.size() - 1;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = n; j-- > i;) b[j] = b[j] + w0 * b[j + 1];
    CTM r = CTM::constant(d, dp, b[n]);
    for (std::size_t j = n; j-- > 0;) r = r * V + b[j];
    r.error = (r.error + g.err) * kSafe;
    return r;
}

CTM gOf(const FeigenbaumG& g, const CTM& X) {
    const Interval ia = Interval(1) / g.alpha;
    const CTM z1 = cinterval(ia * ia) * (X * X);
    const CTM u = psiOf(g, z1);
    return cinterval(g.alpha) * psiOf(g, u * u);
}

namespace {
// t = (x - c) / (v - c) and P(t) = sum p_k t^k.
CTM affinePart(const ChartNormalization& n, const CTM& x) {
    if (n.sliceRadius < 0) {
        const Interval inv = Interval(1) / (n.v - n.c);
        return cinterval(inv) * (x + cinterval(-n.c));
    }
    // c = y0 + r p: 1/(v - c) = a / (1 - a r p) with a = 1/(v - y0), = a + a^2 r p + (a remainder of size |a| e^2/(1 - e), e = |a| r)
    const int d = x.degree(), dp = x.paramDegree();
    if (dp < 1) throw std::invalid_argument("forward chart: a slice normalization needs the slice parameter");
    const Interval a = Interval(1) / (n.v - Interval(n.sliceCenter));
    const double am = std::max(std::abs(a.lo), std::abs(a.hi)), e = am * n.sliceRadius * kSafe;
    if (!(e < 0.5)) throw std::invalid_argument("forward chart: slice radius too large for the normalization");
    CTM inv = cinterval(a) * (CTM::constant(d, dp, Complex(1)) + cinterval(a * Interval(n.sliceRadius)) * CTM::variable(d, dp, 2, 0, 1));
    inv.error = (inv.error + am * e * e / (1 - e)) * kSafe;
    return inv * (x - CTM::variable(d, dp, 2, n.sliceCenter, n.sliceRadius));
}
CTM polyOf(const std::vector<double>& p, const CTM& t) {
    CTM r = CTM::constant(t.degree(), t.paramDegree(), Complex(0));
    for (std::size_t k = p.size(); k-- > 0;) r = r * t + CInterval(p[k]);
    return r;
}
}  // namespace

CTM chartCoordinate(const ChartNormalization& n, const CTM& x) {
    const CTM t = affinePart(n, x);
    if (n.p.empty()) return t;
    return t + (t * (t + CInterval(-1.0))) * polyOf(n.p, t);
}

CTM dropParameter(const CTM& m) {
    CTM out = m;
    double moved = 0;
    for (int l = 1; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= m.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                moved += std::abs(m.coefficient(t - j, j, l));
                out.coefficient(t - j, j, l) = 0;
            }
    out.error = (m.error + moved * (1 + 1e-15)) * kSafe;
    return out;
}

CTM restrictParameter(const CTM& m, double p0, double rp) {
    if (!(std::abs(p0) + rp <= 1 && rp > 0)) throw std::invalid_argument("forward chart: the parameter band must lie in the unit disc");
    const int dp = m.paramDegree();
    CTM out(m.degree(), dp);
    double rounding = 0;
    for (int t = 0; t <= m.degree(); ++t)
        for (int j = 0; j <= t; ++j)
            for (int l = 0; l <= dp; ++l) {
                // sum over l' >= l of binom(l', l) p0^(l' - l) rp^l m_{l'}, in interval arithmetic
                CInterval acc(0.0);
                for (int lp = l; lp <= dp; ++lp) {
                    double binom = 1;
                    for (int i = 0; i < l; ++i) binom = binom * double(lp - i) / double(i + 1);
                    Interval f(binom);
                    for (int i = 0; i < lp - l; ++i) f = f * Interval(p0);
                    for (int i = 0; i < l; ++i) f = f * Interval(rp);
                    acc = acc + CInterval(m.coefficient(t - j, j, lp)) * cinterval(f);
                }
                out.coefficient(t - j, j, l) = acc.mid();
                rounding += numerics::radius(acc);
            }
    out.error = (m.error + rounding) * kSafe;
    return out;
}

CTM chartDerivative(const ChartNormalization& n, const CTM& x) {
    const CTM t = affinePart(n, x);
    const Interval inv = Interval(1) / (n.v - n.c);
    CTM h1 = CTM::constant(t.degree(), t.paramDegree(), Complex(1));
    if (!n.p.empty()) {
        std::vector<double> dp;
        for (std::size_t k = 1; k < n.p.size(); ++k) dp.push_back(double(k) * n.p[k]);
        h1 = h1 + (cinterval(Interval(2)) * t + CInterval(-1.0)) * polyOf(n.p, t);
        if (!dp.empty()) h1 = h1 + (t * (t + CInterval(-1.0))) * polyOf(dp, t);
    }
    return cinterval(inv) * h1;
}

CTM restrictModel(const CTM& m, Complex c1, double r1, Complex c2, double r2) {
    const int d = m.degree(), dp = m.paramDegree();
    return compose(m, CTM::variable(d, dp, 0, c1, r1), CTM::variable(d, dp, 1, c2, r2));
}

LinePiece encloseLinePiece(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude, const ForwardChartFrame& frame,
                           Complex center, double radius, double y0, double yRadius, const ComplexPeriodMapOptions& options) {
    if (yRadius > 0 && (options.paramDegree < 1 || amplitude.radius != 0))
        throw std::invalid_argument("forward chart: a slice parameter needs param_degree 1 and a point amplitude");
    const auto clock = std::chrono::steady_clock::now();
    const double L = std::abs(frame.lambda);
    PolydiscChart in;
    for (int i = 0; i < 2; ++i) in.center[i] = Complex(frame.critical[i]) + center * L * frame.e[i] + y0 * frame.lambda * frame.u[i];
    in.matrix = {0, radius * L * frame.e[0], 0, radius * L * frame.e[1]};
    PolydiscChart out;
    out.center = {frame.origin[0], frame.origin[1]};
    out.matrix = {frame.u[0], frame.e[0], frame.u[1], frame.e[1]};
    const Interval invLambda = Interval(1) / Interval(frame.lambda);
    const auto toX = [&](const CTM& x, const CTM& v) {
        const auto local = toChart(out, x, v);
        return cinterval(invLambda) * (local[0] + CInterval(-frame.piC));
    };
    auto start = chartModels(in, options.degree, options.paramDegree);
    // the slice Y = y0 + yRadius p (p real for real slices); rounding of the centre and of these terms goes into the error
    for (int i = 0; i < 2; ++i) {
        const CInterval exact = CInterval(frame.critical[i]) + CInterval(center) * CInterval(Interval(L) * Interval(frame.e[i])) +
                                CInterval(Interval(y0) * Interval(frame.lambda) * Interval(frame.u[i]));
        const Interval m = Interval(radius) * Interval(L) * Interval(frame.e[i]);   // the exact z2 coefficient
        const double mErr = std::max(m.hi - in.matrix[i * 2 + 1].real(), in.matrix[i * 2 + 1].real() - m.lo);
        start[i].error = (numerics::radius(exact) + std::abs(exact.mid() - in.center[i]) * (1 + 1e-15) + std::max(0.0, mErr)) * kSafe;
        if (yRadius > 0) {
            const Interval t = Interval(yRadius) * Interval(frame.lambda) * Interval(frame.u[i]);
            start[i].coefficient(0, 0, 1) = t.mid();
            start[i].error = (start[i].error + numerics::roundUp(std::max(t.hi - t.mid(), t.mid() - t.lo))) * kSafe;
        }
    }
    const auto first = encloseComplexPeriodMap(osc, amplitude, start[0], start[1], options);   // F = P^N (throws on failure)
    LinePiece piece;
    piece.x = toX(first.x, first.v);
    piece.state = {first.x, first.v};
    try {
        const auto second = encloseComplexPeriodMap(osc, amplitude, first.x, first.v, options);   // F^2, continued from F
        piece.f2 = toX(second.x, second.v);
        piece.hasF2 = true;
    } catch (const std::exception& e) { piece.failure = e.what(); }
    piece.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count();
    return piece;
}

DomainPosition positionOf(const ChartNormalization& n, const CTM& x, double rhoOut, double* margin) {
    const auto b = squareDistance(chartCoordinate(n, x), 0.7);
    if (b[1] < rhoOut) { if (margin) *margin = rhoOut - b[1]; return DomainPosition::Inside; }
    if (b[0] > rhoOut) { if (margin) *margin = b[0] - rhoOut; return DomainPosition::Outside; }
    if (margin) *margin = 0;
    return DomainPosition::Boundary;
}

DefectReport defectOnCell(const FeigenbaumG& g, const ChartNormalization& n, const CTM& x, const CTM* f2, int m, double rhoOut,
                          double half, double cRho) {
    if (cRho != 0.7) throw std::invalid_argument("forward chart: D_out is centred at 0.7");
    if (!(half > 0 && half * std::sqrt(2.0) < 1)) throw std::invalid_argument("forward chart: the cell must lie inside the piece");
    DefectReport r;
    const double rad = half * std::sqrt(2.0) / m * (1 + 1e-9);  // circumradius of each sub-square
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            const Complex zc(-half + (2 * i + 1) * half / m, -half + (2 * j + 1) * half / m);
            const CTM xs = restrictModel(x, 0, 0, zc, rad);
            const DomainPosition pos = positionOf(n, xs, rhoOut);
            if (pos == DomainPosition::Inside) {
                ++r.inside;
                if (!f2) r.bound = INFINITY;   // F^2 must exist wherever H(X) can lie in D_out
                continue;
            }
            if (pos == DomainPosition::Outside) { ++r.outside; continue; }
            ++r.boundary;
            if (!f2) { r.bound = INFINITY; continue; }
            const CTM ys = restrictModel(*f2, 0, 0, zc, rad);
            const CTM e = chartCoordinate(n, ys) - gOf(g, chartCoordinate(n, xs));
            r.bound = std::max(r.bound, e.supBound());
        }
    return r;
}

SegmentImage segmentImage(const ChartNormalization& n, const CTM& x, Complex a, Complex b, int k, double rhoOut, double cRho) {
    if (cRho != 0.7) throw std::invalid_argument("forward chart: D_out is centred at 0.7");
    SegmentImage s;
    s.outsideMargin = INFINITY;
    // k equal sub-segments, each halved until its circumdisc lies in the unit disc (segments may end near the circle)
    std::vector<std::pair<double, double>> parts, todo;
    for (int i = k; i-- > 0;) todo.emplace_back(double(i) / k, double(i + 1) / k);
    while (!todo.empty()) {
        const auto [t0, t1] = todo.back();
        todo.pop_back();
        const Complex zc = a + (b - a) * (0.5 * (t0 + t1));
        const double rad = std::abs(b - a) * (t1 - t0) / 2 * (1 + 1e-9);
        if (std::abs(zc) + rad <= 1 - 1e-12) { parts.emplace_back(t0, t1); continue; }
        if (t1 - t0 < 1e-9) throw std::domain_error("forward chart: a segment reaches the unit circle");
        todo.emplace_back(0.5 * (t0 + t1), t1);
        todo.emplace_back(t0, 0.5 * (t0 + t1));
    }
    std::vector<Complex> mids;
    std::vector<double> angular;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        const auto [t0, t1] = parts[i];
        const Complex zc = a + (b - a) * (0.5 * (t0 + t1));
        const double rad = std::abs(b - a) * (t1 - t0) / 2 * (1 + 1e-9);
        const CTM w = chartCoordinate(n, restrictModel(x, 0, 0, zc, rad));
        const auto sq = squareDistance(w, 0.7);
        s.outsideMargin = std::min(s.outsideMargin, sq[0] - rhoOut);
        const Disc d = discOf(w);
        if (!(d.radius < std::abs(d.centre))) throw std::domain_error("forward chart: a segment image surrounds 0");
        s.maxHalfAngle = std::max(s.maxHalfAngle, std::asin(std::min(1.0, d.radius / std::abs(d.centre))));
        // the true values at the two ends of the sub-segment (points inside this sub-disc)
        const Complex u = (b - a) / std::abs(b - a) / (1 + 1e-9);
        const auto addPoint = [&](const Complex& wpt) {
            const CInterval v = w.evaluate(0, wpt, 0);
            const Complex c = v.mid();
            mids.push_back(c);
            angular.push_back(std::asin(std::min(1.0, numerics::radius(v) * kSafe / magLower(v))));
        };
        if (i == 0) addPoint(-u);
        addPoint(u);
    }
    for (std::size_t i = 0; i + 1 < mids.size(); ++i) {
        s.argChange += std::arg(mids[i + 1] / mids[i]);
        s.argError += angular[i] + angular[i + 1];
    }
    s.argError = (s.argError + 1e-12 * mids.size()) * kSafe;   // floating-point evaluation of the args
    return s;
}

namespace {
// The k-th z2-derivative of the p^0 part at a real interval (the model must not depend on z1).
CInterval derivativeAt(const CTM& m, int order, const Interval& z) {
    CInterval s(0.0);
    for (int j = m.degree(); j >= order; --j) {
        double f = 1;
        for (int i = 0; i < order; ++i) f *= double(j - i);
        s = s * CInterval(z) + CInterval(m.coefficient(0, j)) * CInterval(f);
    }
    return s;
}
// sup over |z2| <= 1, |p| <= 1 of the k-th z2-derivative of the parts of positive p-degree.
double parameterPart(const CTM& m, int order) {
    double s = 0;
    for (int l = 1; l <= m.paramDegree(); ++l)
        for (int j = order; j <= m.degree(); ++j) {
            double f = 1;
            for (int i = 0; i < order; ++i) f *= double(j - i);
            s += std::abs(m.coefficient(0, j, l)) * f * (1 + 1e-15);
        }
    return s * kSafe;
}
void requireLine(const CTM& m) {
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 1; t <= m.degree(); ++t)
            for (int j = 0; j < t; ++j)
                if (m.coefficient(t - j, j, l) != Complex(0)) throw std::invalid_argument("forward chart: a line model depends on z1");
}
}  // namespace

CriticalPoint criticalPoint(const LinePiece& piece, double reach) {
    if (!piece.hasF2) throw std::invalid_argument("forward chart: the critical piece needs F2");
    const CTM& f = piece.f2;
    requireLine(f);
    const double eps = f.error, q1 = parameterPart(f, 1), q2 = parameterPart(f, 2);
    // Newton in doubles on Re P'(z) = 0.
    double z = 0;
    for (int it = 0; it < 50; ++it) z -= derivativeAt(f, 1, Interval(z)).mid().real() / derivativeAt(f, 2, Interval(z)).mid().real();
    if (!(std::abs(z) < reach)) throw std::runtime_error("forward chart: no critical point in the central part of the piece");
    const double p2 = std::abs(derivativeAt(f, 2, Interval(z)).mid().real());
    for (double grow = 1.05; grow < 1e6; grow *= 1.5) {
        const double delta = grow * (eps / (1 - std::abs(z)) + q1) / p2 + 1e-14;
        const Interval Z(numerics::roundDown(z - delta), numerics::roundUp(z + delta));
        const double far = std::max(std::abs(Z.lo), std::abs(Z.hi));
        if (!(far < 1)) break;
        const double e1 = (eps / (1 - far) + q1) * kSafe, e2 = (2 * eps / ((1 - far) * (1 - far)) + q2) * kSafe;
        const Interval dl = derivativeAt(f, 1, Interval(Z.lo)).re, dh = derivativeAt(f, 1, Interval(Z.hi)).re;
        const Interval d2 = derivativeAt(f, 2, Z).re;
        const bool signs = (dl.lo - e1 > 0 && dh.hi + e1 < 0) || (dl.hi + e1 < 0 && dh.lo - e1 > 0);
        const bool convex = d2.lo - e2 > 0 || d2.hi + e2 < 0;
        if (!signs || !convex) continue;
        CriticalPoint c;
        c.z = Z;
        c.secondDerivativeLow = std::min(std::abs(d2.lo), std::abs(d2.hi)) - e2;
        const Complex mid(0.5 * (Z.lo + Z.hi), 0);
        const double rad = 0.5 * (Z.hi - Z.lo) * (1 + 1e-9) + 1e-300;
        const CTM xs = restrictModel(piece.x, 0, 0, mid, rad), fs = restrictModel(f, 0, 0, mid, rad);
        const Disc dx = discOf(xs), df = discOf(fs);
        c.c = Interval(numerics::roundDown(dx.centre.real() - dx.radius), numerics::roundUp(dx.centre.real() + dx.radius));
        c.v = Interval(numerics::roundDown(df.centre.real() - df.radius), numerics::roundUp(df.centre.real() + df.radius));
        return c;
    }
    throw std::runtime_error("forward chart: the critical point could not be isolated");
}

}  // namespace dynsyslab::core
