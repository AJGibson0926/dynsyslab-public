// The transverse part of the forward-chart certificate (core/ForwardChart.hpp; docs/architecture/FORWARD_CHART_CERTIFICATE.md).
//
// For the Henon-like form (phi(w, v), w) the Jacobian is -phi_v, and by the chain rule it equals det DF times the ratio of the
// chart's Jacobians at F(p) and p (Chapter Q, section Q.8). det DF = exp(-beta T) exactly (Liouville), so only the chart
// distortion needs bounds; they come from complex Taylor-model enclosures (Makino & Berz 2003) with Lohner error transport
// (Lohner 1987) and Cauchy's estimate for derivatives of the remainder. Only P^N is integrated on a piece: the factors at
// q = F(p) come from straight pieces that cover the images (q has its own P^N there), which avoids enclosing P^(2N).
#include <dynsyslab/core/ForwardChart.hpp>

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;
constexpr double kSafe = 1 + 1e-9;
CInterval cinterval(const Interval& x) { return CInterval(x, Interval(0)); }
double lowerModulus(const CTM& m) {   // inf |m| over the polydisc (may be negative: no bound)
    return (std::abs(m.coefficients()[0]) * (1 - 1e-15) - (m.nonConstantNorm() + m.error) * kSafe) / kSafe;
}
}  // namespace

CTM derivativeZ2(const CTM& m) {
    CTM out(m.degree(), m.paramDegree());
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 1; t <= m.degree(); ++t)
            for (int j = 1; j <= t; ++j) out.coefficient(t - j, j - 1, l) = m.coefficient(t - j, j, l) * double(j);
    // the products by small integers are exact up to one rounding each: bound it
    out.error = 1.2e-16 * out.l1Norm();
    return out;
}

SlabPiece encloseSlabPiece(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude, const ForwardChartFrame& frame,
                           const SlabChart& chart, const ComplexPeriodMapOptions& options) {
    // With an amplitude disc (A + R p) every model holds for all |p| <= 1, and so do the bounds of slabCellBounds, which are
    // uniform over the polydisc (z1, z2, p): the Jacobian bound then holds for every amplitude of the disc.
    const auto clock = std::chrono::steady_clock::now();
    const int d = options.degree, dp = options.paramDegree;
    const CTM Y = CTM::variable(d, dp, 0, chart.yc, chart.ry);
    const CTM xi = CTM::variable(d, dp, 1, chart.xc, chart.rx);
    // s = S(Y, xi) by Horner in xi of Horner in Y (model arithmetic: rounding into the remainder)
    CTM s = CTM::constant(d, dp, Complex(0));
    for (std::size_t j = 0; j < chart.S.size(); ++j) {
        const auto& row = chart.S[chart.S.size() - 1 - j];   // coefficient of xi^(J - j)
        CTM c = CTM::constant(d, dp, Complex(0));
        for (std::size_t i = row.size(); i-- > 0;) c = c * Y + CInterval(row[i]);
        s = s * xi + c;
    }
    const double L = std::abs(frame.lambda);
    std::array<CTM, 2> start;
    for (int i = 0; i < 2; ++i)
        start[i] = (cinterval(Interval(frame.lambda) * Interval(frame.u[i])) * Y + cinterval(Interval(L) * Interval(frame.e[i])) * s) +
                   CInterval(frame.critical[i]);
    PolydiscChart out;
    out.center = {frame.origin[0], frame.origin[1]};
    out.matrix = {frame.u[0], frame.e[0], frame.u[1], frame.e[1]};
    const Interval invLambda = Interval(1) / Interval(frame.lambda);
    const auto toX = [&](const CTM& x, const CTM& v) {
        const auto local = toChart(out, x, v);
        return cinterval(invLambda) * (local[0] + CInterval(-frame.piC));
    };
    SlabPiece piece;
    piece.s = s;
    piece.y = toX(start[0], start[1]);
    const auto first = encloseComplexPeriodMap(osc, amplitude, start[0], start[1], options);   // throws on failure
    piece.x = toX(first.x, first.v);
    PolydiscChart line = out;   // F(p) - critical in the basis (lambda u, |lambda| e)
    line.center = {frame.critical[0], frame.critical[1]};
    const auto q = toChart(line, first.x, first.v);
    piece.yq = cinterval(invLambda) * q[0];
    piece.sq = cinterval(Interval(1) / Interval(L)) * q[1];
    piece.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count();
    return piece;
}

SlabCellBounds slabCellBounds(const SlabPiece& piece, const ChartNormalization& n, double h1, double h2, int m, double rhoX,
                              double rhoY) {
    SlabCellBounds b;
    if (!(h1 * std::sqrt(2.0) < 1 && h2 * std::sqrt(2.0) < 1 && m >= 1))
        throw std::invalid_argument("forward chart slab: the cell must lie inside the piece");
    const CTM dxAll = derivativeZ2(piece.x), dsAll = derivativeZ2(piece.s);
    const CTM hyAll = chartDerivative(n, piece.y);
    const double r1 = h1 * std::sqrt(2.0) / m * (1 + 1e-9), r2 = h2 * std::sqrt(2.0) / m * (1 + 1e-9);
    bool first = true;
    for (int i1 = 0; i1 < m; ++i1)
        for (int j1 = 0; j1 < m; ++j1)
            for (int i2 = 0; i2 < m; ++i2)
                for (int j2 = 0; j2 < m; ++j2) {
                    ++b.total;
                    const Complex c1(-h1 + (2 * i1 + 1) * h1 / m, -h1 + (2 * j1 + 1) * h1 / m);
                    const Complex c2(-h2 + (2 * i2 + 1) * h2 / m, -h2 + (2 * j2 + 1) * h2 / m);
                    const auto sub = [&](const CTM& f) { return restrictModel(f, c1, r1, c2, r2); };
                    const CTM xs = sub(piece.x), ys = sub(piece.y);
                    if (std::isfinite(rhoX) && positionOf(n, xs, rhoX) == DomainPosition::Outside) continue;
                    if (std::isfinite(rhoY) && positionOf(n, ys, rhoY) == DomainPosition::Outside) continue;
                    ++b.relevant;
                    // the remainder's z2-derivative by Cauchy on |z2| <= |c2| + r2 < 1
                    const double theta = (std::abs(c2) + r2) * kSafe;
                    const double cx = piece.x.error / (1 - theta) * kSafe, cs = piece.s.error / (1 - theta) * kSafe;
                    const CTM dx = sub(dxAll), ds = sub(dsAll);
                    const double dxLow = lowerModulus(dx) - cx, dsHigh = (ds.supBound() + cs) * kSafe;
                    const double dxHigh = (dx.supBound() + cx) * kSafe, dsLow = lowerModulus(ds) - cs;
                    b.slopeInf = std::min(b.slopeInf, dxLow > 0 ? dxLow / dsHigh / kSafe : 0.0);
                    b.slopeSup = std::max(b.slopeSup, dsLow > 0 ? dxHigh / dsLow * kSafe : INFINITY);
                    b.hYInf = std::min(b.hYInf, std::max(0.0, lowerModulus(sub(hyAll))));
                    b.hXSup = std::max(b.hXSup, chartDerivative(n, xs).supBound() * kSafe);
                    const auto yq = sub(piece.yq).range(), sq = sub(piece.sq).range();
                    b.yq = first ? yq : numerics::hull(b.yq, yq);
                    b.sq = first ? sq : numerics::hull(b.sq, sq);
                    first = false;
                }
    return b;
}

}  // namespace dynsyslab::core
