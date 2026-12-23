// The transverse part of the family certificate (core/FamilyCertificate.hpp; docs/architecture/FAMILY_CERTIFICATE.md): the cell
// bounds of ForwardChartSlab.cpp with the critical point and value as models in the amplitude parameter. For the Henon-like
// form the Jacobian is det DF times the ratio of the chart's Jacobians at F(p) and p (Chapter Q, section Q.8; de Carvalho,
// Lyubich & Martens 2005, section 3); det DF = exp(-beta T) for every amplitude (Liouville). Bounds of models are uniform over
// the polydisc (z1, z2, p), remainder derivatives by Cauchy's estimate (Ahlfors 1979); models as in Makino & Berz (2003).
#include <dynsyslab/core/FamilyCertificate.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using Complex = std::complex<double>;
constexpr double kSafe = 1 + 1e-9;
double lowerModulus(const CTM& m) {   // inf |m| over the polydisc (may be negative: no bound)
    return (std::abs(m.coefficients()[0]) * (1 - 1e-15) - (m.nonConstantNorm() + m.error) * kSafe) / kSafe;
}
bool outside(const CTM& w, double rho) {   // |w^2 - 0.7| > rho on the whole polydisc
    const CTM z = w * w + CInterval(-0.7);
    return (std::abs(z.coefficients()[0]) * (1 - 1e-15) - (z.nonConstantNorm() + z.error) * kSafe) / kSafe > rho;
}
}  // namespace

SlabCellBounds familySlabCellBounds(const SlabPiece& piece, const FamilyNormalization& n, double h1, double h2, int m, double rhoX,
                                    double rhoY) {
    SlabCellBounds b;
    if (!(h1 * std::sqrt(2.0) < 1 && h2 * std::sqrt(2.0) < 1 && m >= 1))
        throw std::invalid_argument("family slab: the cell must lie inside the piece");
    const CTM dxAll = derivativeZ2(piece.x), dsAll = derivativeZ2(piece.s);
    const CTM hyAll = familyChartDerivative(n, piece.y);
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
                    if (std::isfinite(rhoX) && outside(familyChartCoordinate(n, xs), rhoX)) continue;
                    if (std::isfinite(rhoY) && outside(familyChartCoordinate(n, ys), rhoY)) continue;
                    ++b.relevant;
                    const double theta = (std::abs(c2) + r2) * kSafe;   // Cauchy in z2 on |z2| <= theta < 1
                    const double cx = piece.x.error / (1 - theta) * kSafe, cs = piece.s.error / (1 - theta) * kSafe;
                    const CTM dx = sub(dxAll), ds = sub(dsAll);
                    const double dxLow = lowerModulus(dx) - cx, dsHigh = (ds.supBound() + cs) * kSafe;
                    const double dxHigh = (dx.supBound() + cx) * kSafe, dsLow = lowerModulus(ds) - cs;
                    b.slopeInf = std::min(b.slopeInf, dxLow > 0 ? dxLow / dsHigh / kSafe : 0.0);
                    b.slopeSup = std::max(b.slopeSup, dsLow > 0 ? dxHigh / dsLow * kSafe : INFINITY);
                    b.hYInf = std::min(b.hYInf, std::max(0.0, lowerModulus(sub(hyAll))));
                    b.hXSup = std::max(b.hXSup, familyChartDerivative(n, xs).supBound() * kSafe);
                    const auto yq = sub(piece.yq).range(), sq = sub(piece.sq).range();
                    b.yq = first ? yq : numerics::hull(b.yq, yq);
                    b.sq = first ? sq : numerics::hull(b.sq, sq);
                    first = false;
                }
    return b;
}

}  // namespace dynsyslab::core
