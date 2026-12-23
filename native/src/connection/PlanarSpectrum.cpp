// Certified count and enclosure of the unstable eigenvalues of DR at a planar renormalization fixed point
// (core/connection/PlanarSpectrum.hpp; method and references there; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>
#include <dynsyslab/core/connection/PlanarSpectrum.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
using Mat = Eigen::MatrixXd;

[[maybe_unused]] double colNorm1(const Mat& M) {
    double n = 0;
    for (Eigen::Index k = 0; k < M.cols(); ++k) {
        double c = 0;
        for (Eigen::Index l = 0; l < M.rows(); ++l) c = addUp(c, std::abs(M(l, k)));
        n = std::max(n, c);
    }
    return n;
}
double l1(const Eigen::VectorXd& v) { double s = 0; for (Eigen::Index k = 0; k < v.size(); ++k) s = addUp(s, std::abs(v[k])); return s; }

}  // namespace

OperatorEnclosure enclosePlanarDerivative(const BiBall& phi0in, const PlanarSettings& s, double radius) {
    BiBall phi0 = withDegree(phi0in, s.degree);
    phi0.err = 0;
    const Renormalized rf = renormalize(phi0, s, false);
    const BiBall B = widened(phi0, radius);
    const Renormalized rb = renormalizeBall(phi0, radius, s, rf.n.t.mid());
    const RenormalizationDerivative D(B, rb);
    const BiBall shape(s.degree, s.domain);
    const int n = int(shape.size());
    // Columns of L = DR over the ball: C e_k encloses L e_k up to eps_k (scaled basis); the tail ball (tY, tE).
    Mat C(n, n);
    std::vector<double> eps(std::size_t(n), 0.0);
    double normL = 0;
    for (int i = 0; i <= s.degree; ++i)
        for (int j = 0; j <= s.degree - i; ++j) {
            const auto k = Eigen::Index(shape.index(i, j));
            const double w = shape.weightLow(i, j);
            const BiBall col = withDegree(D.applyMonomial(i, j), s.degree);
            const auto v = scaledCoefficients(col);
            double vn = 0;
            for (std::size_t l = 0; l < v.size(); ++l) { C(Eigen::Index(l), k) = v[l] / w; vn = addUp(vn, std::abs(v[l] / w)); }
            eps[std::size_t(k)] = addUp(up(col.err / w), mulUp(double(4 * s.degree + 8) * kRound, vn));
            normL = std::max(normL, addUp(vn, eps[std::size_t(k)]));
        }
    const BiBall tb = withDegree(D.applyTail(s.degree), s.degree);
    Eigen::VectorXd tY(n);
    {
        const auto v = scaledCoefficients(tb);
        for (int l = 0; l < n; ++l) tY[l] = v[std::size_t(l)];
    }
    const double tE = addUp(tb.err, mulUp(double(2 * s.degree + 4) * kRound, l1(tY)));
    normL = std::max(normL, addUp(l1(tY), tE));
    OperatorEnclosure L;
    L.n = n;
    L.centre.assign(C.data(), C.data() + C.size());
    L.eps = eps;
    L.tail.assign(tY.data(), tY.data() + tY.size());
    L.tailErr = tE;
    L.norm = normL;
    return L;
}

SpectrumCertificate certifyPlanarSpectrum(const BiBall& phi0, const PlanarSettings& s, double radius, double threshold, double rho,
                                          double tau, int power) {
    const auto start = std::chrono::steady_clock::now();
    SpectrumCertificate out = countSpectrum(enclosePlanarDerivative(phi0, s, radius), threshold, rho, tau, power);
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core::connection
