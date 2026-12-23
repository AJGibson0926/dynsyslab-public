// The spectral projection of a certified simple eigenvalue applied to a given vector: l(g) from the bordered system
// (core/connection/ConservativeCertificate.hpp; Keller 1977; radii polynomial of van den Berg & Lessard 2015, Notices AMS
// 62:1057, for a linear map).
#include <dynsyslab/core/connection/ConservativeCertificate.hpp>

#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <sstream>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
using Mat = Eigen::MatrixXd;
using Vec = Eigen::VectorXd;
double l1(const Vec& v) { double s = 0; for (Eigen::Index k = 0; k < v.size(); ++k) s = addUp(s, std::abs(v[k])); return s; }
double colNorm(const Mat& M) {
    double n = 0;
    for (Eigen::Index k = 0; k < M.cols(); ++k) n = std::max(n, l1(M.col(k)));
    return n;
}
}  // namespace

ProjectionCoefficient projectionCoefficient(const OperatorEnclosure& L, const PlanarSettings& s, const PlanarEigenpair& pair,
                                            const BiBall& g, const VectorImage& image) {
    ProjectionCoefficient out;
    if (!pair.proved || pair.pivot < 0) { out.note = "eigenpair not certified"; return out; }
    const int n = L.n;
    const Eigen::Index k = pair.pivot;
    const Mat C = Eigen::Map<const Mat>(L.centre.data(), n, n);
    BiBall vc = pair.v;
    vc.err = 0;
    const auto vsc = scaledCoefficients(withDegree(vc, s.degree));
    const Vec v0 = Eigen::Map<const Vec>(vsc.data(), n);
    const double mu0 = pair.mu, rMu = pair.radius, rV = pair.v.err;
    Mat J0 = Mat::Zero(n + 1, n + 1);
    J0.topLeftCorner(n, n) = C - mu0 * Mat::Identity(n, n);
    J0.block(0, n, n, 1) = v0;
    J0(n, k) = 1;
    const Mat A = J0.inverse();
    const double normAf = colNorm(A);
    const double normA = std::max(normAf, up(1 / roundDown(std::abs(mu0))));
    const double nr = double(n + 4) * kRound, sc = double(2 * s.degree + 4) * kRound;
    // right-hand side and float solution
    const BiBall gd = withDegree(g, s.degree);
    const auto gsc = scaledCoefficients(gd);
    Vec b = Vec::Zero(n + 1);
    b.head(n) = Eigen::Map<const Vec>(gsc.data(), n);
    const Vec x0 = A * b;
    const BiBall wb = fromScaled(std::vector<double>(x0.data(), x0.data() + n), s.degree, s.domain);
    const auto wsc = scaledCoefficients(wb);
    const Vec w0 = Eigen::Map<const Vec>(wsc.data(), n);
    const double c0 = x0[n];
    // residual J x0 - (g, 0) with L w0 from the image; the uncertainty of mu, v, g and the rounding in the error
    const BiBall img = withDegree(image(wb), s.degree);
    const auto isc = scaledCoefficients(img);
    const Vec iv = Eigen::Map<const Vec>(isc.data(), n);
    Vec rho = Vec::Zero(n + 1);
    rho.head(n) = iv - mu0 * w0 + c0 * v0 - b.head(n);
    rho[n] = w0[k];
    double e = addUp(addUp(img.err, gd.err), addUp(mulUp(rMu, l1(w0)), mulUp(std::abs(c0), rV)));
    const double mags = addUp(addUp(l1(iv), mulUp(std::abs(mu0), l1(w0))), addUp(mulUp(std::abs(c0), l1(v0)), l1(b)));
    e = addUp(e, mulUp(addUp(nr, sc), mags));
    const Vec Ar = A * rho;
    out.Y = addUp(addUp(l1(Ar), mulUp(mulUp(nr, normAf), l1(rho))), mulUp(normA, e));
    // Z = ||I - A J||: the float part, the column errors of L, mu and v
    const Mat E = Mat::Identity(n + 1, n + 1) - A * J0;
    const double rE = mulUp(mulUp(nr, normAf), addUp(colNorm(J0), 1));
    double Z = 0;
    for (int j = 0; j <= n; ++j) {
        double c = addUp(l1(E.col(j)), rE);
        c = addUp(c, mulUp(normA, j < n ? addUp(L.eps[std::size_t(j)], rMu) : rV));
        Z = std::max(Z, c);
    }
    {
        const Vec tY = Eigen::Map<const Vec>(L.tail.data(), n);
        Z = std::max(Z, addUp(mulUp(normA, addUp(l1(tY), L.tailErr)), up(rMu / roundDown(std::abs(mu0)))));
    }
    out.Z = Z;
    std::ostringstream note;
    note.precision(6);
    note << "Y " << out.Y << " Z " << Z << " ||A|| " << normA << " image err " << img.err;
    if (Z < 1) {
        const double d = up(out.Y / roundDown(1 - Z));
        out.value = Interval(c0) + Interval(-d, d);
        out.proved = true;
        note << "; l(g) in [" << out.value.lo << ", " << out.value.hi << "]";
    }
    out.note = note.str();
    return out;
}

}  // namespace dynsyslab::core::connection
