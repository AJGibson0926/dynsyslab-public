// Newton-Kantorovich certificate of a fixed point of planar renormalization (core/connection/PlanarCertificate.hpp;
// references there; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/PlanarCertificate.hpp>
#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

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
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// ||e - A_fin v|| for a scaled float vector v (and an optional unit vector e_k), with the float rounding of the product
// bounded by gamma_n ||A_fin||_1 ||v||_1.
double residualNorm(const ApproximateInverse& A, const std::vector<double>& v, int unit) {
    const int n = A.size;
    double vn = 0;
    for (double x : v) vn = addUp(vn, std::abs(x));
    double s = 0;
    for (int l = 0; l < n; ++l) {
        double acc = 0;
        const double* row = &A.a[std::size_t(l) * std::size_t(n)];
        for (int k = 0; k < n; ++k) acc += row[k] * v[std::size_t(k)];
        if (l == unit) acc = 1 - acc;
        s = addUp(s, std::abs(acc));
    }
    const double gamma = up(double(n + 3) * kRound);
    return addUp(s, mulUp(gamma, mulUp(addUp(A.norm, 1), addUp(vn, 1))));
}
}  // namespace

ApproximateInverse newtonInverse(const BiBall& phi0, const PlanarSettings& s, double tGuess) {
    const auto M = derivativeMatrix(phi0, s, tGuess);
    RowMatrix J = Eigen::Map<const RowMatrix>(M.m.data(), M.size, M.size);
    J -= RowMatrix::Identity(M.size, M.size);
    const RowMatrix inv = J.inverse();
    ApproximateInverse A;
    A.size = M.size;
    A.a.assign(inv.data(), inv.data() + std::size_t(M.size) * std::size_t(M.size));
    double norm = 1;
    for (int k = 0; k < M.size; ++k) {
        double c = 0;
        for (int l = 0; l < M.size; ++l) c = addUp(c, std::abs(inv(l, k)));
        norm = std::max(norm, c);
    }
    A.norm = up(norm * (1 + 1e-12));
    return A;
}

double appliedNorm(const ApproximateInverse& A, const BiBall& x) {
    BiBall y = withDegree(x, x.degree());
    const auto v = scaledCoefficients(y);
    if (int(v.size()) != A.size) throw std::invalid_argument("appliedNorm: degree mismatch");
    // scaledCoefficients multiplies by the upward weights: a relative error of at most (2N + 4) kRound per entry, bounded
    // through ||A||.
    double vn = 0;
    for (double z : v) vn = addUp(vn, std::abs(z));
    const double scaling = mulUp(mulUp(double(2 * x.degree() + 4) * kRound, vn), A.norm);
    return addUp(addUp(residualNorm(A, v, -1), scaling), mulUp(A.norm, x.err));
}

FixedPointCertificate certifyPlanarFixedPoint(const BiBall& phi0in, const PlanarSettings& s, double radius) {
    const auto start = std::chrono::steady_clock::now();
    FixedPointCertificate c;
    BiBall phi0 = withDegree(phi0in, s.degree);
    phi0.err = 0;
    const Renormalized r0f = renormalize(phi0, s, false);
    const ApproximateInverse A = newtonInverse(phi0, s, r0f.n.t.mid());
    c.normA = A.norm;
    const Renormalized r0 = renormalize(phi0, s, true, r0f.n.t.mid());
    c.Y = appliedNorm(A, withDegree(r0.phi, s.degree) - phi0);
    double r = radius > 0 ? radius : up(4 * c.Y);
    for (int attempt = 0; attempt < 4; ++attempt) {
        const BiBall B = widened(phi0, r);
        const Renormalized rb = renormalizeBall(phi0, r, s, r0f.n.t.mid());
        const RenormalizationDerivative D(B, rb);
        c.theta = D.theta();
        c.t = rb.n.t;
        c.sigma = rb.n.sigma;
        const BiBall shape(s.degree, s.domain);
        double zf = 0;
        for (int i = 0; i <= s.degree; ++i)
            for (int j = 0; j <= s.degree - i; ++j) {
                const double w = shape.weightLow(i, j);
                const BiBall col = Interval(1) * (withDegree(D.applyMonomial(i, j), s.degree));
                auto v = scaledCoefficients(col);
                const double inv = 1 / w;
                for (auto& x : v) x *= inv;   // e_k = monomial / w_k; the relative rounding goes into the margin below
                double vn = 0;
                for (double z : v) vn = addUp(vn, std::abs(z));
                // column e_k - A (DR e_k - e_k): subtract the unit vector before applying A
                v[shape.index(i, j)] -= 1;
                double colNorm = residualNorm(A, v, int(shape.index(i, j)));
                // the weights and the scaling by 1 / w carry relative errors of at most (4N + 8) kRound
                colNorm = addUp(colNorm, mulUp(mulUp(double(4 * s.degree + 8) * kRound, addUp(vn, 1)), A.norm));
                colNorm = addUp(colNorm, mulUp(A.norm, up(col.err / w)));
                zf = std::max(zf, colNorm);
            }
        c.ZFinite = zf;
        c.ZTail = appliedNorm(A, withDegree(D.applyTail(s.degree), s.degree));
        c.Z = std::max(c.ZFinite, c.ZTail);
        c.r = r;
        if (c.Z < 1 && addUp(c.Y, mulUp(c.Z, r)) < r) { c.proved = true; break; }
        if (!(c.Z < 1)) { c.note = "Z >= 1"; break; }
        r = up(1.5 * c.Y / roundDown(1 - c.Z));
    }
    c.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return c;
}

}  // namespace dynsyslab::core::connection
