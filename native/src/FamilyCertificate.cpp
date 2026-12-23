// The adapted norm of hypothesis H1 and exact coordinates of head polynomials (core/FamilyCertificate.hpp;
// docs/architecture/FAMILY_CERTIFICATE.md). The norm is that of the cone certificate (native/src/CertifiedCone.cpp, after
// Lanford 1982, Bull. AMS 6:427, section 3): rebuilding it through certifyCone re-proves the cone for the very matrix M used here.
#include <dynsyslab/core/FamilyCertificate.hpp>

#include "certify/Certificates.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;

Interval magnitude(const Interval& x) { return Interval(0, std::max(std::abs(x.lo), std::abs(x.hi))); }

}  // namespace

AdaptedNorm adaptedNorm(std::size_t L, double r1, double tailWeight, double rhoOut, double ru) {
    using namespace certify;
    const Setup s = defaultSetup(L);
    const FixedPoint fp = certifyFixedPoint(s);
    const ConeCertificate cone = certifyCone(s, fp.phi, r1, tailWeight, ru);
    if (!(cone.Omega > 0)) throw std::runtime_error("adapted norm: the cone certificate fails at this r1");
    AdaptedNorm n;
    n.L = L; n.c = s.k.c; n.rho = s.A.D.rho; n.kappaPhi = cone.kappaPhi; n.kappaBeta = cone.kappaBeta; n.tailWeight = tailWeight;
    n.r1 = r1; n.ru = cone.ru; n.Omega = cone.Omega; n.epsilonT = cone.epsilonT; n.rhoOut = rhoOut;
    n.c2sharp = adaptedOuterConstant(cone, s, rhoOut);
    n.M = cone.adaptedM;
    n.omega = cone.omega;
    n.c2sharpU = adaptedOuterConstantPart(n, rhoOut, true);
    n.c2sharpW = adaptedOuterConstantPart(n, rhoOut, false);
    return n;
}

double adaptedOuterConstantPart(const AdaptedNorm& n, double rhoOut, bool uPart) {
    using certify::up; using certify::addUp; using certify::mulUp;
    const auto down = [](double x) { return numerics::roundDown(x); };
    const std::size_t L = n.L, m = 2 * L;
    if (!(rhoOut > n.rho && rhoOut > n.c)) throw std::invalid_argument("adaptedOuterConstantPart: rhoOut must exceed rho and c");
    const double x2 = up(up(n.rho / down(rhoOut)) * up(n.rho / down(rhoOut)));
    double tailGeom = 1; for (std::size_t i = 0; i < L; ++i) tailGeom = mulUp(tailGeom, x2);
    tailGeom = up(tailGeom / down(1 - x2));   // sum_{k >= L} (rho / rhoOut)^(2k)
    const auto weight = [&](std::size_t k) {   // a_k of this part: sum over its rows of omega_i |M_ik|
        double a = 0;
        for (std::size_t i = uPart ? 0 : 1; i < (uPart ? 1 : m); ++i) a = addUp(a, mulUp(std::abs(n.M[i][k]), n.omega[i]));
        return a;
    };
    const auto part = [&](std::size_t offset, double kappa) {
        double s = 0, inv = 1;
        const double r2 = up(1 / down(rhoOut * rhoOut * (1 - 1e-15)));
        for (std::size_t i = 0; i < L; ++i) { const double a = weight(offset + i); s = addUp(s, mulUp(mulUp(a, a), inv)); inv = mulUp(inv, r2); }
        const double lk = uPart ? 0 : mulUp(n.tailWeight, kappa);   // the tail belongs to E
        return up(std::sqrt(addUp(s, mulUp(mulUp(lk, lk), tailGeom))) * (1 + 1e-15));
    };
    return certify::outerParseval(part(0, n.kappaPhi), part(L, n.kappaBeta), rhoOut, n.c);   // exact circle means, joint CS
}

CTM reshapeModel(const CTM& m, int d, int dp) {
    CTM out(d, dp);
    double dropped = 0;
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= m.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                const Complex c = m.coefficient(t - j, j, l);
                if (l <= dp && t <= d) out.coefficient(t - j, j, l) = c;
                else dropped += std::abs(c) * (1 + 1e-15);
            }
    out.error = (m.error + dropped) * (1 + 1e-9);
    return out;
}

H1Coordinates h1Coordinates(const AdaptedNorm& n, const std::vector<Interval>& head) {
    const std::size_t m = 2 * n.L;
    if (head.size() != m) throw std::invalid_argument("adapted norm: the head vector has 2L entries");
    H1Coordinates r;
    Interval w(0);
    for (std::size_t j = 0; j < m; ++j) {
        Interval y(0);
        for (std::size_t k = 0; k < m; ++k) y += Interval(n.M[j][k]) * head[k];
        if (j == 0) r.u = Interval(n.omega[0]) * y;
        else w += Interval(n.omega[j]) * magnitude(y);
    }
    r.w = w.hi;
    return r;
}

CTM headPolynomialOf(const HeadPolynomial& P, const CTM& x, double p0, double rp) {
    const int d = x.degree(), dp = x.paramDegree();
    const std::size_t L = P.L;
    const CTM p = CTM::variable(d, dp, 2, p0, rp);
    const auto coefficientModel = [&](std::size_t i) {
        CTM a = CTM::constant(d, dp, Complex(0));
        for (std::size_t l = P.coefficient.size(); l-- > 0;) a = a * p + CInterval(P.coefficient[l][i]);
        return a;
    };
    const CTM z = x * x + CInterval(-P.c);
    CTM A = coefficientModel(L - 1), B = coefficientModel(2 * L - 1);
    for (std::size_t k = L - 1; k-- > 0;) {
        A = A * z + coefficientModel(k);
        B = B * z + coefficientModel(L + k);
    }
    return (x * x) * (A + x * B);
}

namespace {
H1Coordinates coordinatesOver(const AdaptedNorm& n, const HeadPolynomial& P, double p0, double p1, bool derivative) {
    // y = M P(p) is a polynomial in p with coefficients M P_k: map each coefficient first and evaluate y_j over [p0, p1]
    // afterwards. (Evaluating the head over the interval first would wrap the large u-mode into every y_j.)
    if (P.L != n.L) throw std::invalid_argument("head polynomial: L differs from the norm's");
    const std::size_t m = 2 * n.L, K = P.coefficient.size();
    std::vector<std::vector<Interval>> Y(K, std::vector<Interval>(m, Interval(0)));
    for (std::size_t k = 0; k < K; ++k)
        for (std::size_t j = 0; j < m; ++j)
            for (std::size_t i = 0; i < m; ++i) Y[k][j] += Interval(n.M[j][i]) * Interval(P.coefficient[k][i]);
    const Interval p(p0, p1);
    H1Coordinates r;
    Interval w(0);
    for (std::size_t j = 0; j < m; ++j) {
        Interval y(0);
        if (derivative) { for (std::size_t k = K; k-- > 1;) y = y * p + Interval(double(k)) * Y[k][j]; }
        else { for (std::size_t k = K; k-- > 0;) y = y * p + Y[k][j]; }
        if (j == 0) r.u = Interval(n.omega[0]) * y;
        else w += Interval(n.omega[j]) * magnitude(y);
    }
    r.w = w.hi;
    return r;
}
}  // namespace

H1Coordinates headCoordinates(const AdaptedNorm& n, const HeadPolynomial& P, double p0, double p1) {
    return coordinatesOver(n, P, p0, p1, false);
}
H1Coordinates headDerivativeCoordinates(const AdaptedNorm& n, const HeadPolynomial& P, double p0, double p1) {
    return coordinatesOver(n, P, p0, p1, true);
}

}  // namespace dynsyslab::core
