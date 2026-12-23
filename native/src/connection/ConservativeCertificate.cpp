// Certificate CA of the conservative branch at F_c (core/connection/ConservativeCertificate.hpp; references there).
#include <dynsyslab/core/connection/ConservativeCertificate.hpp>

#include <dynsyslab/core/connection/PlanarFixedPoint.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <sstream>
#include <stdexcept>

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

PlanarEigenpair certifyPlanarEigenpair(const OperatorEnclosure& L, const PlanarSettings& s, double muGuess, const BiBall& vGuess,
                                       const VectorImage& image) {
    PlanarEigenpair out;
    const int n = L.n;
    const Mat C = Eigen::Map<const Mat>(L.centre.data(), n, n);
    const auto vs = scaledCoefficients(withDegree(vGuess, s.degree));
    Vec v0 = Eigen::Map<const Vec>(vs.data(), n);
    // float refinement by inverse iteration, then normalization at the pivot
    double mu0 = muGuess;
    for (int it = 0; it < 4; ++it) {
        const Vec w = (C - mu0 * Mat::Identity(n, n)).partialPivLu().solve(v0);
        v0 = w / w.lpNorm<Eigen::Infinity>();
        mu0 = v0.dot(C * v0) / v0.dot(v0);
    }
    Eigen::Index k;
    v0.cwiseAbs().maxCoeff(&k);
    v0 /= v0[k];
    // With an image the centre is the function vb; its own scaled coefficients differ from v0 by rounding only.
    BiBall vb;
    if (image) {
        vb = fromScaled(std::vector<double>(v0.data(), v0.data() + n), s.degree, s.domain);
        const auto vsc = scaledCoefficients(vb);
        v0 = Eigen::Map<const Vec>(vsc.data(), n);
    }
    // J0 = [[C - mu0, -v0], [e_k^T, 0]] in the unknowns (v, mu); A its float inverse; on the tail A = -1 / mu0.
    Mat J0 = Mat::Zero(n + 1, n + 1);
    J0.topLeftCorner(n, n) = C - mu0 * Mat::Identity(n, n);
    J0.block(0, n, n, 1) = -v0;
    J0(n, k) = 1;
    const Mat A = J0.inverse();
    const double normAf = colNorm(A);
    out.normA = std::max(normAf, up(1 / roundDown(std::abs(mu0))));
    const double nr = double(n + 4) * kRound;
    // Y: A (L v0 - mu0 v0, 0); L v0 = C v0 within sum |v0_j| eps_j (anywhere, also in the tail) plus rounding.
    Vec F = Vec::Zero(n + 1);
    double eF = 0;
    if (image) {
        const BiBall w = withDegree(image(vb), s.degree);
        const auto ws = scaledCoefficients(w);
        const Vec wv = Eigen::Map<const Vec>(ws.data(), n);
        F.head(n) = wv - mu0 * v0;
        F[n] = v0[k] - 1;
        out.imageErr = w.err;
        // w.err; the scaling of w and of vb ((2N + 4) kRound relative); the subtraction
        const double sc = mulUp(double(2 * s.degree + 4) * kRound, addUp(l1(wv), mulUp(std::abs(mu0), l1(v0))));
        eF = addUp(addUp(w.err, sc), mulUp(nr, addUp(l1(wv), mulUp(std::abs(mu0), l1(v0)))));
    } else {
        F.head(n) = C * v0 - mu0 * v0;
        eF = mulUp(nr, addUp(mulUp(colNorm(C), l1(v0)), mulUp(std::abs(mu0), l1(v0))));
        for (int j = 0; j < n; ++j) eF = addUp(eF, mulUp(std::abs(v0[j]), L.eps[std::size_t(j)]));
    }
    const Vec AF = A * F;
    out.Y = addUp(addUp(l1(AF), mulUp(mulUp(nr, normAf), l1(F))), mulUp(out.normA, eF));
    // Z0 = ||I - A DF(mu0, v0)||: finite columns (I - A J0) e_j plus A applied to the column error; the mu column; the tail.
    const Mat E = Mat::Identity(n + 1, n + 1) - A * J0;
    const double rE = mulUp(mulUp(nr, normAf), addUp(colNorm(J0), 1));
    double Z0 = 0;
    for (int j = 0; j <= n; ++j) {
        double c = addUp(l1(E.col(j)), rE);
        if (j < n) c = addUp(c, mulUp(out.normA, L.eps[std::size_t(j)]));
        Z0 = std::max(Z0, c);
    }
    {   // tail unit vector e_t: (I - A DF0) e_t = -A_f (L e_t)_f + (1 / mu0) (L e_t)_tail
        const Vec tY = Eigen::Map<const Vec>(L.tail.data(), n);
        Z0 = std::max(Z0, mulUp(out.normA, addUp(l1(tY), L.tailErr)));
    }
    out.Z0 = Z0;
    // Y + Z0 r + Z2 r^2 < r with Z2 = 2 ||A|| (DF(mu, v) - DF(mu0, v0) = -(mu - mu0) dv - dmu (v - v0)).
    const double Z2 = mulUp(2, out.normA);
    std::ostringstream note;
    note.precision(6);
    note << "Y " << out.Y << " Z0 " << Z0 << " ||A|| " << out.normA;
    if (image) note << " (image err " << out.imageErr << ")";
    if (Z0 < 1) {
        const double b = 1 - Z0, disc = b * b - 4 * Z2 * out.Y;
        if (disc > 0) {
            double r = up(1.01 * (b - std::sqrt(disc)) / (2 * Z2));
            if (addUp(addUp(out.Y, mulUp(Z0, r)), mulUp(Z2, mulUp(r, r))) < r) {
                out.proved = true;
                out.radius = r;
            }
        }
    }
    out.mu = mu0;
    out.pivot = int(k);
    std::vector<double> vv(v0.data(), v0.data() + n);
    out.v = image ? vb : fromScaled(vv, s.degree, s.domain);
    // the function out.v and the scaled vector v0 differ by the rounding of the weights
    out.v.err = out.proved ? addUp(out.radius, mulUp(double(2 * s.degree + 4) * kRound, l1(v0))) : 0;
    note << (out.proved ? "; r " : "; no radius") << out.radius;
    out.note = note.str();
    return out;
}

FixedPointFunctionals fixedPointFunctionals(const BiBall& phi, const BiBall& v) {
    FixedPointFunctionals out;
    double pf = 0.3;
    for (int it = 0; it < 60; ++it) {
        const Interval P(pf);
        pf -= (evaluate(phi, P, P).mid() - pf) / (evaluateDx(phi, P, P).mid() + evaluateDy(phi, P, P).mid() - 1);
    }
    const auto g = [&](Interval P) { return evaluate(phi, P, P) - P; };
    const auto dg = [&](Interval P) { return evaluateDx(phi, P, P) + evaluateDy(phi, P, P) - Interval(1); };
    for (double w : {1e-12, 1e-10, 1e-8, 1e-6}) {
        const Interval X(pf - w, pf + w), m(pf);
        const double Cn = 1 / dg(m).mid();
        const Interval K = m - Interval(Cn) * g(m) + (Interval(1) - Interval(Cn) * dg(X)) * (X - m);
        if (K.lo > X.lo && K.hi < X.hi) {
            out.p = K;
            out.flipDenominator = Interval(0) - dg(K);
            out.fixedPoint = out.flipDenominator.lo > 0 || out.flipDenominator.hi < 0;
            break;
        }
    }
    if (!out.fixedPoint) return out;
    const Interval P = out.p;
    out.phiY = evaluateDy(phi, P, P);
    const Interval pxx = evaluateDerivative(phi, P, P, 2, 0), pxy = evaluateDerivative(phi, P, P, 1, 1),
                   pyy = evaluateDerivative(phi, P, P, 0, 2);
    const Interval pPrime = evaluate(v, P, P) / out.flipDenominator;
    const Interval vx = evaluateDx(v, P, P), vy = evaluateDy(v, P, P);
    out.ell0 = Interval(0) - (vy + (pxy + pyy) * pPrime) / out.phiY;
    out.flip = vx - vy + (pxx - pyy) * pPrime;
    return out;
}

EigenvectorClass classifyEigenvector(const OperatorEnclosure& L, const BiBall& phiBall, const PlanarSettings& s, double mu,
                                     const BiBall& vGuess, const VectorImage& image) {
    EigenvectorClass out;
    out.pair = certifyPlanarEigenpair(L, s, mu, vGuess, image);
    std::ostringstream note;
    note.precision(8);
    note << "eigenpair " << (out.pair.proved ? "certified" : "not certified") << " (" << out.pair.note << ")";
    if (out.pair.proved) {
        out.at = fixedPointFunctionals(phiBall, out.pair.v);
        note << "; l_0(v) in [" << out.at.ell0.lo << ", " << out.at.ell0.hi << "], dE(v) in [" << out.at.flip.lo << ", " << out.at.flip.hi << "]";
    }
    out.note = note.str();
    return out;
}

ConservativeCertificate certifyConservative(const BiBall& phi0in, const PlanarSettings& s, double radius, const BiBall& v2Guess) {
    const auto start = std::chrono::steady_clock::now();
    ConservativeCertificate out;
    const OperatorEnclosure L = enclosePlanarDerivative(phi0in, s, radius);
    out.count = countSpectrum(L, 0.3, 0.34, 0.2, 1);
    out.ca1 = out.count.proved && out.count.centre.size() == 2;
    out.eigen2 = certifyPlanarEigenpair(L, s, 2.0, v2Guess);
    const BiBall phi = widened(withDegree(phi0in, s.degree), radius);
    std::ostringstream note;
    note.precision(10);
    const FixedPointFunctionals f = fixedPointFunctionals(phi, out.eigen2.proved ? out.eigen2.v : phi);
    out.p = f.p;
    out.flipDenominator = f.flipDenominator;
    out.ca3 = f.fixedPoint;
    if (out.ca3 && out.eigen2.proved) {
        out.ell0 = f.ell0;
        out.ca2 = out.ell0.lo > 0 || out.ell0.hi < 0;
        // CA4: -ln |phi_y| with outward rounding (log is faithful to 1 ulp; widen by 4 ulp of the result and of 1e-300)
        const double ylo = std::min(std::abs(f.phiY.lo), std::abs(f.phiY.hi)), yhi = std::max(std::abs(f.phiY.lo), std::abs(f.phiY.hi));
        if (f.phiY.lo <= 0 && f.phiY.hi >= 0) throw std::runtime_error("CA4: phi_y encloses 0");
        const auto widen = [](double x, int sgn) { for (int q = 0; q < 4; ++q) x = std::nextafter(x, sgn * 1e300); return x; };
        out.s0 = Interval(widen(-std::log(yhi), -1), widen(-std::log(ylo), 1));
        note << "s_0(F_c) in [" << out.s0.lo << ", " << out.s0.hi << "]; ";
        note << "p in [" << f.p.lo << ", " << f.p.hi << "], 1 - phi_x - phi_y in [" << f.flipDenominator.lo << ", " << f.flipDenominator.hi
             << "], phi_y in [" << f.phiY.lo << ", " << f.phiY.hi << "], l_0(v_2) in [" << out.ell0.lo << ", " << out.ell0.hi << "]";
    } else {
        note << (out.ca3 ? "" : "Krawczyk test for the fixed point failed; ") << (out.eigen2.proved ? "" : "eigenpair not certified");
    }
    out.note = note.str();
    out.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return out;
}

}  // namespace dynsyslab::core::connection
