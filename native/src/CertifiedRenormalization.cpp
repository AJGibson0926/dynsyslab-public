// Certified Feigenbaum fixed point, the derivative DR(g), its eigenpairs and the shifted solves (certify/Certificates.hpp).
// The fixed point is Lanford's theorem (Lanford 1982, Bull. Amer. Math. Soc. 6:427; Eckmann & Wittwer 1987, J. Stat.
// Phys. 46:455) redone in the weighted l1 space of RenormalizationBall.hpp; the eigenvalues lambda_j are the scaling
// fields computed by Christiansen, Cvitanovic & Rugh (1990, J. Phys. A 23:L713), here with interval enclosures.
#include "certify/FixedPointCache.hpp"
#include "certify/FixedPointCertificate.hpp"

#include "RenormalizationSeries.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace dynsyslab::core::certify {
namespace {

using namespace fixed_point_detail;

// B eta for a polynomial eta (interval coefficients), as a ball.
Ball applyOperator(const Operator& B, const std::vector<Interval>& eta) {
    const std::size_t L = B.column.size();
    Ball r(L);
    for (std::size_t j = 0; j < L; ++j) {
        if (eta[j].isZero()) continue;
        for (std::size_t i = 0; i < L; ++i) r.a[i] += eta[j] * at(B.column[j], i);
        r.err = addUp(r.err, mulUp(eta[j].mag(), B.column[j].err));
    }
    return r;
}
}  // namespace

Setup defaultSetup(std::size_t terms) { return defaultSetupOf<DD>(terms); }
double weightedNorm(const Setup& s, const Ball& x) { return s.A.D.norm(x); }

Matrix inverseOf(Matrix a) {
    const std::size_t n = a.size();
    Matrix r(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) { std::vector<double> e(n, 0.0); e[j] = 1; const auto x = solve(a, e); for (std::size_t i = 0; i < n; ++i) r[i][j] = x[i]; }
    return r;
}

Operator encloseDerivative(const Setup& s, const Ball& phiBall) { return encloseDerivativeOf(s, phiBall); }

FixedPoint certifyFixedPoint(const Setup& s) {
    return FixedPointCache::instance().get(s, [&] { return certifyFixedPointUncached(s); });
}

FixedPoint certifyFixedPointUncached(const Setup& s) {
    using namespace renormalization_series;
    // Start: the double-double fixed point in powers of z, phi(z) = (g(z) - 1)/z, re-expanded about z = c.
    const auto g = feigenbaumFixedPoint(32);
    std::vector<D> phi0(g.size() - 1);
    for (std::size_t n = 0; n + 1 < g.size(); ++n) phi0[n] = g[n + 1];
    std::vector<DD> phi(s.L, DD(0));
    for (std::size_t kk = 0; kk < s.L; ++kk) {
        D sum(0);
        for (std::size_t n = kk; n < phi0.size(); ++n) {
            D b(1); for (std::size_t i = 0; i < kk; ++i) b = b * D(double(n - i)) / D(double(i + 1));
            D p(1); for (std::size_t i = 0; i < n - kk; ++i) p = p * D(s.k.c);
            sum = sum + phi0[n] * b * p;
        }
        phi[kk] = sum;
    }
    return certifyFixedPointFrom(s, phi, 7);
}

FixedPoint certifyFixedPointFrom(const Setup& s, std::vector<DD> phi, int newtonSteps) { return certifyFixedPointOf<DD>(s, std::move(phi), newtonSteps); }

Eigenpair certifyEigenpair(const Setup& s, const Operator& B, double guess) {
    const std::size_t L = s.L;
    // Numerical eigenpair: inverse iteration at a slightly shifted guess, then Newton on the bordered system.
    std::vector<double> eta(L, 1.0);
    double mu = guess * (1 + 1e-7);
    for (int it = 0; it < 8; ++it) {
        Matrix S = B.mid; for (std::size_t i = 0; i < L; ++i) S[i][i] -= mu;
        auto w = solve(S, eta);
        double big = 0; for (double x : w) big = std::max(big, std::abs(x));
        for (auto& x : w) x /= big;
        eta = w;
    }
    {
        std::size_t p = 0; for (std::size_t i = 0; i < L; ++i) if (std::abs(eta[i]) > std::abs(eta[p])) p = i;
        const double n = eta[p]; for (auto& x : eta) x /= n;
        for (int it = 0; it < 6; ++it) {
            Matrix J(L + 1, std::vector<double>(L + 1, 0.0));
            std::vector<double> F(L + 1, 0.0);
            for (std::size_t i = 0; i < L; ++i) {
                for (std::size_t j = 0; j < L; ++j) { J[i][j] = B.mid[i][j] - (i == j ? mu : 0); F[i] += B.mid[i][j] * eta[j]; }
                F[i] -= mu * eta[i]; J[i][L] = -eta[i];
            }
            J[L][p] = 1;
            const auto d = solve(J, F);
            for (std::size_t i = 0; i < L; ++i) eta[i] -= d[i];
            mu -= d[L];
        }
    }
    std::size_t star = 0;
    for (std::size_t i = 0; i < L; ++i) if (std::abs(eta[i]) * s.A.D.weight(i) > std::abs(eta[star]) * s.A.D.weight(star)) star = i;
    { const double n = eta[star]; for (auto& x : eta) x /= n; }
    // DF at (eta, mu): [[B - mu, -eta], [e_star^T, 0]].
    Matrix J(L + 1, std::vector<double>(L + 1, 0.0));
    for (std::size_t i = 0; i < L; ++i) { for (std::size_t j = 0; j < L; ++j) J[i][j] = B.mid[i][j] - (i == j ? mu : 0); J[i][L] = -eta[i]; }
    J[L][star] = 1;
    const Matrix M = inverseOf(J);
    // Refinement in double-double: the residual with the midpoints of the enclosed columns, corrections from M.
    std::vector<DD> etaD(L); for (std::size_t i = 0; i < L; ++i) etaD[i] = DD(eta[i]);
    DD muD(mu);
    for (int it = 0; it < 4; ++it) {
        std::vector<DD> F(L + 1, DD(0));
        for (std::size_t j = 0; j < L; ++j) for (std::size_t i = 0; i < L; ++i) F[i] = F[i] + at(B.column[j], i).m * etaD[j];
        for (std::size_t i = 0; i < L; ++i) F[i] = F[i] - muD * etaD[i];
        std::vector<double> d(L + 1, 0.0);
        for (std::size_t i = 0; i <= L; ++i) for (std::size_t k = 0; k <= L; ++k) d[i] += M[i][k] * F[k].hi;
        for (std::size_t i = 0; i < L; ++i) if (i != star) etaD[i] = etaD[i] - DD(d[i]);
        muD = muD - DD(d[L]);
    }
    // Radii polynomial (Yamamoto 1998, SIAM J. Numer. Anal. 35:2004; Day, Lessard & Mischaikow 2007, SIAM J. Numer. Anal.
    // 45:1398) for F(eta, mu) = (B eta - mu eta, eta_star - 1) at x^ = (etaD, muD), with the norm max(||eta||, |mu|).
    // A is M on (eta_0..eta_{L-1}, mu) and -1/mu on the modes k >= L. normA bounds ||A v|| for every v with zero mu-part
    // (the error balls of Y and Z1 and the range of D^2 F), which is all it is used for.
    double rowEta = 0, rowMu = 0;   // operator norm on (eta, mu) with the norm max(||eta||, |mu|)
    { double ce = 0, cm = 0;
      for (std::size_t j = 0; j < L; ++j) {
          double a = 0; for (std::size_t i = 0; i < L; ++i) a = addUp(a, mulUp(std::abs(M[i][j]), s.A.D.weight(i)));
          ce = std::max(ce, up(a / s.A.D.weightLow(j)));
          cm = std::max(cm, up(std::abs(M[L][j]) / s.A.D.weightLow(j)));
      }
      double a = 0; for (std::size_t i = 0; i < L; ++i) a = addUp(a, mulUp(std::abs(M[i][L]), s.A.D.weight(i)));
      rowEta = addUp(ce, a); rowMu = addUp(cm, std::abs(M[L][L])); }
    const double normA = std::max({rowEta, rowMu, up(1 / std::abs(mu))});
    const auto outNorm = [&](const std::vector<Interval>& y) { return std::max(polyNorm(s, y, L), y[L].mag()); };
    std::vector<Interval> etaI(L); for (std::size_t i = 0; i < L; ++i) etaI[i] = Interval(etaD[i]);
    const Ball Beta = applyOperator(B, etaI);
    std::vector<Interval> f(L + 1, Interval(0));
    for (std::size_t i = 0; i < L; ++i) f[i] = at(Beta, i) - Interval(muD) * etaI[i];
    const double Y = addUp(outNorm(applyMatrix(M, f)), mulUp(normA, Beta.err));
    double Z1 = 0;
    for (std::size_t j = 0; j < L; ++j) {
        std::vector<Interval> v(L + 1, Interval(0));
        for (std::size_t i = 0; i < L; ++i) v[i] = at(B.column[j], i) - (i == j ? Interval(muD) : Interval(0));
        v[L] = Interval(double(j == star));
        auto y = applyMatrix(M, v);
        for (std::size_t i = 0; i <= L; ++i) y[i] = Interval(double(i == j)) - y[i];
        Z1 = std::max(Z1, up(addUp(outNorm(y), mulUp(normA, B.column[j].err)) / s.A.D.weightLow(j)));
    }
    // Columns k >= L: DF e_k = B e_k - muD e_k and A e_k = -e_k / mu, so (I - A DF) e_k = (1 - muD / mu) e_k - A B e_k.
    // Its norm over ||e_k|| is at most |muD - mu| / |mu| + normA tail: the first term is there because the center muD
    // (double-double) is not the double mu that defines A on the high modes.
    const double shift = up((Interval(muD) - Interval(mu)).mag() / numerics::roundDown(std::abs(mu)));
    Z1 = std::max(Z1, addUp(shift, mulUp(normA, B.tail)));
    // The mu column, added: the norm on (eta, mu) is max(||eta||, |mu|), so the two blocks of columns add.
    { std::vector<Interval> v(L + 1, Interval(0)); for (std::size_t i = 0; i < L; ++i) v[i] = -etaI[i];
      auto y = applyMatrix(M, v); for (std::size_t i = 0; i <= L; ++i) y[i] = Interval(double(i == L)) - y[i];
      Z1 = addUp(Z1, outNorm(y)); }
    // DF(x) - DF(x^) maps (h, t) to (-(mu - muD) h - t (eta - etaD), 0), of norm <= 2 r ||(h, t)|| on the ball of radius r;
    // A sees only an eta-part there, for which normA bounds it.
    const double Z2 = mulUp(2, normA);
    const double disc = (1 - Z1) * (1 - Z1) - 4 * Z2 * Y;
    if (!(Z1 < 1 && disc > 0)) throw std::runtime_error("certified eigenpair: no contraction near " + std::to_string(guess) + " mu " + std::to_string(mu) + " Y " + std::to_string(Y) + " Z1 " + std::to_string(Z1) + " Z2 " + std::to_string(Z2) + " tail " + std::to_string(B.tail) + " normA " + std::to_string(normA));
    double r = up(1.01 * (1 - Z1 - std::sqrt(disc)) / (2 * Z2));
    r = std::max(r, up(1.01 * Y / (1 - Z1)));
    if (!(addUp(Y, addUp(mulUp(Z1, r), mulUp(Z2, mulUp(r, r)))) < r)) throw std::runtime_error("certified eigenpair: radius check failed");
    Eigenpair out;
    out.mu = Interval(muD, r);
    out.vector = pointBall(etaD); out.vector.err = r;
    out.radius = r;
    out.Y = Y; out.Z1 = Z1; out.Z2 = Z2;
    return out;
}

Solve solveShifted(const Setup& s, const Operator& B, Interval mu, const Ball& b) {
    const std::size_t L = s.L;
    const double m = mu.mid();
    Matrix S = B.mid; for (std::size_t i = 0; i < L; ++i) S[i][i] -= m;
    if (b.a.size() > L) throw std::logic_error("certified solve: the right-hand side has coefficients beyond L");
    const Matrix M = inverseOf(S);
    const double normA = std::max(operatorNorm(s, M, L), up(1 / std::abs(m)));
    std::vector<DD> x(L, DD(0));
    std::vector<Interval> xi(L, Interval(0)), res(L);
    Ball Bx(L);
    for (int it = 0; it < 4; ++it) {   // iterative refinement in double-double
        Bx = applyOperator(B, xi);
        for (std::size_t i = 0; i < L; ++i) res[i] = at(b, i) - (at(Bx, i) - mu * xi[i]);
        for (std::size_t i = 0; i < L; ++i) { double d = 0; for (std::size_t j = 0; j < L; ++j) d += M[i][j] * res[j].m.hi; x[i] = x[i] + DD(d); }
        for (std::size_t i = 0; i < L; ++i) xi[i] = Interval(x[i]);
    }
    Bx = applyOperator(B, xi);
    for (std::size_t i = 0; i < L; ++i) res[i] = at(b, i) - (at(Bx, i) - mu * xi[i]);
    const double resErr = addUp(b.err, Bx.err);
    // Columns k >= L: (I - A (B - mu)) e_k = (1 - mu / m) e_k - A B e_k with A = -1/m there; |mu - m| in interval arithmetic.
    double Z = addUp(up((mu - Interval(m)).mag() / numerics::roundDown(std::abs(m))), mulUp(normA, B.tail));
    for (std::size_t j = 0; j < L; ++j) {
        std::vector<Interval> v(L);
        for (std::size_t i = 0; i < L; ++i) v[i] = at(B.column[j], i) - (i == j ? mu : Interval(0));
        auto y = applyMatrix(M, v);
        for (std::size_t i = 0; i < L; ++i) y[i] = Interval(double(i == j)) - y[i];
        Z = std::max(Z, up(addUp(polyNorm(s, y, L), mulUp(normA, B.column[j].err)) / s.A.D.weightLow(j)));
    }
    if (!(Z < 1)) throw std::runtime_error("certified solve: DPhi - mu not shown invertible (Z = " + std::to_string(Z) + ")");
    const double err = up(addUp(polyNorm(s, applyMatrix(M, res), L), mulUp(normA, resErr)) / numerics::roundDown(1 - Z));
    Solve out;
    out.x = pointBall(x);
    out.x.err = err;
    out.Z = Z;
    return out;
}

}  // namespace dynsyslab::core::certify
