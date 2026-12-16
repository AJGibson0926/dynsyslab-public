// Certified Feigenbaum fixed point, the derivative DR(g), its eigenpairs and the shifted solves (certify/Certificates.hpp).
// The fixed point is Lanford's theorem (Lanford 1982, Bull. Amer. Math. Soc. 6:427; Eckmann & Wittwer 1987, J. Stat.
// Phys. 46:455) redone in the weighted l1 space of RenormalizationBall.hpp; the eigenvalues lambda_j are the scaling
// fields computed by Christiansen, Cvitanovic & Rugh (1990, J. Phys. A 23:L713), here with interval enclosures.
#include "certify/Certificates.hpp"

#include "RenormalizationSeries.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace dynsyslab::core::certify {
namespace {

const Layout& single() { static const Layout l(0, 0, 0); return l; }
const Layout& dual() { static const Layout l(1, 0, 1); return l; }

Interval at(const Ball& b, std::size_t i) { return i < b.a.size() ? b.a[i] : Interval(0); }

Ball valueOf(const Setup& s, const Ball& phi, PhiNorms* norms = nullptr) {
    Element x(&single()); x.c[0] = phi;
    return phiMap(s.A, x, s.k, norms).c[0];
}
Ball directional(const Setup& s, const Ball& phi, const Ball& eta) {
    Element x(&dual()); x.c[0] = phi; x.c[1] = eta;
    return phiMap(s.A, x, s.k).c[1];
}
Ball unit(std::size_t L, std::size_t k) { Ball e(L); e.a[k] = Interval(1); return e; }
Ball pointBall(const std::vector<DD>& x) { Ball b(x.size()); for (std::size_t i = 0; i < x.size(); ++i) b.a[i] = Interval(x[i]); return b; }
std::vector<DD> mids(const Ball& b, std::size_t L) { std::vector<DD> r(L); for (std::size_t i = 0; i < L; ++i) r[i] = at(b, i).m; return r; }
std::vector<double> toDoubles(const std::vector<DD>& x) { std::vector<double> r(x.size()); for (std::size_t i = 0; i < x.size(); ++i) r[i] = x[i].hi + x[i].lo; return r; }

// ||M||: weighted l1 operator norm of a point matrix on the first L coefficients.
double operatorNorm(const Setup& s, const Matrix& M, std::size_t L) {
    double best = 0;
    for (std::size_t j = 0; j < L; ++j) {
        double col = 0;
        for (std::size_t i = 0; i < L; ++i) col = addUp(col, mulUp(std::abs(M[i][j]), s.A.D.weight(i)));
        best = std::max(best, up(col / s.A.D.weightLow(j)));
    }
    return best;
}
std::vector<Interval> applyMatrix(const Matrix& M, const std::vector<Interval>& v) {
    std::vector<Interval> r(M.size(), Interval(0));
    for (std::size_t i = 0; i < M.size(); ++i) for (std::size_t j = 0; j < v.size(); ++j) r[i] += Interval(M[i][j]) * v[j];
    return r;
}
double polyNorm(const Setup& s, const std::vector<Interval>& v, std::size_t L) {
    double t = 0;
    for (std::size_t i = 0; i < L; ++i) t = addUp(t, mulUp(v[i].mag(), s.A.D.weight(i)));
    return t;
}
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
std::vector<double> solve(Matrix a, std::vector<double> b) {
    const std::size_t n = b.size();
    for (std::size_t i = 0; i < n; ++i) {
        std::size_t p = i;
        for (std::size_t k = i; k < n; ++k) if (std::abs(a[k][i]) > std::abs(a[p][i])) p = k;
        std::swap(a[i], a[p]); std::swap(b[i], b[p]);
        for (std::size_t k = i + 1; k < n; ++k) {
            const double f = a[k][i] / a[i][i];
            for (std::size_t j = i; j < n; ++j) a[k][j] -= f * a[i][j];
            b[k] -= f * b[i];
        }
    }
    for (std::size_t i = n; i-- > 0;) { for (std::size_t j = i + 1; j < n; ++j) b[i] -= a[i][j] * b[j]; b[i] /= a[i][i]; }
    return b;
}

}  // namespace

Setup defaultSetup(std::size_t terms) {
    Setup s;
    s.L = terms;
    s.A.D.rho = 1.5;
    s.A.D.length = terms + 1;
    s.k.c = 0.7;
    return s;
}
double weightedNorm(const Setup& s, const Ball& x) { return s.A.D.norm(x); }

Matrix inverseOf(Matrix a) {
    const std::size_t n = a.size();
    Matrix r(n, std::vector<double>(n, 0.0));
    for (std::size_t j = 0; j < n; ++j) { std::vector<double> e(n, 0.0); e[j] = 1; const auto x = solve(a, e); for (std::size_t i = 0; i < n; ++i) r[i][j] = x[i]; }
    return r;
}

Operator encloseDerivative(const Setup& s, const Ball& phiBall) {
    Operator B;
    for (std::size_t k = 0; k < s.L; ++k) {
        Ball col = directional(s, phiBall, unit(s.L, k));
        // The certificates read coefficients 0..L-1 only; any higher one goes into the error ball.
        for (std::size_t i = s.L; i < col.a.size(); ++i) col.err = addUp(col.err, mulUp(col.a[i].mag(), s.A.D.weight(i)));
        if (col.a.size() > s.L) col.a.resize(s.L);
        B.column.push_back(std::move(col));
    }
    PhiNorms n;
    (void)valueOf(s, phiBall, &n);
    // derivativeBound(.., L) bounds ||DPhi w^L|| / rho^L. Its factors (|1 - c| / rho)^k, (inner / rho)^k and (h / rho)^k
    // decrease in k when those ratios are at most 1, and then the bound at k = L is the sup over all k >= L.
    if (!(std::abs(1 - s.k.c) <= s.A.D.rho && n.inner <= s.A.D.rho && n.h <= s.A.D.rho))
        throw std::runtime_error("certified derivative: the high-mode bound at k = L does not cover k > L");
    B.tail = derivativeBound(n, s.k, s.A.D.rho, int(s.L));
    B.mid.assign(s.L, std::vector<double>(s.L, 0.0));
    for (std::size_t i = 0; i < s.L; ++i) for (std::size_t j = 0; j < s.L; ++j) B.mid[i][j] = at(B.column[j], i).mid();
    return B;
}

FixedPoint certifyFixedPoint(const Setup& s) {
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
    for (int it = 0; it < 7; ++it) {   // Newton in phi-space (refinement in double-double)
        const Ball f = valueOf(s, pointBall(phi));
        const Operator B = encloseDerivative(s, pointBall(phi));
        Matrix J(s.L, std::vector<double>(s.L));
        std::vector<double> rhs(s.L);
        for (std::size_t i = 0; i < s.L; ++i) { for (std::size_t j = 0; j < s.L; ++j) J[i][j] = (i == j) - B.mid[i][j]; rhs[i] = (phi[i] - at(f, i).m).hi; }
        const auto d = solve(J, rhs);
        for (std::size_t i = 0; i < s.L; ++i) phi[i] = phi[i] - DD(d[i]);
    }
    const Ball center = pointBall(phi);
    const Operator B0 = encloseDerivative(s, center);
    Matrix J(s.L, std::vector<double>(s.L));
    for (std::size_t i = 0; i < s.L; ++i) for (std::size_t j = 0; j < s.L; ++j) J[i][j] = (i == j) - B0.mid[i][j];
    const Matrix M = inverseOf(J);
    const double normA = std::max(operatorNorm(s, M, s.L), 1.0);
    const Ball f = s.A.D.sub(center, valueOf(s, center));
    if (f.a.size() > s.L) throw std::logic_error("certified fixed point: the residual has coefficients beyond L");
    std::vector<Interval> fp(s.L); for (std::size_t i = 0; i < s.L; ++i) fp[i] = at(f, i);
    const double Y = addUp(polyNorm(s, applyMatrix(M, fp), s.L), mulUp(normA, f.err));
    double r = std::max(1e-300, 4 * Y);
    for (int attempt = 0; attempt < 6; ++attempt) {
        Ball ball = center; ball.err = r;
        const Operator B = encloseDerivative(s, ball);
        double Z = mulUp(normA, B.tail);
        for (std::size_t kk = 0; kk < s.L; ++kk) {
            std::vector<Interval> v(s.L);
            for (std::size_t i = 0; i < s.L; ++i) v[i] = Interval(double(i == kk)) - at(B.column[kk], i);
            auto y = applyMatrix(M, v);
            for (std::size_t i = 0; i < s.L; ++i) y[i] = Interval(double(i == kk)) - y[i];
            const double col = addUp(polyNorm(s, y, s.L), mulUp(normA, B.column[kk].err));
            Z = std::max(Z, up(col / s.A.D.weightLow(kk)));
        }
        if (Z < 1 && addUp(Y, mulUp(Z, r)) < r) { Ball out = center; out.err = r; return {out, r, Y, Z}; }
        if (!(Z < 1)) throw std::runtime_error("certified fixed point: no contraction (Z = " + std::to_string(Z) + ")");
        r = up(2 * Y / (1 - Z));
    }
    throw std::runtime_error("certified fixed point: radius not found");
}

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
