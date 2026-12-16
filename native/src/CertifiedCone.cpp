// Hypothesis H1 of PLANAR_QUANTITATIVE.md: a Lanford-type cone certificate for the period-doubling operator R f(x) =
// f(f(s x)) / s, s = f(1), on normalized maps that need not be even (f(0) = 1, f'(0) = 0), uniformly on a ball about the
// Feigenbaum fixed point g. Lanford (1982, Bull. Amer. Math. Soc. 6:427, section 3) proved the cone estimate for even maps;
// Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565) describe the ball arithmetic; the planar step that consumes H1 is that of
// de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611, Theorem 4.1). The bounds are enclosures in the style of the
// radii-polynomial method (van den Berg & Lessard 2015, Notices AMS 62:1057): the derivative is enclosed over the whole ball
// by ball arithmetic, so DR(f) - DR(g) is controlled without a separate second-derivative estimate.
//
// Coordinates. f(x) = A(x^2) + x B(x^2), A = 1 + z phi, B = z beta, with phi, beta in the weighted l1 space of the disk
// |z - c| <= rho (certify/PairSeries.hpp). Tangent vectors h = z hphi(z) + x z hbeta(z) have the plain norm
//     N0(h) = kappaPhi ||hphi|| + kappaBeta ||hbeta||,  kappaPhi = c + rho,  kappaBeta = R (c + rho),
// which bounds sup_D |h|. The derivative (Proposition Q3 for general f):
//     DR(f) h = [h(y) + f'(y) (h(s x) + f'(s x) x h(1))] / s - R f h(1) / s,   y = f(s x).
// In N0 the stable block has norm about 1. The adapted norm N uses the coordinates y = M h_f of the first L modes of hphi and
// hbeta (h_f), M = T^-1 numerically, T = [v_1 v_2 v_3 | (I - V W^T) e_j]: the three leading eigenvectors of the truncated
// DR(g) (delta, 1/alpha, 1/alpha^2) and the unit vectors with the spectral part removed. N(h) = sum_j omega_j |y_j| + N0(tail),
// omega_j = N0(T e_j). The unstable direction is v = M^-1 e_0 / omega_0 and the complement E = {y_0 = 0}; both projections
// have norm 1 in N. Comparison: sup_D |h| <= c1 N(h) and N(h) <= cM N0(h).
#include "certify/Certificates.hpp"
#include "certify/PairSeries.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::certify {
namespace {

Interval at(const Ball& b, std::size_t i) { return i < b.a.size() ? b.a[i] : Interval(0); }

std::vector<double> solveDense(Matrix a, std::vector<double> b) {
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

// Everything about f that DR(f) h needs, enclosed over the ball of f.
struct Prepared {
    Interval s, invS;
    Ball q, s2z, A, B;   // q = s^2 z - c (a value of w), s2z = s^2 z
    Pair y, Y, Rf, fpY, fpSx;
    double nY{}, ny{}, rY{}, rq{}, ns2z{}, nFpY{}, nFpSx{}, nRf{}, sLow{}, sMag{};
};

Prepared prepare(const Setup& st, const PairDisk& P, const MapPair& f) {
    const Disk& D = P.D;
    const double c = st.k.c;
    Prepared p;
    const Ball z = P.zBall();
    p.A = D.add(D.constant(Interval(1)), D.mul(z, f.phi));
    p.B = D.mul(z, f.beta);
    const Interval w1(1 - c);   // z = 1 (exact: Sterbenz)
    p.s = D.eval(p.A, w1) + D.eval(p.B, w1);
    p.invS = Interval(1) / p.s;
    const Interval s2 = p.s * p.s;
    p.q = Ball(2); p.q.a[0] = s2 * Interval(c) - Interval(c); p.q.a[1] = s2;
    p.s2z = D.add(p.q, D.constant(Interval(c)));
    const Ball aq = D.compose(p.A, p.q), bq = D.compose(p.B, p.q);
    p.y = Pair(aq, D.scale(bq, p.s));
    p.Y = P.mul(p.y, p.y);
    const Pair AY = P.compose(p.A, p.Y), BY = P.compose(p.B, p.Y);
    const Pair dAY = P.compose(p.A, p.Y, true), dBY = P.compose(p.B, p.Y, true);
    p.Rf = P.scale(P.add(AY, P.mul(p.y, BY)), p.invS);
    // f'(x) = B(x^2) + 2 x^2 B'(x^2) + 2 x A'(x^2)
    p.fpY = P.add(BY, P.scale(P.add(P.mul(p.Y, dBY), P.mul(p.y, dAY)), Interval(2)));
    const Ball dAq = D.composeDerivative(p.A, p.q), dBq = D.composeDerivative(p.B, p.q);
    p.fpSx = Pair(D.add(bq, D.scale(D.mul(p.s2z, dBq), Interval(2))), D.scale(dAq, Interval(2) * p.s));
    Pair Ym = p.Y; Ym.e = D.sub(Ym.e, D.constant(Interval(c)));
    p.nY = P.norm(p.Y); p.ny = P.norm(p.y); p.rY = P.norm(Ym); p.rq = D.norm(p.q); p.ns2z = D.norm(p.s2z);
    p.nFpY = P.norm(p.fpY); p.nFpSx = P.norm(p.fpSx); p.nRf = P.norm(p.Rf);
    p.sMag = p.s.mag();
    p.sLow = numerics::roundDown(numerics::roundDown(std::abs(p.s.mid()) * (1 - 1e-15)) - p.s.r);
    if (!(p.sLow > 0)) throw std::runtime_error("cone certificate: s not bounded away from 0");
    return p;
}

Ball exactBall(const std::vector<double>& x) { Ball b(x.size()); for (std::size_t i = 0; i < x.size(); ++i) b.a[i] = Interval(x[i]); return b; }

void truncate(Ball& b, std::size_t L, const Disk& D) {
    for (std::size_t i = L; i < b.a.size(); ++i) b.err = addUp(b.err, mulUp(b.a[i].mag(), D.weight(i)));
    if (b.a.size() > L) b.a.resize(L);
}

MapPair applyDerivative(const Setup& st, const PairDisk& P, const Prepared& p, const std::vector<double>& hPhi,
                        const std::vector<double>& hBeta) {
    const Disk& D = P.D;
    const Ball hp = exactBall(hPhi), hb = exactBall(hBeta);
    const Pair hY = P.mul(p.Y, P.add(P.compose(hp, p.Y), P.mul(p.y, P.compose(hb, p.Y))));
    const Pair hSx(D.mul(p.s2z, D.compose(hp, p.q)), D.scale(D.mul(p.s2z, D.compose(hb, p.q)), p.s));
    const Interval w1(1 - st.k.c);
    const Interval h1 = D.eval(hp, w1) + D.eval(hb, w1);
    const Pair inner = P.add(hSx, P.scale(P.mul(p.fpSx, P.x()), h1));
    const Pair out = P.sub(P.scale(P.add(hY, P.mul(p.fpY, inner)), p.invS), P.scale(p.Rf, h1 * p.invS));
    MapPair r{D.divideByRoot(out.e, st.k.c), D.divideByRoot(out.o, st.k.c)};
    truncate(r.phi, st.L, D); truncate(r.beta, st.L, D);
    return r;
}

// sup over modes k >= k0 (phi-modes hphi = w^k and beta-modes hbeta = w^k) of N0(DR(f) e_k) / N0(e_k), from the norms of the
// prepared quantities: h(y) = Y (Y - c)^k or y Y (Y - c)^k, h(s x) = s^2 z q^k or s x s^2 z q^k, |h(1)| = |1 - c|^k, and
// N0 of (E / z, O / z) is at most max(kappaPhi, kappaBeta / R) ||(E, O)|| / (rho - c). Each term carries (r / rho)^k with
// r <= rho, so the supremum is at k = k0.
double modeBound(const Setup& st, const PairDisk& P, const Prepared& p, double kPhi, double kBeta, std::size_t k0) {
    const double rho = st.A.D.rho, c = st.k.c, a1 = std::abs(1 - c);
    if (!(p.rY <= rho && p.rq <= rho && a1 <= rho)) throw std::runtime_error("cone certificate: mode bound needs r <= rho");
    double pY = 1, pq = 1, p1 = 1, w = 1;
    for (std::size_t i = 0; i < k0; ++i) { pY = mulUp(pY, p.rY); pq = mulUp(pq, p.rq); p1 = mulUp(p1, a1); w = numerics::roundDown(w * rho); }
    const double outFactor = up(std::max(kPhi, up(kBeta / P.R)) / numerics::roundDown(rho - c));
    const auto bound = [&](double hy, double hsx, double kMode) {
        double t = addUp(hsx, mulUp(mulUp(p.nFpSx, P.R), p1));
        t = addUp(addUp(hy, mulUp(p.nFpY, t)), mulUp(p.nRf, p1));
        t = up(t / p.sLow);
        return up(mulUp(outFactor, t) / numerics::roundDown(kMode * w));
    };
    const double phiMode = bound(mulUp(p.nY, pY), mulUp(p.ns2z, pq), numerics::roundDown(kPhi));
    const double betaMode = bound(mulUp(mulUp(p.ny, p.nY), pY), mulUp(mulUp(mulUp(p.sMag, P.R), p.ns2z), pq), numerics::roundDown(kBeta));
    return std::max(phiMode, betaMode);
}

std::vector<double> eigenvector(const Matrix& J, double shift, bool transpose) {
    const std::size_t n = J.size();
    Matrix S(n, std::vector<double>(n));
    for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) S[i][j] = (transpose ? J[j][i] : J[i][j]) - (i == j ? shift : 0);
    std::vector<double> v(n, 1.0);
    for (int it = 0; it < 12; ++it) {
        v = solveDense(S, v);
        double big = 0; for (double x : v) big = std::max(big, std::abs(x));
        for (auto& x : v) x /= big;
    }
    return v;
}

}  // namespace

MapPair renormalizePair(const Setup& st, const MapPair& f) {
    const PairDisk P(st.A.D, st.k.c);
    const Prepared p = prepare(st, P, f);
    // R f = (A(Y) + y B(Y)) / s; phi_new = (E - 1) / z, beta_new = O / z (R f(0) = 1 and (R f)'(0) = 0 exactly).
    MapPair r{P.D.divideByRoot(P.D.sub(p.Rf.e, P.D.constant(Interval(1))), st.k.c), P.D.divideByRoot(p.Rf.o, st.k.c)};
    truncate(r.phi, st.L, P.D); truncate(r.beta, st.L, P.D);
    return r;
}

MapPair renormalizePairDerivative(const Setup& st, const MapPair& f, const std::vector<double>& hPhi, const std::vector<double>& hBeta) {
    const PairDisk P(st.A.D, st.k.c);
    return applyDerivative(st, P, prepare(st, P, f), hPhi, hBeta);
}

ConeCertificate certifyCone(const Setup& st, const Ball& phiG, double r1) {
    const std::size_t L = st.L, n = 2 * L;
    const Disk& D = st.A.D;
    const PairDisk P(D, st.k.c);
    ConeCertificate out;
    out.L = L; out.r1 = r1; out.R = P.R;
    const double kPhi = up(st.k.c + D.rho), kBeta = up(P.R * kPhi);
    out.kappaPhi = kPhi; out.kappaBeta = kBeta;
    std::vector<double> w0(n), w0Low(n);   // N0(e_i), upper and lower
    for (std::size_t i = 0; i < L; ++i) {
        w0[i] = mulUp(kPhi, D.weight(i)); w0[L + i] = mulUp(kBeta, D.weight(i));
        w0Low[i] = numerics::roundDown(kPhi * D.weightLow(i)); w0Low[L + i] = numerics::roundDown(kBeta * D.weightLow(i));
    }
    const auto unitDirection = [&](std::size_t j) {
        std::vector<double> a(L, 0.0), b(L, 0.0);
        (j < L ? a[j] : b[j - L]) = 1;
        return std::pair{a, b};
    };
    // 1. The truncated DR(g) in doubles and its three leading eigenvectors (numerical; they only choose the norm).
    MapPair g{phiG, Ball(L)};
    Matrix J(n, std::vector<double>(n));
    {
        const Prepared pg = prepare(st, P, g);
        for (std::size_t j = 0; j < n; ++j) {
            const auto [a, b] = unitDirection(j);
            const MapPair col = applyDerivative(st, P, pg, a, b);
            for (std::size_t i = 0; i < L; ++i) { J[i][j] = at(col.phi, i).mid(); J[L + i][j] = at(col.beta, i).mid(); }
        }
    }
    const double g1 = 1 + D.eval(phiG, Interval(1 - st.k.c)).mid();   // s = g(1) = 1 / alpha
    const double shifts[3] = {4.669201609102990 * (1 + 1e-9), g1 * (1 + 1e-9), g1 * g1 * (1 + 1e-9)};
    Matrix V(3), W(3);
    for (int k = 0; k < 3; ++k) { V[k] = eigenvector(J, shifts[k], false); W[k] = eigenvector(J, shifts[k], true); }
    for (int k = 0; k < 3; ++k) {   // Rayleigh quotient, for the report
        double num = 0, den = 0;
        for (std::size_t i = 0; i < n; ++i) { double Jv = 0; for (std::size_t j = 0; j < n; ++j) Jv += J[i][j] * V[k][j]; num += W[k][i] * Jv; den += W[k][i] * V[k][i]; }
        out.eigenvalues.push_back(num / den);
    }
    {   // biorthogonal: W_k . V_l = delta_kl
        Matrix G(3, std::vector<double>(3));
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) { double t = 0; for (std::size_t i = 0; i < n; ++i) t += W[a][i] * V[b][i]; G[a][b] = t; }
        const Matrix Gi = inverseOf(G);
        Matrix W2(3, std::vector<double>(n, 0.0));
        for (int k = 0; k < 3; ++k) for (int j = 0; j < 3; ++j) for (std::size_t i = 0; i < n; ++i) W2[k][i] += Gi[k][j] * W[j][i];
        W = W2;
    }
    std::vector<bool> dropped(n, false);
    for (int k = 0; k < 3; ++k) {
        std::size_t best = n;
        for (std::size_t j = 0; j < n; ++j) if (!dropped[j] && (best == n || std::abs(W[k][j]) / w0[j] > std::abs(W[k][best]) / w0[best])) best = j;
        dropped[best] = true;
    }
    Matrix T(n, std::vector<double>(n, 0.0));   // T[i][j]: column j
    {
        std::size_t col = 0;
        for (int k = 0; k < 3; ++k, ++col) {
            double nv = 0; for (std::size_t i = 0; i < n; ++i) nv += std::abs(V[k][i]) * w0[i];
            for (std::size_t i = 0; i < n; ++i) T[i][col] = V[k][i] / nv;
        }
        for (std::size_t j = 0; j < n; ++j) {
            if (dropped[j]) continue;
            for (std::size_t i = 0; i < n; ++i) {
                double t = i == j ? 1.0 : 0.0;
                for (int k = 0; k < 3; ++k) t -= V[k][i] * W[k][j];
                T[i][col] = t;
            }
            ++col;
        }
    }
    std::vector<double> omega(n);
    for (std::size_t j = 0; j < n; ++j) { double t = 0; for (std::size_t i = 0; i < n; ++i) t = addUp(t, mulUp(std::abs(T[i][j]), w0[i])); omega[j] = t; }
    const Matrix M = inverseOf(T);
    // 2. The adapted coordinates, rigorously: eps = ||I - M T||_omega, so M^-1 = T (M T)^-1 with ||(M T)^-1|| <= 1/(1 - eps).
    double eps = 0;
    for (std::size_t j = 0; j < n; ++j) {
        double colNorm = 0;
        for (std::size_t i = 0; i < n; ++i) {
            Interval t(i == j ? 1.0 : 0.0);
            for (std::size_t k = 0; k < n; ++k) t -= Interval(M[i][k]) * Interval(T[k][j]);
            colNorm = addUp(colNorm, mulUp(t.mag(), omega[i]));
        }
        eps = std::max(eps, up(colNorm / numerics::roundDown(omega[j])));
    }
    if (!(eps < 0.5)) throw std::runtime_error("cone certificate: adapted basis not invertible");
    out.epsilonT = eps;
    double cT = 0, cM = 0, row0 = 0;
    for (std::size_t j = 0; j < n; ++j) {
        double t = 0; for (std::size_t i = 0; i < n; ++i) t = addUp(t, mulUp(std::abs(T[i][j]), w0[i]));
        cT = std::max(cT, up(t / omega[j]));
        double m = 0; for (std::size_t i = 0; i < n; ++i) m = addUp(m, mulUp(std::abs(M[i][j]), omega[i]));
        cM = std::max(cM, up(m / w0Low[j]));
        row0 = std::max(row0, up(std::abs(M[0][j]) / w0Low[j]));
    }
    const double inv1e = up(1 / numerics::roundDown(1 - eps));
    out.c1 = std::max(1.0, mulUp(cT, inv1e));
    out.cM = std::max(1.0, cM);
    const double rowU = mulUp(omega[0], row0);   // |u-coordinate| <= rowU N0 for an N0-vector (u = omega_0 y_0)
    // 3. The ball: N(f - g) <= 2 r1 gives N0(f - g) <= 2 c1 r1, enclosed by phi- and beta-balls.
    const double rad = mulUp(mulUp(2, out.c1), r1);
    MapPair f{phiG, Ball(L)};
    f.phi.err = addUp(f.phi.err, up(rad / numerics::roundDown(kPhi)));
    f.beta.err = up(rad / numerics::roundDown(kBeta));
    const Prepared p = prepare(st, P, f);
    out.rY = p.rY;
    out.operatorBound = modeBound(st, P, p, kPhi, kBeta, 0);   // >= ||DR(f)||_{N0}
    out.tail = modeBound(st, P, p, kPhi, kBeta, L);
    // 4. The columns DR(f) M^-1 e_j = DR(f) T e_j + DR(f) T ((M T)^-1 - I) e_j, the second of N0 norm
    //    <= operatorBound cT omega_j eps / (1 - eps).
    double mu = 0, beta = 0, gamma = 0, theta = 0, spread = 0;
    const double shiftFactor = mulUp(mulUp(out.operatorBound, cT), mulUp(eps, inv1e));
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> a(L), b(L);
        for (std::size_t i = 0; i < L; ++i) { a[i] = T[i][j]; b[i] = T[L + i][j]; }
        const MapPair col = applyDerivative(st, P, p, a, b);
        std::vector<Interval> x(n);
        for (std::size_t i = 0; i < L; ++i) { x[i] = at(col.phi, i); x[L + i] = at(col.beta, i); }
        double errN0 = addUp(mulUp(kPhi, col.phi.err), mulUp(kBeta, col.beta.err));
        errN0 = addUp(errN0, mulUp(shiftFactor, omega[j]));
        double sPart = mulUp(out.cM, errN0), sRad = sPart;
        Interval u(0);
        for (std::size_t i = 0; i < n; ++i) {
            Interval yi(0);
            for (std::size_t k = 0; k < n; ++k) if (!x[k].isZero()) yi += Interval(M[i][k]) * x[k];
            if (i == 0) u = yi * Interval(omega[0]);
            else { sPart = addUp(sPart, mulUp(omega[i], yi.mag())); sRad = addUp(sRad, mulUp(omega[i], yi.r)); }
        }
        u.r = up(u.r + mulUp(rowU, errN0));
        spread = std::max(spread, up(addUp(sRad, u.r) / omega[j]));
        if (j == 0) { mu = (u / Interval(omega[0])).lower(); gamma = up(sPart / omega[0]); }   // v = M^-1 e_0 / omega_0
        else { beta = std::max(beta, up(u.mag() / omega[j])); theta = std::max(theta, up(sPart / omega[j])); }
    }
    // Columns k >= L (E contains them: y_0 sees only the first L modes): N0(DR e_k) <= tail N0(e_k).
    beta = std::max(beta, mulUp(mulUp(rowU, out.tail), 1.0));
    theta = std::max(theta, mulUp(out.cM, out.tail));
    out.mu = mu; out.beta = beta; out.gamma = gamma; out.theta = theta; out.spread = spread;
    const double mb = numerics::roundDown(mu - beta);
    out.Omega = std::min({numerics::roundDown(mb - up(gamma + theta)), numerics::roundDown(1 - up(gamma + theta)), numerics::roundDown(mb - 1)});
    return out;
}

}  // namespace dynsyslab::core::certify
