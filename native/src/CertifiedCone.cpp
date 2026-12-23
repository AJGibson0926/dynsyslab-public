// Hypothesis H1 of PLANAR_QUANTITATIVE.md: a Lanford-type cone certificate for the period-doubling operator R f(x) =
// f(f(s x)) / s, s = f(1), on normalized maps that need not be even (f(0) = 1, f'(0) = 0), uniformly on a box about the
// Feigenbaum fixed point g. Lanford (1982, Bull. Amer. Math. Soc. 6:427, section 3) proved the cone estimate for even maps;
// Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565) describe the ball arithmetic; the planar step that consumes H1 is that of
// de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611, Theorem 4.1). The bounds are enclosures in the style of the
// radii-polynomial method (van den Berg & Lessard 2015, Notices AMS 62:1057).
//
// Coordinates. f(x) = A(x^2) + x B(x^2), A = 1 + z phi, B = z beta, with phi, beta in the weighted l1 space of the disk
// |z - c| <= rho (certify/PairSeries.hpp). Tangent vectors h = z hphi(z) + x z hbeta(z) have the plain norm
//     N0(h) = kappaPhi ||hphi|| + kappaBeta ||hbeta||,  kappaPhi = c + rho,  kappaBeta = R (c + rho),
// which bounds sup_D |h|. The derivative (Proposition Q3 for general f):
//     DR(f) h = [h(y) + f'(y) (h(s x) + f'(s x) x h(1))] / s - R f h(1) / s,   y = f(s x).
// In N0 the stable block has norm about 1. The adapted norm N uses the coordinates y = M h_f of the first L modes of hphi and
// hbeta (h_f), M = T^-1 numerically, T = [v_1 v_2 v_3 | (I - V W^T) e_j]: the three leading eigenvectors of the truncated
// DR(g) (delta, 1/alpha, 1/alpha^2) and the unit vectors with the spectral part removed. N(h) = sum_j omega_j |y_j| +
// Lambda N0(tail), omega_j = N0(T e_j), Lambda >= 1 the weight of the modes beyond L. The unstable direction is
// v = M^-1 e_0 / omega_0 and the complement E = {y_0 = 0}; both projections have norm 1 in N. Comparison: sup_D |h| <= c1 N(h)
// and N(h) <= cM N0(h), cM = max(cM,head, Lambda).
//
// The box. f = g + u v + w, |u| <= r1, w in E, N(w) <= r1. Each column is enclosed in the mean-value (centred) form
//     DR(f) h = DR(g) h + int_0^1 D^2R(g + t (f - g))[u v + w, h] dt,
// with DR(g) h enclosed at the certified g and D^2R enclosed over the whole box (CertifiedConeSecond.cpp): the box enters only
// through r1 times second-derivative norms, so the enclosure widens at the rate of the true D^2R and not at the rate of the
// ball arithmetic's overestimate of DR over the box (centred form: Moore 1966, Interval Analysis; Neumaier 1990, Interval
// Methods for Systems of Equations, section 2.3).
#include "certify/ConeInternals.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::certify {
namespace cone {

void truncate(Ball& b, std::size_t L, const Disk& D) {
    for (std::size_t i = L; i < b.a.size(); ++i) b.err = addUp(b.err, mulUp(b.a[i].mag(), D.weight(i)));
    if (b.a.size() > L) b.a.resize(L);
}

Prepared prepare(const Setup& st, const PairDisk& P, const MapPair& f, bool withSecond) {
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
    p.aq = D.compose(p.A, p.q); p.bq = D.compose(p.B, p.q);
    p.y = Pair(p.aq, D.scale(p.bq, p.s));
    p.Y = P.mul(p.y, p.y);
    p.AY = P.compose(p.A, p.Y); p.BY = P.compose(p.B, p.Y);
    p.dAY = P.compose(p.A, p.Y, true); p.dBY = P.compose(p.B, p.Y, true);
    p.Rf = P.scale(P.add(p.AY, P.mul(p.y, p.BY)), p.invS);
    // f'(x) = B(x^2) + 2 x^2 B'(x^2) + 2 x A'(x^2)
    p.fpY = P.add(p.BY, P.scale(P.add(P.mul(p.Y, p.dBY), P.mul(p.y, p.dAY)), Interval(2)));
    p.dAq = D.composeDerivative(p.A, p.q); p.dBq = D.composeDerivative(p.B, p.q);
    p.fpSx = Pair(D.add(p.bq, D.scale(D.mul(p.s2z, p.dBq), Interval(2))), D.scale(p.dAq, Interval(2) * p.s));
    if (withSecond) {
        p.d2Aq = composeK(D, p.A, p.q, 2); p.d2Bq = composeK(D, p.B, p.q, 2);
        p.d2AY = composeK(P, p.A, p.Y, 2); p.d2BY = composeK(P, p.B, p.Y, 2);
    }
    Pair Ym = p.Y; Ym.e = D.sub(Ym.e, D.constant(Interval(c)));
    p.nY = P.norm(p.Y); p.ny = P.norm(p.y); p.rY = P.norm(Ym); p.rq = D.norm(p.q); p.ns2z = D.norm(p.s2z);
    p.nFpY = P.norm(p.fpY); p.nFpSx = P.norm(p.fpSx); p.nRf = P.norm(p.Rf);
    p.sMag = p.s.mag();
    p.sLow = numerics::roundDown(numerics::roundDown(std::abs(p.s.mid()) * (1 - 1e-15)) - p.s.r);
    if (!(p.sLow > 0)) throw std::runtime_error("cone certificate: s not bounded away from 0");
    return p;
}

MapPair applyDerivative(const Setup& st, const PairDisk& P, const Prepared& p, const std::vector<double>& hPhi,
                        const std::vector<double>& hBeta) {
    const Column h = prepareColumn(st, P, p, hPhi, hBeta);
    const Pair out = P.sub(P.scale(h.num, p.invS), P.scale(p.Rf, h.h1 * p.invS));
    MapPair r{P.D.divideByRoot(out.e, st.k.c), P.D.divideByRoot(out.o, st.k.c)};
    truncate(r.phi, st.L, P.D); truncate(r.beta, st.L, P.D);
    return r;
}

}  // namespace cone

namespace {
using namespace cone;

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

// The adapted basis: T (columns), M ~ T^-1, the weights omega_j = N0(T e_j) and the rigorous comparison constants.
struct Basis {
    Matrix T, M;
    std::vector<double> omega, w0, w0Low, headWeight;   // headWeight[k] >= sum_j omega_j |M_jk|
    double eps{}, cT{}, cMHead{}, rowU{}, inv1e{};
};

Basis makeBasis(const Setup& st, const PairDisk& P, const Ball& phiG, double kPhi, double kBeta, ConeCertificate& out) {
    const std::size_t L = st.L, n = 2 * L;
    const Disk& D = P.D;
    Basis b;
    b.w0.resize(n); b.w0Low.resize(n);   // N0(e_i), upper and lower
    for (std::size_t i = 0; i < L; ++i) {
        b.w0[i] = mulUp(kPhi, D.weight(i)); b.w0[L + i] = mulUp(kBeta, D.weight(i));
        b.w0Low[i] = numerics::roundDown(kPhi * D.weightLow(i)); b.w0Low[L + i] = numerics::roundDown(kBeta * D.weightLow(i));
    }
    // 1. The truncated DR(g) in doubles and its three leading eigenvectors (numerical; they only choose the norm).
    Matrix J(n, std::vector<double>(n));
    {
        const Prepared pg = prepare(st, P, MapPair{phiG, Ball(L)});
        for (std::size_t j = 0; j < n; ++j) {
            std::vector<double> a(L, 0.0), bb(L, 0.0);
            (j < L ? a[j] : bb[j - L]) = 1;
            const MapPair col = applyDerivative(st, P, pg, a, bb);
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
        for (int a = 0; a < 3; ++a) for (int c = 0; c < 3; ++c) { double t = 0; for (std::size_t i = 0; i < n; ++i) t += W[a][i] * V[c][i]; G[a][c] = t; }
        const Matrix Gi = inverseOf(G);
        Matrix W2(3, std::vector<double>(n, 0.0));
        for (int k = 0; k < 3; ++k) for (int j = 0; j < 3; ++j) for (std::size_t i = 0; i < n; ++i) W2[k][i] += Gi[k][j] * W[j][i];
        W = W2;
    }
    std::vector<bool> dropped(n, false);
    for (int k = 0; k < 3; ++k) {
        std::size_t best = n;
        for (std::size_t j = 0; j < n; ++j) if (!dropped[j] && (best == n || std::abs(W[k][j]) / b.w0[j] > std::abs(W[k][best]) / b.w0[best])) best = j;
        dropped[best] = true;
    }
    b.T.assign(n, std::vector<double>(n, 0.0));   // T[i][j]: column j
    std::size_t col = 0;
    for (int k = 0; k < 3; ++k, ++col) {
        double nv = 0; for (std::size_t i = 0; i < n; ++i) nv += std::abs(V[k][i]) * b.w0[i];
        for (std::size_t i = 0; i < n; ++i) b.T[i][col] = V[k][i] / nv;
    }
    for (std::size_t j = 0; j < n; ++j) {
        if (dropped[j]) continue;
        for (std::size_t i = 0; i < n; ++i) {
            double t = i == j ? 1.0 : 0.0;
            for (int k = 0; k < 3; ++k) t -= V[k][i] * W[k][j];
            b.T[i][col] = t;
        }
        ++col;
    }
    b.omega.resize(n);
    for (std::size_t j = 0; j < n; ++j) { double t = 0; for (std::size_t i = 0; i < n; ++i) t = addUp(t, mulUp(std::abs(b.T[i][j]), b.w0[i])); b.omega[j] = t; }
    b.M = inverseOf(b.T);
    // 2. The adapted coordinates, rigorously: eps = ||I - M T||_omega, so M^-1 = T (M T)^-1 with ||(M T)^-1|| <= 1/(1 - eps).
    for (std::size_t j = 0; j < n; ++j) {
        double colNorm = 0;
        for (std::size_t i = 0; i < n; ++i) {
            Interval t(i == j ? 1.0 : 0.0);
            for (std::size_t k = 0; k < n; ++k) t -= Interval(b.M[i][k]) * Interval(b.T[k][j]);
            colNorm = addUp(colNorm, mulUp(t.mag(), b.omega[i]));
        }
        b.eps = std::max(b.eps, up(colNorm / numerics::roundDown(b.omega[j])));
    }
    if (!(b.eps < 0.5)) throw std::runtime_error("cone certificate: adapted basis not invertible");
    double row0 = 0;
    b.headWeight.resize(n);
    for (std::size_t j = 0; j < n; ++j) {
        double t = 0; for (std::size_t i = 0; i < n; ++i) t = addUp(t, mulUp(std::abs(b.T[i][j]), b.w0[i]));
        b.cT = std::max(b.cT, up(t / b.omega[j]));
        double m = 0; for (std::size_t i = 0; i < n; ++i) m = addUp(m, mulUp(std::abs(b.M[i][j]), b.omega[i]));
        b.headWeight[j] = m;
        b.cMHead = std::max(b.cMHead, up(m / b.w0Low[j]));
        row0 = std::max(row0, up(std::abs(b.M[0][j]) / b.w0Low[j]));
    }
    b.inv1e = up(1 / numerics::roundDown(1 - b.eps));
    b.rowU = mulUp(b.omega[0], row0);   // |u-coordinate| <= rowU N0 for an N0-vector (u = omega_0 y_0)
    return b;
}

// The adapted coordinates of an enclosed column x: |u| part (u = omega_0 y_0, as an interval) and the E-part
// sum_{i >= 1} omega_i |y_i| + cMax errN0 (upper bound), the error ball of N0-size errN0 counted in the worst direction.
struct Split { Interval u; double s{}; };
Split split(const Basis& b, const MapPair& col, std::size_t L, double kPhi, double kBeta, double cMax, double extraN0) {
    const std::size_t n = 2 * L;
    std::vector<Interval> x(n);
    for (std::size_t i = 0; i < L; ++i) { x[i] = at(col.phi, i); x[L + i] = at(col.beta, i); }
    const double errN0 = addUp(addUp(mulUp(kPhi, col.phi.err), mulUp(kBeta, col.beta.err)), extraN0);
    Split r;
    r.s = mulUp(cMax, errN0);
    for (std::size_t i = 0; i < n; ++i) {
        Interval yi(0);
        for (std::size_t k = 0; k < n; ++k) if (!x[k].isZero()) yi += Interval(b.M[i][k]) * x[k];
        if (i == 0) r.u = yi * Interval(b.omega[0]);
        else r.s = addUp(r.s, mulUp(b.omega[i], yi.mag()));
    }
    r.u.r = up(r.u.r + mulUp(b.rowU, errN0));
    return r;
}

MapPair exactPair(const Matrix& T, std::size_t j, std::size_t L) {
    MapPair k{Ball(L), Ball(L)};
    for (std::size_t i = 0; i < L; ++i) { k.phi.a[i] = Interval(T[i][j]); k.beta.a[i] = Interval(T[L + i][j]); }
    return k;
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

MapPair renormalizePairSecond(const Setup& st, const MapPair& f, const MapPair& k, const std::vector<double>& hPhi,
                              const std::vector<double>& hBeta) {
    const PairDisk P(st.A.D, st.k.c);
    const Prepared p = prepare(st, P, f, true);
    return applySecond(st, P, p, prepareTangent(st, P, p, k), prepareColumn(st, P, p, hPhi, hBeta));
}

ConeCertificate certifyCone(const Setup& st, const Ball& phiG, double r1, double tailWeight, double uRadius) {
    const std::size_t L = st.L, n = 2 * L;
    const Disk& D = st.A.D;
    const PairDisk P(D, st.k.c);
    if (!(tailWeight >= 1)) throw std::invalid_argument("cone certificate: the tail weight must be >= 1");
    ConeCertificate out;
    out.L = L; out.r1 = r1; out.R = P.R; out.tailWeight = tailWeight;
    const double rU = uRadius > 0 ? uRadius : r1;   // the u-radius of the box (section Q.11)
    out.ru = rU;
    const double kPhi = up(st.k.c + D.rho), kBeta = up(P.R * kPhi);
    out.kappaPhi = kPhi; out.kappaBeta = kBeta;
    const Basis b = makeBasis(st, P, phiG, kPhi, kBeta, out);
    out.epsilonT = b.eps;
    out.headWeight = b.headWeight;
    out.adaptedM = b.M;
    out.omega = b.omega;
    const double Lam = tailWeight, cMax = std::max(b.cMHead, Lam);
    out.c1 = std::max(1.0, mulUp(b.cT, b.inv1e));   // N0 <= cT (1 - eps)^-1 N on the head; Lambda >= 1 on the tail
    out.cM = std::max(1.0, cMax);
    // 3. The box: N(f - g) <= 2 r1 gives N0(f - g) <= 2 c1 r1, enclosed by phi- and beta-balls (only the second-order terms
    //    see this crude enclosure).
    const double rad = mulUp(out.c1, addUp(r1, rU));
    MapPair f{phiG, Ball(L)};
    f.phi.err = addUp(f.phi.err, up(rad / numerics::roundDown(kPhi)));
    f.beta.err = up(rad / numerics::roundDown(kBeta));
    const Prepared pf = prepare(st, P, f, true);
    const Prepared pg = prepare(st, P, MapPair{phiG, Ball(L)});
    out.rY = pf.rY;
    out.operatorBound = modeBound(st, P, pf, kPhi, kBeta, 0);   // >= ||DR(f)||_{N0} on the box
    out.tail = modeBound(st, P, pf, kPhi, kBeta, L);
    // 4. Tangent directions of the box: T e_i (the head coordinates; i = 0 is omega_0 v), the tail direction of N0-norm 1
    //    (modes >= L only: error balls of order L), and the generic direction of N0-norm 1 for the correction M^-1 - T.
    std::vector<Tangent> tangents;
    for (std::size_t i = 0; i < n; ++i) tangents.push_back(prepareTangent(st, P, pf, exactPair(b.T, i, L)));
    {
        MapPair unit{Ball(1), Ball(1)};
        unit.phi.err = up(1 / numerics::roundDown(kPhi)); unit.beta.err = up(1 / numerics::roundDown(kBeta));
        tangents.push_back(prepareTangent(st, P, pf, unit, L));
        tangents.push_back(prepareTangent(st, P, pf, unit));
    }
    // 5. The columns DR(f) M^-1 e_j = DR(f) T e_j + DR(f) T ((M T)^-1 - I) e_j, the second of N0 norm
    //    <= operatorBound cT omega_j eps / (1 - eps); DR(f) T e_j = DR(g) T e_j + D^2R(box)[u v + w, T e_j].
    double mu = 0, beta = 0, gamma = 0, theta = 0, spread = 0, slope = 0;
    const double shiftFactor = mulUp(mulUp(out.operatorBound, b.cT), mulUp(b.eps, b.inv1e));
    const double genericShare = mulUp(mulUp(2, b.cT), mulUp(b.eps, b.inv1e));   // N0 of (M^-1 - T) y per unit N(y)
    struct Rates { double uDir = 0, sDir = 0, uW = 0, sW = 0; };   // per unit |u| (the v direction) and per unit N(w)
    const auto ratesOf = [&](const Column& h) {
        Rates r;
        double& uDir = r.uDir; double& sDir = r.sDir; double& uW = r.uW; double& sW = r.sW;
        for (std::size_t i = 0; i < tangents.size(); ++i) {
            const Split ci = split(b, applySecond(st, P, pf, tangents[i], h), L, kPhi, kBeta, cMax, 0);
            const double cu = ci.u.mag(), cs = ci.s;
            if (i == 0) { uDir = up(cu / numerics::roundDown(b.omega[0])); sDir = up(cs / numerics::roundDown(b.omega[0])); }
            else if (i < n) { uW = std::max(uW, up(cu / numerics::roundDown(b.omega[i]))); sW = std::max(sW, up(cs / numerics::roundDown(b.omega[i]))); }
            else if (i == n) { uW = std::max(uW, up(cu / Lam)); sW = std::max(sW, up(cs / Lam)); }   // tail: N(w_t) = Lambda N0(w_t)
            else {
                // M^-1 - T: both u v and w carry a generic part of N0 <= genericShare r1 each
                uDir = addUp(uDir, mulUp(genericShare, cu)); sDir = addUp(sDir, mulUp(genericShare, cs));
                uW = addUp(uW, mulUp(genericShare, cu)); sW = addUp(sW, mulUp(genericShare, cs));
            }
        }
        return r;
    };
    double rateA = 0, rateB = 0, rateC = 0, rateD = 0;
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> a(L), bb(L);
        for (std::size_t i = 0; i < L; ++i) { a[i] = b.T[i][j]; bb[i] = b.T[L + i][j]; }
        const Split c0 = split(b, applyDerivative(st, P, pg, a, bb), L, kPhi, kBeta, cMax, mulUp(shiftFactor, b.omega[j]));
        const Rates rj = ratesOf(prepareColumn(st, P, pf, a, bb));
        const double uDir = rj.uDir, sDir = rj.sDir, uW = rj.uW, sW = rj.sW;
        // |u| uDir + N(w) uW <= max(|u|, N(w)) (uDir + uW)
        const double ru = up(addUp(uDir, uW) / numerics::roundDown(b.omega[j])), rs = up(addUp(sDir, sW) / numerics::roundDown(b.omega[j]));
        if (j == 0) { rateA = ru; rateC = rs; } else { rateB = std::max(rateB, ru); rateD = std::max(rateD, rs); }
        const double du = addUp(mulUp(rU, uDir), mulUp(r1, uW)), ds = addUp(mulUp(rU, sDir), mulUp(r1, sW));
        Interval u = c0.u; u.r = up(u.r + du);
        const double sPart = addUp(c0.s, ds);
        spread = std::max(spread, up(addUp(du, ds) / b.omega[j]));
        slope = std::max(slope, up(addUp(addUp(uDir, uW), addUp(sDir, sW)) / b.omega[j]));
        if (j == 0) { mu = (u / Interval(b.omega[0])).lower(); gamma = up(sPart / b.omega[0]); }   // v = M^-1 e_0 / omega_0
        else { beta = std::max(beta, up(u.mag() / b.omega[j])); theta = std::max(theta, up(sPart / b.omega[j])); }
    }
    {   // The tail column (modes >= L, N0 = 1, N = Lambda): D^2R[u v + w, e_k], head and tail parts of u v + w alike.
        const Rates rt = ratesOf(prepareTailColumn(st, P, pf, up(1 / numerics::roundDown(kPhi)), up(1 / numerics::roundDown(kBeta)), L));
        rateB = std::max(rateB, up(addUp(rt.uDir, rt.uW) / Lam));
        rateD = std::max(rateD, up(addUp(rt.sDir, rt.sW) / Lam));
    }
    out.rateA = rateA; out.rateB = rateB; out.rateC = rateC; out.rateD = rateD;
    // Columns k >= L (E contains them: y_0 sees only the first L modes): N0(DR e_k) <= tail N0(e_k) and N(e_k) = Lambda N0(e_k).
    beta = std::max(beta, up(mulUp(b.rowU, out.tail) / Lam));
    theta = std::max(theta, up(mulUp(cMax, out.tail) / Lam));
    out.mu = mu; out.beta = beta; out.gamma = gamma; out.theta = theta; out.spread = spread; out.slope = slope;
    out.graphGap = numerics::roundDown(mu - gamma);   // mu is a lower bound, gamma an upper bound
    out.graphContraction = out.graphGap > 1;
    // Omega for the scaled blocks b~ = (r1 / rU) b, c~ = (rU / r1) c (identical to the isotropic margin when rU = r1).
    const bool iso = rU == r1;
    const double mb = numerics::roundDown(mu - (iso ? beta : up(beta * r1 / numerics::roundDown(rU))));
    const double gt = up((iso ? gamma : up(gamma * rU / numerics::roundDown(r1))) + theta);
    out.Omega = std::min({numerics::roundDown(mb - gt), numerics::roundDown(1 - gt), numerics::roundDown(mb - 1)});
    return out;
}

// N(h) <= c2sharp sup_{D_out} |h| for h in T_1 holomorphic on D_out = {x : |x^2 - c| <= rhoOut}. On |z - c| = rhoOut,
// |hphi| <= S / |z| and |hbeta| <= S / |z|^(3/2) (maximum principle), so Parseval gives sum |hphi_n|^2 rhoOut^(2n) <= S^2
// times the circle mean of |z|^(-2), and N(h) = sum_n a_n |h_n| (a_n = headWeight, Lambda kappa rho^n on the tail) <=
// sqrt(sum_n a_n^2 rhoOut^(-2n)) times that bound (Cauchy-Schwarz); outerParseval also does one Cauchy-Schwarz over both series. This bounds the coupling Xi of Theorem Q2
// directly in N instead of through cM N0.
namespace {
// m_k = (1 / 2 pi) int |c + R e^(i t)|^(-k) dt = R^(-k) sum_n ((k/2)_n / n!)^2 q^n, q = (c / R)^2 < 1, rounded up. The ratio
// of consecutive terms, ((k/2 + n) / (n + 1))^2 q, decreases in n for k >= 2, so the tail after N terms is geometric.
double circleMeanInversePower(double R, double c, int k) {
    const double s = 0.5 * k, q = up(up(c / numerics::roundDown(R)) * up(c / numerics::roundDown(R)));
    double term = 1, sum = 1;
    const int N = 200;
    for (int n = 0; n < N; ++n) { term = mulUp(term, mulUp(up(up((s + n) / (n + 1)) * up((s + n) / (n + 1))), q)); sum = addUp(sum, term); }
    const double ratio = mulUp(up(up((s + N) / (N + 1)) * up((s + N) / (N + 1))), q);
    if (!(ratio < 1)) throw std::invalid_argument("circle mean: c / R too close to 1");
    sum = addUp(sum, up(mulUp(term, ratio) / numerics::roundDown(1 - ratio)));
    double Rk = 1; for (int i = 0; i < k; ++i) Rk = numerics::roundDown(Rk * R);
    return up(sum / Rk);
}
}  // namespace

double outerParseval(double sa, double sb, double rhoOut, double cc) {
    const double m2 = circleMeanInversePower(rhoOut, cc, 2), m3 = circleMeanInversePower(rhoOut, cc, 3);
    const double d = numerics::roundDown(rhoOut - cc);
    const double one = addUp(mulUp(sa, up(std::sqrt(m2) * (1 + 1e-15))), mulUp(sb, up(std::sqrt(m3) * (1 + 1e-15))));
    const double joint = up(std::sqrt(mulUp(m2, addUp(mulUp(sa, sa), up(mulUp(sb, sb) / d)))) * (1 + 1e-15));
    return std::min(one, joint);
}

double adaptedOuterConstant(const ConeCertificate& c, const Setup& st, double rhoOut) {
    const double rho = st.A.D.rho, cc = st.k.c;
    if (!(rhoOut > rho && rhoOut > cc)) throw std::invalid_argument("adaptedOuterConstant: rhoOut must exceed rho and c");
    const std::size_t L = c.L;
    const double x2 = up(up(rho / numerics::roundDown(rhoOut)) * up(rho / numerics::roundDown(rhoOut)));
    if (!(x2 < 1)) throw std::invalid_argument("adaptedOuterConstant: rho / rhoOut must be < 1");
    double tailGeom = 1; for (std::size_t i = 0; i < L; ++i) tailGeom = mulUp(tailGeom, x2);
    tailGeom = up(tailGeom / numerics::roundDown(1 - x2));   // sum_{n >= L} (rho / rhoOut)^(2n)
    const auto part = [&](std::size_t offset, double kappa) {
        double s = 0, inv = 1;   // inv >= rhoOut^(-2n)
        const double r2 = up(1 / numerics::roundDown(rhoOut * rhoOut * (1 - 1e-15)));
        for (std::size_t i = 0; i < L; ++i) { s = addUp(s, mulUp(mulUp(c.headWeight[offset + i], c.headWeight[offset + i]), inv)); inv = mulUp(inv, r2); }
        const double lk = mulUp(c.tailWeight, kappa);
        return up(std::sqrt(addUp(s, mulUp(mulUp(lk, lk), tailGeom))) * (1 + 1e-15));
    };
    return outerParseval(part(0, c.kappaPhi), part(L, c.kappaBeta), rhoOut, cc);
}

}  // namespace dynsyslab::core::certify
