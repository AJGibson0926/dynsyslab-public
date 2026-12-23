// Theorem Q4' and the centred coupling bound (core/PlanarBox.hpp; Chapter Q, section Q.11; docs/architecture/PLANAR_BOX.md).
// The stable-manifold argument is Lanford's cone-field theorem (Lanford 1982, Bull. AMS 6:427, section 3; Katok &
// Hasselblatt 1995, Theorem 6.2.8) for the planar step of de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611);
// the ball arithmetic is that of Koch, Schenkel & Wittwer (1996, SIAM Rev. 38:565); the centred forms follow Moore (1966)
// and Neumaier (1990, Interval Methods for Systems of Equations, section 2.3).
#include <dynsyslab/core/PlanarBox.hpp>
#include <dynsyslab/core/FamilyCertificate.hpp>

#include "certify/ConeInternals.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace dynsyslab::core {
namespace {
using namespace certify;
using namespace certify::cone;

double down(double x) { return numerics::roundDown(x); }
// Runs one stage of an enclosure and names it in any error (which enclosure failed, not only how).
template <class F> auto stage(const char* name, F&& f) -> decltype(f()) {
    try { return f(); } catch (const std::exception& ex) { throw std::runtime_error(std::string(name) + ": " + ex.what()); }
}

// N(h) and |u(h)| for h = z hphi + x z hbeta given as the pair (E, O) = (z hphi, z hbeta) of a function in T_1.
struct NormParts { double total{}, u{}, w{}; };
NormParts adaptedNormOfPair(const Setup& st, const PairDisk& P, const ConeCertificate& c, const Pair& h) {
    const std::size_t L = st.L, n = 2 * L;
    Ball hp = P.D.divideByRoot(h.e, st.k.c), hb = P.D.divideByRoot(h.o, st.k.c);
    truncate(hp, L, P.D); truncate(hb, L, P.D);
    std::vector<Interval> x(n);
    for (std::size_t i = 0; i < L; ++i) { x[i] = at(hp, i); x[L + i] = at(hb, i); }
    const double errN0 = addUp(mulUp(c.kappaPhi, hp.err), mulUp(c.kappaBeta, hb.err));
    NormParts r;
    r.total = mulUp(c.cM, errN0);   // any function of N0-size errN0 has N <= cM N0
    for (std::size_t i = 0; i < n; ++i) {
        Interval yi(0);
        for (std::size_t k = 0; k < n; ++k) if (!x[k].isZero()) yi += Interval(c.adaptedM[i][k]) * x[k];
        const double part = mulUp(c.omega[i], yi.mag());
        r.total = addUp(r.total, part);
        if (i == 0) r.u = addUp(part, mulUp(c.cM, errN0));
        else r.w = addUp(r.w, part);
    }
    r.w = addUp(r.w, mulUp(c.cM, errN0));
    return r;
}

// The generators beta_f = x (R f)' - R f + 1 and alpha_f = x - ((1 - x)(R f)' + R f - 1) / (R f)''(0) over a ball of f, and
// (withDerivative) their derivatives in f along every direction k of the unit N0-ball (k an error ball, as the generic
// tangent of the cone certificate):
//     D(R f)[k]  = [k(y) + f'(y) y_k] / s - R f s_k / s,   y = f(s x), s_k = k(1), y_k = k(s x) + f'(s x) x s_k,
//     D(R f)'[k] = (k'(y) + f''(y) y_k) f'(s x) + f'(y) (k'(s x) + f''(s x) x s_k),
//     D beta[k] = x D(R f)'[k] - D(R f)[k],   D alpha[k] = -D num[k] / d2 + num D d2[k] / d2^2,
// num = (1 - x)(R f)' + R f - 1, d2 = (R f)''(0) = 2 E'(z = 0) (E the even part of R f).
struct Generators { NormParts beta, alpha, dBeta, dAlpha; double d2Low{}; };
Generators generators(const Setup& st, const PairDisk& P, const ConeCertificate& cone, const MapPair& f, bool withDerivative) {
    const Disk& D = P.D;
    const double c = st.k.c;
    const Prepared p = stage("centred coupling, R f over the ball", [&] { return prepare(st, P, f, withDerivative); });
    const Pair one = P.even(D.constant(Interval(1))), x = P.x(), oneMinusX = P.sub(one, x);
    const Pair dRf = P.mul(p.fpY, p.fpSx);                                 // (R f)'(x) = f'(f(s x)) f'(s x)
    const Interval d2 = Interval(2) * D.evalDerivative(p.Rf.e, Interval(-c));
    Generators out;
    out.d2Low = down(std::abs(d2.mid()) - d2.r);
    if (!(out.d2Low > 0)) throw std::runtime_error("centred coupling: (R f)''(0) not bounded away from 0");
    // 1/d2 once (radius r/(|m|(|m|-r)), finite whenever d2 excludes 0); 1/d2^2 as its square. The midpoint-radius square
    // d2 * d2 has radius 2|m|r + r^2 and contains 0 once r > 0.41|m| (eta_max >= 0.016), although d2 does not.
    const Interval invD2 = Interval(1) / d2, invD2sq = invD2 * invD2;
    const Pair num = P.sub(P.add(P.mul(oneMinusX, dRf), p.Rf), one);
    out.beta = stage("centred coupling, N(beta_f)", [&] { return adaptedNormOfPair(st, P, cone, P.add(P.sub(P.mul(x, dRf), p.Rf), one)); });
    out.alpha = stage("centred coupling, N(alpha_f)", [&] { return adaptedNormOfPair(st, P, cone, P.sub(x, P.scale(num, invD2))); });
    if (!withDerivative) return out;
    // D beta[k], D alpha[k] are linear in k and N0 is a weighted l1 norm, so the sup over the unit N0-ball is the largest
    // over the normalized head modes (exact polynomials) and the tail (modes >= L: an error ball whose compositions carry
    // (r / rho)^L, and sup_{n >= L} n r^(n-1) / rho^n for derivatives, as in the cone certificate's tail columns).
    const Ball z = P.zBall();
    const double rho = D.rho, xr = up(std::max({p.rY, p.rq, std::abs(1 - c)}) / rho);
    const auto direction = [&](const Ball& kA, const Ball& kB, const Ball& kAd, const Ball& kBd) {
        const Pair kY = P.add(P.compose(kA, p.Y), P.mul(p.y, P.compose(kB, p.Y)));
        const Pair kpY = P.add(P.compose(kB, p.Y), P.scale(P.add(P.mul(p.Y, P.compose(kBd, p.Y, true)), P.mul(p.y, P.compose(kAd, p.Y, true))), Interval(2)));
        const Pair kSx(D.compose(kA, p.q), D.scale(D.compose(kB, p.q), p.s));
        const Pair kpSx(D.add(D.compose(kB, p.q), D.scale(D.mul(p.s2z, D.composeDerivative(kBd, p.q)), Interval(2))),
                        D.scale(D.composeDerivative(kAd, p.q), Interval(2) * p.s));
        const Interval sk = D.eval(kA, Interval(1 - c)) + D.eval(kB, Interval(1 - c));
        // f''(x) = 2 A'(x^2) + 4 x^2 A''(x^2) + 6 x B'(x^2) + 4 x^3 B''(x^2), at y and at s x
        const Pair fppY = P.add(P.add(P.scale(p.dAY, Interval(2)), P.scale(P.mul(p.Y, p.d2AY), Interval(4))),
                                P.mul(p.y, P.add(P.scale(p.dBY, Interval(6)), P.scale(P.mul(p.Y, p.d2BY), Interval(4)))));
        const Pair fppSx(D.add(D.scale(p.dAq, Interval(2)), D.scale(D.mul(p.s2z, p.d2Aq), Interval(4))),
                         D.scale(D.add(D.scale(p.dBq, Interval(6)), D.scale(D.mul(p.s2z, p.d2Bq), Interval(4))), p.s));
        const Pair xsk = P.scale(x, sk);
        const Pair yk = P.add(kSx, P.mul(p.fpSx, xsk));
        const Pair dR = P.sub(P.scale(P.add(kY, P.mul(p.fpY, yk)), p.invS), P.scale(p.Rf, sk * p.invS));
        const Pair dRp = P.add(P.mul(P.add(kpY, P.mul(fppY, yk)), p.fpSx), P.mul(p.fpY, P.add(kpSx, P.mul(fppSx, xsk))));
        const NormParts nb = adaptedNormOfPair(st, P, cone, P.sub(P.mul(x, dRp), dR));
        const Interval dd2 = Interval(2) * D.evalDerivative(dR.e, Interval(-c));
        const Pair dNum = P.add(P.mul(oneMinusX, dRp), dR);
        const NormParts na = adaptedNormOfPair(st, P, cone, P.sub(P.scale(num, dd2 * invD2sq), P.scale(dNum, invD2)));
        return std::pair<NormParts, NormParts>(nb, na);
    };
    const auto keep = [&](const std::pair<NormParts, NormParts>& r, double scale) {
        const auto mx = [&](NormParts& a, const NormParts& b) {
            a.total = std::max(a.total, up(b.total / scale)); a.u = std::max(a.u, up(b.u / scale)); a.w = std::max(a.w, up(b.w / scale));
        };
        mx(out.dBeta, r.first); mx(out.dAlpha, r.second);
    };
    const std::size_t L = st.L;
    for (std::size_t i = 0; i < 2 * L; ++i) {   // head modes w^i of kphi (i < L) or of kbeta, N0 = kappa rho^i
        Ball mode(i % L + 1);
        mode.a[i % L] = Interval(1);
        const Ball kz = D.mul(z, mode), zero = Ball(1);
        const double n0 = down((i < L ? cone.kappaPhi : cone.kappaBeta) * D.weightLow(i % L));
        stage("centred coupling, D beta and D alpha (head modes)", [&] {
            if (i < L) keep(direction(kz, zero, kz, zero), n0); else keep(direction(zero, kz, zero, kz), n0);
            return 0;
        });
    }
    {   // the tail: kphi (or kbeta) of N0-norm 1 with no modes below L; ||z k|| <= ||z|| ||k||
        double t1 = 0;
        const long long top = std::max<long long>(L, (long long)std::floor(1 / (1 - xr)) + 1);
        for (long long n = L; n <= top; ++n) t1 = std::max(t1, binomialTermUp(n, 1, xr));
        const double t0 = binomialTermUp((long long)L, 0, xr);           // (r / rho)^L
        // composeDerivative multiplies the error by binomialSup(1, r0 / rho) / rho with r0 the argument's own radius; dividing
        // by its smallest value (r0 >= min(rY, rq)) keeps the product above sup_{n >= L} n r^(n-1) / rho^n for every argument.
        const double d1 = up(t1 / down(binomialSup(1, numerics::roundDown(std::min(p.rY, p.rq) / rho))));
        for (int part = 0; part < 2; ++part) {
            const double kn = up(D.norm(z) / down(part == 0 ? cone.kappaPhi : cone.kappaBeta));
            Ball v(1), d(1), zero(1);
            v.err = mulUp(kn, t0); d.err = mulUp(kn, d1);
            if (part == 0) keep(direction(v, zero, d, zero), 1); else keep(direction(zero, v, zero, d), 1);
        }
    }
    return out;
}

double optimalLambda(const PlanarBoxInput& in, double Cprime, double rhoF, double b) {
    return std::sqrt(in.P * Cprime * rhoF / (2 * in.K * b * b));
}

}  // namespace

PlanarBoxResult planarBoxAt(const PlanarBoxInput& in, double b) {
    PlanarBoxResult r;
    r.b0 = b;
    // Anisotropic box |u| <= ru, N(w) <= r1: in u~ = kappa u (kappa = r1 / ru >= 1) it is a ball of radius r1, the blocks are
    // b~ = kappa b, c~ = c / kappa, and operator norms of the coupling in the scaled norm N' <= kappa N grow by at most kappa.
    const double ru = in.ru > 0 ? in.ru : in.r1, kappa = up(in.r1 / down(ru));
    if (!(ru <= in.r1)) { r.binding = "anisotropic box needs ru <= r1"; return r; }
    const double betaS = ru == in.r1 ? in.beta : mulUp(in.beta, kappa), gammaS = ru == in.r1 ? in.gamma : up(in.gamma * ru / down(in.r1));
    const double Cop = ru == in.r1 ? in.CNsharp : mulUp(in.CNsharp, kappa);
    const double Cw = in.CNsharpW > 0 ? std::min(in.CNsharpW, in.CNsharp) : in.CNsharp;   // the E-part of the coupling
    r.rhoF = down(down(in.etaMax / up(in.c1)) - addUp(in.r1, ru));
    r.OmegaU = down(down(in.mu - betaS) - 1);
    r.OmegaS = down(1 - up(gammaS + in.theta));
    if (!(r.rhoF > 0 && b > 0 && 2 * b <= in.e1)) { r.binding = "ball: rho_f <= 0 or 2 b > e1"; return r; }
    const double Cp = up(Cop * in.e1 / down(in.e1 - b));         // d Xi / d eps on the ball of radius e1 - b
    r.lambda = optimalLambda(in, Cp, r.rhoF, b);
    r.x1 = up(mulUp(mulUp(in.P, Cop), b) / r.rhoF);              // d Xi / d f, Cauchy on the radius rho_f
    r.x2 = up(mulUp(in.P, Cp) / down(r.lambda));                         // eps -> (u, w) in the weighted norm
    r.x3 = up(mulUp(mulUp(r.lambda, in.K), mulUp(b, b)) / r.rhoF);      // d eps_new / d f
    r.x4 = mulUp(mulUp(4, in.K), b);                                     // d eps_new / d eps
    r.x1w = up(mulUp(mulUp(in.P, Cw), b) / r.rhoF);                     // the E-rows of d Xi / d f (Cauchy on that part)
    r.M = down(in.mu - r.x1);
    r.B = addUp(addUp(betaS, r.x1), r.x2);
    r.G = addUp(addUp(gammaS, r.x1w), r.x3);
    r.T = addUp(addUp(addUp(in.theta, r.x1w), addUp(r.x2, r.x3)), r.x4);
    r.marginUnstable = down(down(r.M - r.B) - up(1 + r.OmegaU / 2));     // M - B >= 1 + OmegaU / 2
    r.marginStable = down(down(1 - r.OmegaS / 2) - up(r.G + r.T));       // G + T <= 1 - OmegaS / 2
    const double CNb = mulUp(mulUp(in.P, Cw), b);                        // the stay condition sees the E-part only
    const double CNbU = mulUp(mulUp(in.P, in.CNsharp), b);
    r.marginStay = down(down(r.OmegaS * in.r1) - CNb);    // (gamma + theta) r1 + P C b <= r1
    r.marginExit = down(down(r.OmegaU * ru) - CNbU);                     // mu ru - beta r1 - P C b > ru
    r.marginMG = down(down(r.M - r.G) - 1);                              // M - G > 1 (graph transform)
    const bool eOk = mulUp(in.K, b) <= 1;
    r.holds = eOk && r.marginUnstable >= 0 && r.marginStable >= 0 && r.marginStay >= 0 && r.marginExit > 0 && r.marginMG > 0;
    const double s1 = r.marginStable / std::max(r.OmegaS, 1e-300), s2 = r.marginStay / std::max(r.OmegaS * in.r1, 1e-300);
    const double s3 = r.marginUnstable / std::max(r.OmegaU, 1e-300), s4 = 2 * b / in.e1;
    if (r.holds) {   // Lemma S: the smallest admissible sigma, checked with outward rounding
        const double mt = down(r.M - r.T), disc = down(down(mt * mt) - mulUp(mulUp(4, r.G), r.B));
        // sigma >= the smaller root (mt - sqrt(disc)) / (2G) = 2B / (mt + sqrt(disc)), and M - B / sigma > 1 needs sigma > B / (M - 1)
        double sigma = disc > 0 ? std::max(up(up(r.B * 2) / down(mt + std::sqrt(disc))), up(r.B / down(r.M - 1))) : 0;
        for (int k = 0; k < 60 && sigma > 0; ++k, sigma = up(sigma * (1 + 1e-6))) {
            const bool quad = addUp(mulUp(mulUp(r.G, sigma), sigma), r.B) <= down(mt * sigma);
            if (quad && down(r.M - up(r.B / sigma)) > 1) { r.slope = sigma; r.slopeU = up(sigma * ru / down(in.r1)); break; }
        }
    }
    r.binding = !eOk ? "K b <= 1" : s4 >= 1 - 1e-9 ? "2 b <= e1" : s1 <= s2 && s1 <= s3 ? "stable cone: G + T <= 1 - OmegaS/2"
              : s2 <= s3 ? "stay: P C b <= (1 - gamma - theta) r1" : "unstable cone: M - B >= 1 + OmegaU/2";
    return r;
}

PlanarBoxResult planarBoxQ4Prime(const PlanarBoxInput& in) {
    if (!(in.CNsharp > 0 && in.K > 0 && in.e1 > 0 && in.r1 > 0)) throw std::invalid_argument("planar box: bad input");
    double lo = 0, hi = in.e1 / 2;
    if (planarBoxAt(in, hi).holds) return planarBoxAt(in, hi);
    lo = hi;
    while (lo > 1e-300 && !planarBoxAt(in, lo).holds) lo /= 2;
    if (!(lo > 1e-300)) { PlanarBoxResult r = planarBoxAt(in, in.e1 / 2); r.binding = "no b satisfies the cone conditions"; return r; }
    hi = std::min(2 * lo, in.e1 / 2);
    for (int i = 0; i < 80 && hi - lo > 1e-7 * lo; ++i) {
        const double m = 0.5 * (lo + hi);
        (planarBoxAt(in, m).holds ? lo : hi) = m;
    }
    PlanarBoxResult r = planarBoxAt(in, lo);
    r.binding = planarBoxAt(in, hi).binding;   // the condition that fails just above b0
    return r;
}

double planarBoxQ4(const PlanarBoxInput& in) {
    const double Omega = std::min({in.mu - in.beta - in.gamma - in.theta, 1 - in.gamma - in.theta, in.mu - in.beta - 1});
    const double rhoF = in.etaMax / in.c1 - 2 * in.r1, C = in.P * in.CNsharp;
    if (!(Omega > 0 && rhoF > 0)) return 0;
    return std::min({in.e1 / 2, Omega * rhoF / (48 * C), Omega * std::sqrt(rhoF / (384 * C * in.K)), Omega / (48 * in.K),
                     in.r1 * Omega / (16 * C)});
}

CentredCouplingResult centredCoupling(std::size_t L, double r1, double eta, double SK, double rhoOut, double tailWeight) {
    const Setup st = defaultSetup(L);
    const FixedPoint fp = certifyFixedPoint(st);
    const ConeCertificate cone = certifyCone(st, fp.phi, r1, tailWeight);
    const PairDisk P(st.A.D, st.k.c);
    CentredCouplingResult out;
    out.c2sharp = adaptedOuterConstant(cone, st, rhoOut);
    // N(beta_f), N(alpha_f) in centred form: N(beta_g) at the certified g (a thin ball) plus eta times N(D beta) enclosed
    // over the f-ball N0(f - g) <= eta (mean value along g + t (f - g)); the direct enclosure over the ball is kept when
    // smaller. The direct one overestimates the variation over the ball about a hundredfold (as DR did, section Q.7).
    MapPair g{fp.phi, Ball(L)};
    MapPair f = g;
    f.phi.err = addUp(f.phi.err, up(eta / down(cone.kappaPhi)));
    f.beta.err = up(eta / down(cone.kappaBeta));
    const Generators atG = generators(st, P, cone, g, false), onBall = generators(st, P, cone, f, true);
    const auto centred = [&](const NormParts& c0, const NormParts& d, const NormParts& direct) {
        NormParts r;
        r.total = std::min(direct.total, addUp(c0.total, mulUp(eta, d.total)));
        r.u = std::min(direct.u, addUp(c0.u, mulUp(eta, d.u)));
        r.w = std::min(direct.w, addUp(c0.w, mulUp(eta, d.w)));
        return r;
    };
    const NormParts nb = centred(atG.beta, onBall.dBeta, onBall.beta), na = centred(atG.alpha, onBall.dAlpha, onBall.alpha);
    out.secondDerivativeLow = onBall.d2Low;
    out.normBeta = nb.total; out.normBetaU = nb.u; out.normAlpha = na.total; out.normAlphaU = na.u;
    out.normBetaW = nb.w; out.normAlphaW = na.w;
    out.normBetaG = atG.beta.total; out.normAlphaG = atG.alpha.total;
    out.normDBeta = onBall.dBeta.total; out.normDAlpha = onBall.dAlpha.total;
    AdaptedNorm an;   // the norm of this cone certificate, for the split Parseval constants (FamilyCertificate.cpp)
    an.L = L; an.c = st.k.c; an.rho = st.A.D.rho; an.kappaPhi = cone.kappaPhi; an.kappaBeta = cone.kappaBeta; an.tailWeight = tailWeight;
    an.M = cone.adaptedM; an.omega = cone.omega;
    out.c2sharpU = adaptedOuterConstantPart(an, rhoOut, true); out.c2sharpW = adaptedOuterConstantPart(an, rhoOut, false);
    const double sq = down(std::sqrt(down(rhoOut - st.k.c)) * (1 - 1e-15));
    out.factor = addUp(addUp(mulUp(2, out.c2sharp), out.normBeta), up(out.normAlpha / sq));
    out.factorW = addUp(addUp(mulUp(2, out.c2sharpW), out.normBetaW), up(out.normAlphaW / sq));
    out.CNsharp = mulUp(SK, out.factor);
    out.CNsharpW = mulUp(SK, out.factorW);
    return out;
}

std::vector<PlanarBoxRow> planarBoxScan(std::size_t L, const std::vector<double>& radii, double CNsharp, double CNsharpOld,
                                        double K, double e1, double etaMax, double aspect, double CNsharpW) {
    const Setup st = defaultSetup(L);
    const FixedPoint fp = certifyFixedPoint(st);
    std::vector<PlanarBoxRow> rows;
    for (double r1 : radii) {
        const double ru = r1 / std::max(aspect, 1.0);
        const ConeCertificate c = certifyCone(st, fp.phi, r1, 1, aspect > 1 ? ru : 0);
        PlanarBoxRow row;
        row.r1 = r1; row.ru = c.ru; row.mu = c.mu; row.beta = c.beta; row.gamma = c.gamma; row.theta = c.theta; row.Omega = c.Omega;
        PlanarBoxInput in;
        in.mu = c.mu; in.beta = c.beta; in.gamma = c.gamma; in.theta = c.theta; in.r1 = r1; in.ru = c.ru; in.c1 = c.c1; in.P = c.P;
        in.K = K; in.e1 = e1; in.etaMax = etaMax; in.CNsharpW = CNsharpW;
        if (c.Omega > 0 && aspect <= 1) {
            PlanarBoxInput old = in; old.CNsharp = CNsharpOld; old.e1 = 5e-4; old.etaMax = 0.008; old.K = 3.088;
            row.b0Q4 = planarBoxQ4(old);
            in.CNsharp = CNsharp;
            row.q4prime = planarBoxQ4Prime(in);
        } else if (c.Omega > 0) {
            in.CNsharp = CNsharp;
            row.q4prime = planarBoxQ4Prime(in);
        }
        rows.push_back(row);
    }
    return rows;
}

double transverseSize(const std::vector<std::vector<double>>& supAbs, double omega) {
    if (!(omega > 0)) throw std::invalid_argument("transverseSize: omega must be positive");
    const std::size_t n = supAbs.size();
    double e = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (supAbs[i].size() != n) throw std::invalid_argument("transverseSize: the block must be square");
        double row = 0;
        for (std::size_t j = 0; j < n; ++j) {
            if (!(supAbs[i][j] >= 0)) throw std::invalid_argument("transverseSize: entries are bounds on |T_ij|");
            const double wji = (i == 0) == (j == 0) ? 1 : (j == 0 ? up(1 / down(omega)) : omega);   // w_j / w_i
            row = addUp(row, mulUp(std::abs(supAbs[i][j]), wji));
        }
        e = std::max(e, row);
    }
    return e;
}

}  // namespace dynsyslab::core
