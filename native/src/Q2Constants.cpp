// The domain constants of Theorem Q2 and of its coupling on D_out (core/Q2Constants.hpp; Chapter Q, sections Q.3 and
// Q.11). Every bound is an interval enclosure: holomorphic functions are enclosed on complex interval boxes covering the
// arcs of a circle, and suprema (infima) over a disc are taken on its boundary by the maximum (minimum) modulus principle.
// Each step follows the Python reference research/koopman-renormalization/planar-quant/constants.py, step by step.
// References: Lanford 1982 (Bull. AMS 6:427); de Carvalho, Lyubich & Martens 2005 (J. Stat. Phys. 121:611); Moore 1966
// (Interval Analysis); Rouche's theorem and the Noshiro-Warschawski univalence criterion.
#include <dynsyslab/core/Q2Constants.hpp>

#include "certify/Certificates.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core {
namespace {
using I = numerics::Interval;

struct CI { I re, im; };
CI operator+(const CI& a, const CI& b) { return {a.re + b.re, a.im + b.im}; }
CI operator-(const CI& a, const CI& b) { return {a.re - b.re, a.im - b.im}; }
CI operator*(const CI& a, const CI& b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
CI scale(const CI& a, const I& x) { return {a.re * x, a.im * x}; }
CI real(const I& x) { return {x, I(0)}; }
CI pad(const CI& a, double r) { return {a.re + I(-r, r), a.im + I(-r, r)}; }
I modulusSquared(const CI& z) {   // |z|^2 >= 0 (a product rounded down may dip below 0)
    const I a = numerics::abs(z.re), b = numerics::abs(z.im), q = a * a + b * b;
    return I(std::max(0.0, q.lo), q.hi);
}
double absUp(const CI& z) { return numerics::sqrt(modulusSquared(z)).hi; }
double absLow(const CI& z) { return numerics::sqrt(modulusSquared(z)).lo; }
I pt(double x) { return I(x); }
double up(I x) { return x.hi; }
double dn(I x) { return x.lo; }
CI divide(const CI& a, const I& s) { return {a.re / s, a.im / s}; }

// psi(z) = 1 + z phi(z - c), phi the certified ball (polynomial with interval coefficients plus an l1 error ball of radius err
// on |w| <= rho). On |w| <= r < rho the error E has |E| <= err and |E'| <= err sup_n n r^(n-1) / rho^n.
struct Psi {
    std::vector<I> a;   // phi coefficients in w = z - c
    double c{}, rho{}, err{};
    void check(const CI& w, double& rw) const {
        rw = absUp(w);
        if (!(rw < rho * (1 - 1e-9))) throw std::domain_error("Q2 constants: psi needed outside the certified disc");
    }
    CI value(const CI& z) const {
        const CI w = z - real(pt(c));
        double rw; check(w, rw);
        CI p = real(a.back());
        for (std::size_t k = a.size() - 1; k-- > 0;) p = p * w + real(a[k]);
        return pad(real(pt(1)) + z * p, up(pt(absUp(z)) * pt(err)));
    }
    CI derivative(const CI& z) const {
        const CI w = z - real(pt(c));
        double rw; check(w, rw);
        CI p = real(a.back()), dp = real(pt(0));
        for (std::size_t k = a.size() - 1; k-- > 0;) { dp = dp * w + p; p = p * w + real(a[k]); }
        const double eD = up(pt(err) * pt(certify::binomialSup(1, up(pt(rw) / pt(rho)))) / pt(rho));
        return pad(p + z * dp, up(pt(err) + pt(absUp(z)) * pt(eD)));
    }
};

// Boxes covering the circle |z - z0| = r: the point at the middle angle of each arc, padded by the half arc length.
template <class F> void onCircle(const CI& z0, double r, std::size_t m, F&& f) {
    const double h = up(pt(r) * pt(3.141592653589794) / pt(double(m)) * pt(1 + 1e-9));
    for (std::size_t j = 0; j < m; ++j) {
        const double th = 2 * 3.141592653589793 * (double(j) + 0.5) / double(m);
        f(pad(z0 + CI{numerics::cos(I(th)) * pt(r), numerics::sin(I(th)) * pt(r)}, h));
    }
}
template <class F> double supOn(const CI& z0, double r, std::size_t m, F&& f) {
    double s = 0; onCircle(z0, r, m, [&](const CI& z) { s = std::max(s, absUp(f(z))); }); return s;
}
template <class F> double infOn(const CI& z0, double r, std::size_t m, F&& f) {
    double s = INFINITY; onCircle(z0, r, m, [&](const CI& z) { s = std::min(s, absLow(f(z))); }); return s;
}
// A lower bound of sqrt(R^2 + d) - R = d / (sqrt(R^2 + d) + R): |X^2 - Y^2| >= d and |X| <= R give |X - Y| >= this.
double sqLow(double R, double d) { return d > 0 ? dn(pt(d) / (numerics::sqrt(pt(R) * pt(R) + pt(d)) + pt(R))) : -1; }

struct Fail { std::string what; };
void need(bool ok, const char* what) { if (!ok) throw Fail{what}; }

}  // namespace

Q2Constants q2Constants(const Q2Input& in) {
    using namespace certify;
    static std::map<std::size_t, Psi> certified;   // the certified fixed point, once per L
    std::map<std::size_t, Psi>::iterator it;
    {
        static std::mutex lock;
        const std::lock_guard<std::mutex> guard(lock);
        it = certified.find(in.L);
        if (it == certified.end()) {
            const Setup st = defaultSetup(in.L);
            const FixedPoint fp = certifyFixedPoint(st);
            Psi p;
            p.c = st.k.c; p.rho = st.A.D.rho; p.err = fp.phi.err;
            for (const auto& x : fp.phi.a) p.a.push_back(x.toDouble());
            it = certified.emplace(in.L, p).first;
        }
    }
    const Psi& psi = it->second;
    const double C = psi.c, RHO = psi.rho, e = in.e1, eta = in.eta, tau = in.tau0, sig = in.sig0;
    const std::size_t m = in.arcs;
    Q2Constants q;
    q.eta = eta; q.tau0 = tau; q.sig0 = sig; q.rW = in.rW;
    const auto ab = [](const I& x) { return numerics::abs(x); };
    try {
        // 1. Scalars of g.
        const I s = psi.value(real(pt(1))).re, as = ab(s), s2 = s * s;
        const I alpha = pt(2) * psi.derivative(real(pt(1))).re, g2 = pt(2) * psi.derivative(real(pt(0))).re;
        q.s = s.mid(); q.alpha = alpha.mid();
        const double RD = up(numerics::sqrt(pt(C) + pt(RHO))), rin = dn(numerics::sqrt(pt(RHO) - pt(C)));
        const double d1 = sqLow(1, dn(pt(RHO) - pt(std::abs(1 - C)))), d0 = rin;
        const CI cC = real(pt(C)), s2c = real(s2 * pt(C));
        const CI dpc = psi.derivative(cC);
        const double dpcLow = absLow(dpc);
        // 2. The inner branch disc W: univalence and the distance of psi(dW) from D.
        q.univ = supOn(cC, in.rW, m, [&](const CI& z) { return psi.derivative(z) - dpc; }) / dpcLow;
        need(q.univ < 1, "W: psi not shown univalent");
        const double dW = infOn(cC, in.rW, m, [&](const CI& z) { const CI p = psi.value(z); return p * p - cC; }) - RHO;
        need(dW > 0, "W: psi(dW) meets D");
        q.mW = sqLow(RD, dW);
        // 3. N = psi(s^2 W) inside the disc (n0, rN); kappa0 = inf_N |g'| on its boundary circle.
        const auto branchDisc = [&](double rW, double& n0, double& rN) {
            n0 = psi.value(s2c).re.mid();
            rN = supOn(cC, rW, m, [&](const CI& z) { return psi.value(z * real(s2)) - real(pt(n0)); });
        };
        branchDisc(in.rW, q.n0, q.rN);
        const double n0 = q.n0, rN = q.rN, RN = up(pt(n0) + pt(rN));
        q.RN = RN; q.RD = RD;
        const double zNdist = up(ab(pt(n0) * pt(n0) - pt(C))), zNr = up(pt(rN) * (pt(2 * n0) + pt(rN)));
        need(dn(pt(n0) - pt(rN)) > 0 && up(pt(zNdist) + pt(zNr)) < in.rW, "N: 0 in N or N^2 outside W");
        q.mN = sqLow(RN, dn(pt(RHO) - pt(zNdist) - pt(zNr)));
        need(q.mN > 0, "N not inside D");
        const auto gPrime = [&](const CI& x) { return scale(x * psi.derivative(x * x), pt(2)); };
        q.kappa0 = infOn(real(pt(n0)), rN, m, gPrime);
        // 4. Theorem Q2 at (eta, e, tau, sig).
        // U' = the shift-neighbourhood of s D_x (D_x = {X : |X^2 - c| <= rhoX}, |X| <= Rx): x^2 in disc(s^2 c, s^2 rhoX + om).
        const auto region = [&](double Rx, double rhoX, double& RU, double& rU, double& mU, double& nu) {
            const I shift = pt(tau) + pt(sig) * pt(Rx);
            nu = up(shift / pt(dn(as)));
            RU = up(pt(up(as)) * pt(Rx) + shift);
            const I om = shift * (pt(2) * pt(up(as)) * pt(Rx) + shift);
            rU = up(pt(up(s2)) * pt(rhoX) + om);
            mU = sqLow(RU, dn(pt(RHO) - ab(s2c.re - pt(C)) - pt(rU)));
        };
        double RU, rU, mU, nu;
        region(RD, RHO, RU, rU, mU, nu);
        need(mU > 0, "U not inside D");
        const I pert = pt(eta) + pt(RU) * pt(e);
        q.rouche = dn(pt(dn(as)) * (pt(q.mW) - pt(nu)) - pert);
        need(q.rouche > 0, "inverse branch: Rouche fails");
        q.kappa = dn(pt(q.kappa0) - pert / pt(q.mN));
        need(q.kappa > 0, "kappa <= 0");
        const auto vRegion = [&](double rUx, double RNx, double& mV, double& Sg, double& supg, double& LU) {
            const double rhoV = supOn(s2c, rUx, m, [&](const CI& z) { const CI p = psi.value(z); return p * p - cC; });
            const I a = pt(eta) + pt(RNx) * pt(e);
            const double rhoV1 = up(pt(rhoV) + a * (pt(2 * RD) + a));
            mV = sqLow(RD, dn(pt(RHO) - pt(rhoV1)));
            if (!(mV > 0)) return;
            Sg = up(pt(2) * numerics::sqrt(pt(C) + pt(rhoV1)) * pt(supOn(cC, rhoV1, m, [&](const CI& z) { return psi.derivative(z); })));
            supg = supOn(cC, rhoV1, m, [&](const CI& z) { return psi.value(z); });
            LU = up(pt(2) * numerics::sqrt(s2 * pt(C) + pt(rUx)) * pt(supOn(s2c, rUx, m, [&](const CI& z) { return psi.derivative(z); })));
        };
        double mV = 0, Sg = 0, supg = 0, LU = 0;
        vRegion(rU, RN, mV, Sg, supg, LU);
        need(mV > 0, "V not inside D");
        q.S = up(pt(Sg) + pert / pt(mV));
        q.K = up(pt(q.S) / pt(q.kappa));
        const I Sf = pt(Sg) + pt(eta) / pt(mV);
        q.Delta = up((Sf * pt(RN) + pt(RU)) * pt(e));
        const I Lgam = Sf * (pt(LU) + pt(eta) / pt(mU)), Mgam = pt(supg) + pt(eta);
        const double r0 = dn(pt(dn(as)) * pt(rin)), mc = dn(pt(r0) - pt(tau));
        need(mc > 0, "tau0 too large for the disc about 0");
        const double gam2 = dn((pt(dn(ab(alpha))) - pt(eta) / pt(d1)) * (pt(dn(ab(g2))) - pt(2 * eta) / (pt(d0) * pt(d0))));
        const I M3 = pt(6) * Mgam / (pt(mc) * pt(mc) * pt(mc));
        const I taue = pt(2 * q.Delta) / (pt(mc) * pt(gam2));
        q.tauE = up(taue);
        need(up(M3 * pt(q.tauE)) < gam2, "Rouche for t fails");
        need(q.tauE <= tau, "a priori tau too small");
        const I gam2Up = (pt(up(ab(alpha))) + pt(eta) / pt(d1)) * (pt(up(ab(g2))) + pt(2 * eta) / (pt(d0) * pt(d0)));
        const double M2 = std::min(up(pt(2) * Mgam / (pt(mc) * pt(mc))), up(gam2Up + M3 * pt(q.tauE)));
        q.sigmaE = up(pt(q.Delta) + pt(q.tauE) + pt(M2) * pt(q.tauE) * pt(q.tauE) / pt(2));
        need(up(pt(eta) + pt(q.sigmaE)) <= sig, "a priori sigma bound too small");
        const I absig = pt(dn(as)) - pt(sig), absf = pt(dn(as)) - pt(eta);
        const auto couplingCN = [&](const I& Delta, const I& Lg, const I& Mg, double Rx) {
            return up((Delta + Lg * (pt(q.tauE) + pt(q.sigmaE) * pt(Rx)) + pt(q.tauE)) / absig + Mg * pt(q.sigmaE) / (absig * absf)) / e;
        };
        q.CN = couplingCN(pt(q.Delta), Lgam, Mgam, RD);
        // 5. D_out: the branch on W_out, psi there through psi(zeta) = psi(psi(s^2 zeta)^2) / s.
        const double Rout = up(numerics::sqrt(pt(C) + pt(in.rhoOut)));
        double n0o, rNo;
        branchDisc(in.rWOut, n0o, rNo);
        const double RNo = up(pt(n0o) + pt(rNo));
        need(up(ab(pt(n0o) * pt(n0o) - pt(C)) + pt(rNo) * (pt(2 * n0o) + pt(rNo))) < RHO, "N_out not inside D");
        const auto psiExt = [&](const CI& z) { const CI y = psi.value(z * real(s2)); return divide(psi.value(y * y), s); };
        const auto dpsiExt = [&](const CI& z) {
            const CI y = psi.value(z * real(s2));
            return scale(y * psi.derivative(y * y) * psi.derivative(z * real(s2)), pt(2) * s);
        };
        q.univOut = supOn(cC, in.rWOut, m, [&](const CI& z) { return dpsiExt(z) - dpc; }) / dpcLow;
        need(q.univOut < 1, "W_out: psi not shown univalent");
        const double dWo = infOn(cC, in.rWOut, m, [&](const CI& z) { const CI p = psiExt(z); return p * p - cC; }) - in.rhoOut;
        need(dWo > 0, "W_out: psi(dW_out) meets D_out");
        q.mWOut = sqLow(Rout, dWo);
        double RUo, rUo, mUo, nuo;
        region(Rout, in.rhoOut, RUo, rUo, mUo, nuo);
        need(mUo > 0, "U_out not inside D");
        const I perto = pt(eta) + pt(tau) * pt(e);
        q.roucheOut = dn(pt(dn(as)) * (pt(q.mWOut) - pt(nuo)) - perto);
        need(q.roucheOut > 0, "inverse branch on D_out: Rouche fails");
        double SgO = 0, supgO = 0, LUo = 0;
        vRegion(rUo, RNo, q.mVOut, SgO, supgO, LUo);
        need(q.mVOut > 0, "V_out not inside D");
        const I SfO = pt(SgO) + pt(eta) / pt(q.mVOut);
        q.DeltaOut = up((SfO * pt(RNo) + pt(RUo)) * pt(e));
        q.LgamOut = up(SfO * (pt(LUo) + pt(eta) / pt(mUo)));
        q.MgamOut = up(pt(supgO) + pt(eta));
        q.CNOut = couplingCN(pt(q.DeltaOut), pt(q.LgamOut), pt(q.MgamOut), Rout);
        // 6. S_K: the raw centred coupling k + R_2 per unit e (section Q.11; constants_box.py).
        const I shiftB = pt(tau) + pt(sig) * pt(Rout);
        const double sigLo = std::max(dn(pt(dn(as)) - pt(eta) - pt(q.sigmaE)), dn(pt(dn(as)) - pt(sig)));
        need(sigLo > 0, "sigma not bounded away from 0");
        const double rc = dn(shiftB - (pt(q.tauE) + (pt(eta) + pt(q.sigmaE)) * pt(Rout)));
        need(rc > 0, "segment leaves U_out: enlarge tau or sig");
        const I L1(q.LgamOut), M0(q.MgamOut), X(Rout), sl(sigLo);
        const I L2 = L1 / pt(rc);
        const I Htt = L2 / sl, Hts = X * L2 / sl + (L1 + pt(1)) / (sl * sl);
        const I Hss = X * X * L2 / sl + pt(2) * X * L1 / (sl * sl) + pt(2) * (M0 + pt(tau)) / (sl * sl * sl);
        const I ct = pt(q.tauE) / pt(e), cs = pt(q.sigmaE) / pt(e);
        q.r2 = up(pt(e) * (Htt * ct * ct + pt(2) * Hts * ct * cs + Hss * cs * cs) / pt(2));
        q.Sk = up(pt(q.DeltaOut) / pt(e) / sl);
        q.SK = up(pt(q.Sk) + pt(q.r2));
        q.holds = true;
    } catch (const Fail& f) {
        q.failure = f.what;
    } catch (const std::domain_error& ex) {
        q.failure = ex.what();
    }
    return q;
}

double transverseConstant(const Q2Constants& q, double e1, std::size_t m) {
    if (!q.holds) throw std::invalid_argument("transverse constant: the Q2 constants do not hold");
    const I kappa(q.kappa), mN(q.mN);
    if (m == 0) return up(pt(q.S) / kappa);
    const I M = I(std::max(up(pt(1) / kappa), up(pt(1) + pt(e1) * pt(q.RD) / (kappa * mN))));
    return up((pt(q.S) + pt(e1)) * M * (pt(1) + pt(e1) * pt(q.RN) / mN));
}

Q2Constants q2LargestEta(Q2Input in, double eta0, double step, double etaMax) {
    Q2Constants best;
    best.failure = "no parameters pass at the first eta";
    for (double eta = eta0; eta <= etaMax + 1e-15; eta += step) {
        bool found = false;
        for (double rW : {1.40, 1.45, 1.48})
            for (double tau : {0.0002, 0.0005, 0.001})
                for (double ds : {0.0005, 0.001, 0.002, 0.004}) {
                    in.eta = eta; in.tau0 = tau; in.sig0 = eta + ds; in.rW = rW;
                    const Q2Constants q = q2Constants(in);
                    if (q.holds && (!found || q.SK < best.SK)) { best = q; found = true; }
                }
        if (!found) break;
    }
    return best;
}

}  // namespace dynsyslab::core
