// Constants of the Huberman-Rudnick theorems (core/HrConstants.hpp; docs/architecture/HR_CONSTANTS.md). Port of
// research/pendulum-atlas/hr_constants/{c0,trap,eigvec}.py: the exact-rational arithmetic there is replaced by
// outward-rounded intervals (numerics/Interval.hpp; Moore 1966). Cone certificates: certify::certifyCone (Chapter Q,
// Theorem Q5). Lemma S of Chapter Q for d_K; Cauchy's estimate for derivatives of the error ball (Ahlfors 1979).
// Lanford (1982) for g; Huberman & Rudnick (1980) for the theorems the constants serve.
#include <dynsyslab/core/HrConstants.hpp>

#include <dynsyslab/core/ForwardChart.hpp>
#include <dynsyslab/numerics/Interval.hpp>

#include "certify/Certificates.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>

namespace dynsyslab::core {
using numerics::Interval;

std::vector<ConeRow> certifyConeRows(std::size_t L, const std::vector<double>& radii, double tailWeight) {
    using namespace certify;
    const Setup s = defaultSetup(L);
    const FixedPoint fp = certifyFixedPoint(s);
    std::vector<ConeRow> out;
    for (double r : radii) {
        const ConeCertificate c = certifyCone(s, fp.phi, r, tailWeight);
        out.push_back({r, c.mu, c.beta, c.gamma, c.theta, c.Omega, c.rateA, c.rateB, c.rateC, c.rateD, c.graphGap});
    }
    return out;
}

namespace {
double hi(const Interval& x) { return x.hi; }
}  // namespace

C0Table hrC0(const std::vector<ConeRow>& rowsIn, const HrBox& box, const std::vector<double>& margins) {
    std::vector<ConeRow> rows = rowsIn;
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) { return a.r < b.r; });
    const auto find = [&](double r) -> const ConeRow& {
        for (const auto& x : rows) if (x.r == r) return x;
        throw std::invalid_argument("hr_constants: no cone row at radius " + std::to_string(r));
    };
    // the smallest certified radius >= r (rates and bounds grow with r); the r = 0 row holds at g only
    const auto rowAt = [&](double r) -> const ConeRow& {
        for (const auto& x : rows) if (x.r > 0 && x.r >= r) return x;
        throw std::invalid_argument("hr_constants: radius outside the certified rows");
    };
    const double p = box.inputPad;
    const auto U = [&](double x) { return Interval(numerics::roundUp(x * (1 + p) + 1e-300)); };   // upper bound, as an exact point
    const auto Dn = [&](double x) { return Interval(numerics::roundDown(x * (1 - p))); };
    const ConeRow& big = find(box.r1);
    const ConeRow& g0 = find(0);
    const Interval CN(box.CN), K(box.K), b0(box.b0), delta(box.deltaLow);
    const auto rhof = [&](double r) { return Interval(box.etaMax) / Interval(box.c1) - Interval(2) * Interval(r); };   // lower bound used below
    const auto rhofLow = [&](double r) { return Interval(rhof(r).lo); };
    // The cone weight and x2: Theorem Q4 (lambda = 16 C / Omega, x2 = 2 C / lambda) or Theorem Q4' (section Q.11).
    const Interval Om = Dn(big.Omega);
    if (box.q4prime && !(2 * box.b0 <= box.eMax)) throw std::invalid_argument("hr_constants: Theorem Q4' needs 2 b0 <= e1");
    const Interval Cprime(hi(CN * Interval(box.eMax) / Interval((Interval(box.eMax) - b0).lo)));
    const Interval lam = box.q4prime ? Interval(numerics::roundDown(std::sqrt((Cprime * rhofLow(box.r1) / (Interval(2) * K * b0 * b0)).lo)))
                                     : Interval(16) * CN / Om;
    const Interval x2 = box.q4prime ? Interval(hi(Cprime / lam)) : Interval(2) * CN / lam;
    const Interval CNw(box.q4prime && box.CNw > 0 ? std::min(box.CNw, box.CN) : box.CN);
    const Interval x1big = CN * b0 / rhofLow(box.r1);
    const Interval gm(((Dn(big.mu) - U(big.beta)) - Interval(2) * x1big - x2).lo);   // growth of cone differences (lower)
    const Interval xs(hi(U(g0.gamma) / Interval((delta - U(g0.theta)).lo)));
    const Interval q0(hi(U(g0.theta) + xs * U(g0.beta)));
    const Interval beta0 = U(g0.beta);
    const Interval Ceps(hi(CN * Interval(box.eMax) / Interval((Interval(box.eMax) - b0).lo)));
    const Interval LA(hi(U(big.A) + U(big.B))), LCD(hi(U(big.C) + U(big.D)));
    std::vector<Interval> bs{b0};
    for (int i = 0; i < 5; ++i) bs.push_back(Interval(hi(K * bs.back() * bs.back())));
    std::vector<Interval> sig{Interval(0)};
    for (int i = 0; i < 5; ++i)
        sig.push_back(Interval(hi((Interval(2) * K * bs[std::size_t(i)] * bs[std::size_t(i)] / rhofLow(box.r1) +
                                   Interval(4) * K * bs[std::size_t(i)] * sig[std::size_t(i)]) / gm)));
    Interval sumSig = sig.back(), sumX1 = CN * bs.back() / rhofLow(box.r1);   // geometric tails (ratio below 1/2)
    double sigMax = 0;
    for (const auto& x : sig) { sumSig += x; sigMax = std::max(sigMax, x.hi); }
    for (const auto& b : bs) sumX1 += CN * b / rhofLow(box.r1);
    sumSig = Interval(sumSig.hi); sumX1 = Interval(sumX1.hi);
    C0Table t;
    t.L2 = LA.hi; t.LCD = LCD.hi; t.growth = gm.lo; t.eigenvectorShift = xs.hi; t.q0 = q0.hi; t.beta0 = beta0.hi;
    t.sumSigma = sumSig.hi; t.sumX1 = sumX1.hi;
    const Interval r1(box.r1);
    for (double mm : margins) {
        const Interval m(mm);
        // stable orbit: s_0 = r1 - m, s_{i+1} <= (G + T)(R) s_i with the certificate of radius R >= s_i
        double s = (r1 - m).hi, kappa = 0;
        Interval sumS(0), Ls(0);
        int first = 0;
        if (box.q4prime) {
            // Theorem Q4': ||s|| = max(N(w), lambda e) may exceed r1 at the start (lambda b0 > r1 is allowed), so step 0 is
            // bounded in box coordinates: F^s and F lie in the convex box, rho_0 <= r1, and the term L2(R_0) s_0 is taken at
            // s_0 = r1 (an upper bound of r1 - m). Then N(w_1) <= gamma |u_0| + theta N(w_0) + C_w b0 (H1 on the 1-D box plus
            // the E-part of the coupling) and |u_1| = |h(s_1)| <= ||s_1|| (h is 1-Lipschitz through F*), with
            // lambda e_1 <= lambda K b0^2, so s_1 = max(gamma r1 + theta r1 + C_w b0, lambda K b0^2), and the cone
            // recursion runs from i = 1.
            s = box.r1;
            sumS += Interval(s);
            Ls += (U(big.A) + U(big.B)) * Interval(s);
            s = std::max((U(big.gamma) * r1 + U(big.theta) * r1 + CNw * b0).hi, (lam * K * b0 * b0).hi);
            if (!(s < box.r1)) throw std::runtime_error("hr_constants: the first step of the stable orbit leaves the box");
            first = 1;
        }
        for (int i = first; i < 400; ++i) {
            sumS += Interval(s);
            const ConeRow& rS = rowAt(s);
            const ConeRow& rL = rowAt(std::min((Interval(s) + m).hi, box.r1));
            Ls += (U(rL.A) + U(rL.B)) * Interval(s);
            const Interval b = bs[std::size_t(std::min(i, 5))];
            const Interval G = U(rS.gamma) + CN * b / rhofLow(rS.r) + lam * K * b * b / rhofLow(rS.r);
            const Interval T = U(rS.theta) + CN * b / rhofLow(rS.r) + x2 + lam * K * b * b / rhofLow(rS.r) + Interval(4) * K * b;
            kappa = (G + T).hi;
            if (!(kappa < 1)) throw std::runtime_error("hr_constants: the stable orbit does not contract");
            s = (Interval(s) * Interval(kappa)).hi;
            if (s < 1e-40) break;
        }
        const Interval tail(hi(Interval(s) / Interval((Interval(1) - Interval(kappa)).lo)));
        sumS = Interval(hi(sumS + tail));
        Ls = Interval(hi(Ls + LA * tail));
        const Interval sumD(hi(m * gm / Interval((gm - Interval(1)).lo)));
        const Interval sumRho = sumS + sumD;
        const Interval denom((Interval(1) - q0 / gm).lo);
        const Interval sumZeta(hi((xs + ((LCD + xs * LA) * sumRho + (Interval(1) + xs) * (Interval(2) * sumX1 + Ceps * sumSig)) / gm) / denom));
        const Interval lnC0 = (Ls + LA * sumD + Interval(2) * sumX1 + beta0 * sumZeta + Ceps * sumSig) / delta;
        const Interval yMax = (LA * r1 + Interval(2) * CN * b0 / rhofLow(box.r1) + beta0 * (xs + (LCD + xs * LA) * r1 / gm) / denom +
                               Ceps * Interval(sigMax)) / delta;
        t.rows.push_back({mm, sumS.hi, sumD.hi, Ls.hi, lnC0.hi, std::exp(lnC0.hi) * (1 + 1e-12), yMax.hi, sumZeta.hi});
    }
    return t;
}

HrBox hrBoxQ4Prime(double r1, double b0) {
    HrBox b;
    b.r1 = r1; b.b0 = b0; b.K = 3.0388; b.CN = 1714.24; b.CNw = 1452.40; b.eMax = 1e-6; b.q4prime = true;
    return b;
}

namespace {
// g and g' on an interval of x >= 0: psi(c + w) = sum q_k w^k + E, |E| <= err on |w| <= rho (certified), g(x) = psi(x^2),
// g' = 2 x psi'(x^2); the error's derivative by Cauchy, err / (rho - |w|).
struct GValue { Interval g, dg; };
GValue gOn(const FeigenbaumG& G, Interval x) {
    const Interval z = x * x, w = z - Interval(G.c);
    if (!(w.mag() < G.rho)) throw std::domain_error("hr_constants: x^2 leaves the disc of g");
    Interval v(0), dv(0);
    double im = 0, dim = 0;
    for (std::size_t k = G.q.size(); k-- > 0;) {
        v = v * w + G.q[k].re;
        if (k > 0) dv = dv * w + G.q[k].re * Interval(double(k));
        im = numerics::roundUp(im * w.mag() + G.q[k].im.mag());
        if (k > 0) dim = numerics::roundUp(dim * w.mag() + G.q[k].im.mag() * double(k));
    }
    const double e = numerics::roundUp(G.err + im), de = numerics::roundUp(G.err / numerics::roundDown(G.rho - w.mag()) + dim);
    v = v + Interval(-e, e);
    dv = dv + Interval(-de, de);
    return {v, Interval(2) * x * dv};
}
double sqrtDown(double x) { return numerics::roundDown(numerics::roundDown(std::sqrt(x)) * (1 - 1e-16)); }
double sqrtUp(double x) { return numerics::roundUp(numerics::roundUp(std::sqrt(x)) * (1 + 1e-16)); }
}  // namespace

TrapResult hrTrap(double r1, double b0, int pieces, double c1) {
    const FeigenbaumG G = certifiedFeigenbaumG();
    TrapResult t;
    t.r1 = r1; t.b0 = b0;
    t.etaD = (Interval(2) * Interval(c1) * Interval(r1)).hi;   // sup_D |f - g| <= c1 N(f - g) <= 2 c1 r1 (Theorem Q5)
    const double RD = sqrtUp((Interval(G.c) + Interval(G.rho)).hi);
    t.b = std::ceil((Interval(1) + Interval(t.etaD) + Interval(2) * Interval(b0)).hi * 1e4) / 1e4;   // sup_I g = g(0) = 1
    t.eta = (Interval(t.etaD) + Interval(t.b) * Interval(b0)).hi;
    t.infG = INFINITY; t.supG = -INFINITY;
    for (int k = 0; k < pieces; ++k) {   // I = [a, b] with |a| < b lies in [-b, b], and g is even
        const Interval x(numerics::roundDown(t.b * k / pieces), numerics::roundUp(t.b * (k + 1) / pieces));
        const auto v = gOn(G, x);
        t.infG = std::min(t.infG, v.g.lo); t.supG = std::max(t.supG, v.g.hi); t.supDg = std::max(t.supDg, v.dg.mag());
    }
    t.a = std::floor((Interval(t.infG) - Interval(t.eta)).lo * 1e4) / 1e4;
    if (!(-t.a < t.b)) throw std::runtime_error("hr_constants: the trapping interval is not inside [-b, b]");
    t.marginTop = (Interval(t.b) - Interval(t.supG) - Interval(t.eta)).lo;
    t.marginBottom = (Interval(t.infG) - Interval(t.eta) - Interval(t.a)).lo;
    t.trapping = t.marginTop >= 0 && t.marginBottom >= 0;
    // d_K by lemma S: |x - Y| >= sqrt(t^2 + d(t)) - t with d(t) = rho - |t^2 - c|, minimized over pieces of t in [0, b]
    t.dK = INFINITY;
    for (int k = 0; k < pieces; ++k) {
        const double tl = numerics::roundDown(t.b * k / pieces), th = numerics::roundUp(t.b * (k + 1) / pieces);
        const double dev = std::max((Interval(tl) * Interval(tl) - Interval(G.c)).mag(), (Interval(th) * Interval(th) - Interval(G.c)).mag());
        const double d = (Interval(G.rho) - Interval(dev)).lo;
        const double val = (Interval(sqrtDown((Interval(tl) * Interval(tl) + Interval(d)).lo)) - Interval(th)).lo;
        t.dK = std::min(t.dK, val);
    }
    const Interval dK(t.dK);
    const Interval MK = Interval(1) + Interval(t.supDg) + Interval(t.etaD) / dK + Interval(b0) * (Interval(1) + Interval(RD) / dK);
    t.MK = MK.hi;
    t.lnMK = numerics::roundUp(std::log(t.MK) * (1 + 1e-12));
    return t;
}

UnstableEigenvector hrUnstableEigenvector(int n, int M, double r, int iterations) {
    using C = std::complex<double>;
    const FeigenbaumG G = certifiedFeigenbaumG();
    const double c = G.c, rho = G.rho;
    std::vector<double> q;
    for (const auto& x : G.q) q.push_back(x.re.mid());
    const auto pv = [](const std::vector<double>& p, C w) { C s = 0; for (std::size_t k = p.size(); k-- > 0;) s = s * w + p[k]; return s; };
    const auto psi = [&](C z) { return pv(q, z - c); };
    const auto dpsi = [&](C z) { C s = 0; for (std::size_t k = q.size(); k-- > 1;) s = s * (z - c) + double(k) * q[k]; return s; };
    const C s = psi(1.0);
    std::vector<C> z(std::size_t(M), 0);
    for (int j = 0; j < M; ++j) z[std::size_t(j)] = c + std::polar(r, 2 * 3.14159265358979323846 * j / M);
    const auto H = [&](const std::vector<double>& h, C zz) { return zz * pv(h, zz - c); };
    const auto D = [&](const std::vector<double>& h) {   // DR(g) on even tangents, sampled on the circle, back to coefficients
        std::vector<C> hn(static_cast<std::size_t>(M));
        for (int j = 0; j < M; ++j) {
            const C zz = z[std::size_t(j)], y = psi(s * s * zz);
            const C out = (H(h, y * y) + 2.0 * y * dpsi(y * y) * H(h, s * s * zz)) / s + H(h, 1.0) / s * (2.0 * zz * dpsi(zz) - psi(zz));
            hn[std::size_t(j)] = out / zz;
        }
        std::vector<double> a(static_cast<std::size_t>(n));
        for (int k = 0; k < n; ++k) {
            C acc = 0;
            for (int j = 0; j < M; ++j) acc += hn[std::size_t(j)] * std::polar(1.0, -2 * 3.14159265358979323846 * double(j) * k / M);
            a[std::size_t(k)] = (acc / double(M)).real() / std::pow(r, k);
        }
        return a;
    };
    std::vector<double> h(static_cast<std::size_t>(n), 0.0);
    h[0] = 1;
    double lam = 0;
    for (int it = 0; it < iterations; ++it) {
        auto next = D(h);
        const double nn = pv(next, -c).real();
        lam = nn / pv(h, -c).real();
        for (auto& x : next) x /= nn;
        h = next;
    }
    UnstableEigenvector out;
    out.eigenvalue = lam;
    out.coefficients = h;
    double sum = 0;
    for (int j = 0; j < n; ++j) sum += std::abs(h[std::size_t(j)]) * std::pow(rho, j);
    out.plainNorm = (c + rho) * sum;
    return out;
}

}  // namespace dynsyslab::core
