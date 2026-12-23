// The bound-period constants c_1, B and the exponent of an even unimodal map whose critical orbit lands on a repelling fixed point p after
// k0 steps (statement and definitions: core/ClassMLanding.hpp; the lemma is HR-O2-O3-2026-12-21.md Lemma 3). The proof, in the form computed:
//
//  1. f^k0(x) - p = z Psi'(zeta), z = x^2, zeta in [0, z], where Psi(z) = f^k0(sqrt z) is analytic and Psi(0) = p (the landing). So |y_0| lies in
//     [A_lo, A_hi] r^2 for the hull of Psi' over [0, delta_1^2], and (f^k0)'(x) = 2 x Psi'(z) has modulus >= 2 A_lo r. Psi' is the product of
//     Phi'(z) and f'(x_j) along the chain x_1 = Phi(z), x_(j+1) = Phi(x_j^2): no quotient by x.
//  2. y_(k+1) = f(p + y_k) - p = rho(y_k) y_k with rho(y) = mean of f' over the segment [p, p + y]; |rho(y)| >= mu(s) = inf |f'| over
//     |t - p| <= s for |y| <= s (interval evaluation over the box [P - s, P + s], P the enclosure of p). Hence |y_k| >= mu^k |y_0|, and the exit time
//     n = min{k : |y_k| >= r_*} obeys n <= k1 + N_mid, k1 <= 1 + ln(r_deep / |y_0|) / ln mu_deep, N_mid = ceil(ln(r_*/r_deep) / ln mu_*).
//  3. f'(p + y_k) = rho(y_k) kappa_k with |log |kappa_k|| <= K |y_k| (mean value theorem for rho = f'(xi) and for log f'; K = sup |f''| / inf |f'|),
//     prod rho(y_k) = y_n / y_0 exactly, and sum_(k<n) |y_k| <= r_* mu_* / (mu_* - 1). So |(f^T)'(x)| >= 2 A_lo r (r_* / (A_hi r^2)) e^(-K r_* mu_*/(mu_*-1)).
// The Koenigs conjugacy near p (Koenigs 1884; Milnor, Dynamics in One Complex Variable) is what these estimates make explicit.
#include "certify/ClassM.hpp"

#include <algorithm>
#include <cmath>

namespace dynsyslab::core::certify {
namespace {
double down(double x) { return numerics::roundDown(x); }
double upd(double x) { return numerics::roundUp(x); }
// ln x within 1e-13 relative, rounded down (x > 1) or up as asked.
double lnDown(double x) { return down(std::log(x) - 1e-13 * std::abs(std::log(x)) - 1e-300); }
double lnUp(double x) { return upd(std::log(x) + 1e-13 * std::abs(std::log(x)) + 1e-300); }
}  // namespace

void classMBoundPeriod(const MapEval& f, const ClassMOptions& o, ClassMResult& r) {
    const auto fail = [&](const std::string& note) { r.boundPeriodHolds = false; r.boundPeriodNote = note; };
    const int k0 = o.landingSteps;
    const double d1 = o.delta1, rStar = o.rStar, rDeep = std::min(o.rDeep, o.rStar);
    // 1. the first k0 steps from the critical point, over z = x^2 in [0, delta_1^2]
    const Interval z(0, upd(d1 * d1));
    Interval x = f.phi(z), dPsi = f.phiPrime(z);
    for (int j = 1; j < k0; ++j) {
        if (!(lowerAbs(x) > d1)) return fail("f^" + std::to_string(j) + "(x) is is inside C: delta1 is too large for this critical orbit");
        dPsi = f.jets(x).d1 * dPsi;      // Psi' = Phi'(z) prod f'(x_j)
        x = f.phi(x * x);
    }
    r.aLow = lowerAbs(dPsi);
    r.aHigh = upperAbs(dPsi);
    if (!(r.aLow > 0)) return fail("Psi' contains 0 on [0, delta1^2]: f^k0 is not a nondegenerate quadratic at the critical point");
    r.hLow = down(2 * r.aLow);
    if (!(upd(r.aHigh * upd(d1 * d1)) < rStar)) return fail("A_hi delta1^2 >= r_*: the first landing is already outside the linear scale");
    // the landing point: the chain at z = 0
    Interval P = f.phi(Interval(0));
    for (int j = 1; j < k0; ++j) P = f.phi(P * P);
    // 2. multipliers on |t - p| <= s
    const auto at = [&](double s) { return f.jets(Interval(P.lower() - s, P.upper() + s)); };
    const MapJets deep = at(rDeep), star = at(rStar);
    r.muDeep = lowerAbs(deep.d1);
    r.muStar = lowerAbs(star.d1);
    if (!(r.muDeep > 1 && r.muStar > 1)) return fail("|f'| is not > 1 on |t - p| <= r_*: p is not repelling on that scale (lower r_*)");
    const double reach = upd(upperAbs(star.d1) * rStar);   // |y_n| <= L r_*
    if (!(down(lowerAbs(P) - reach) > d1)) return fail("the exit point can enter C: lower r_*");
    // 3. distortion
    r.K = upd(upperAbs(star.d2) / r.muStar);
    const double sumY = upd(rStar * r.muStar / down(r.muStar - 1));   // >= sum |y_k|
    r.kappaProduct = down(std::exp(-upd(r.K * sumY)) * (1 - 1e-13));
    r.c1 = down(down(2 * down(r.aLow / r.aHigh)) * down(rStar * r.kappaProduct));
    // exponent and B
    const double lnA = lnDown(r.muDeep), lnS = lnDown(r.muStar);
    r.exponent = upd(2 / lnA);
    const double nMid = std::ceil(upd(lnUp(rStar / rDeep) / lnS));
    const double a = lnUp(upd(rDeep / r.aLow));
    r.B = upd(upd(double(k0) + 1 + nMid) + upd(std::max(0.0, a) / lnA));
    r.boundPeriodHolds = r.c1 > 0;
    r.boundPeriodNote = r.boundPeriodHolds ? "" : "c_1 is 0";
}

ClassMResult classMLanding(const MapEval& f, const ClassMOptions& o) {
    ClassMResult r;
    r.event = o.event; r.delta1 = o.delta1; r.lambdaStar = o.lambdaStar; r.domain = o.domain;
    classMLandingConstant(f, o, r);
    if (r.budgetExhausted) return r;
    classMBoundPeriod(f, o, r);
    r.computed = true;
    const double lam = o.lambdaStar;
    const bool usable = r.weightsConverged && r.imageInDomain && r.boundPeriodHolds && r.a1 > 0 && r.c1 > 0 && lam > 0 && lam <= 0.25;
    if (usable) {
        const double base = std::log(r.a1) + std::log(r.c1) - lam * r.B - (1 - 4 * lam) * std::log(o.delta1);
        r.sMarginLog = base - 1e-9;   // a rounding allowance far above the double error of the logarithms
        r.sRatio = std::exp(base);
        r.sHolds = r.sMarginLog > 0 && r.exponent <= 4;   // the literal (S) uses r^(-4 lambda) >= e^(lambda T) / e^(lambda B), valid when 2 / ln mu <= 4
        if (1 - r.exponent * lam >= 0) {
            r.sSharpMarginLog = std::log(r.a1) + std::log(r.c1) - lam * r.B - (1 - r.exponent * lam) * std::log(o.delta1) - 1e-9;
            r.sSharpHolds = r.sSharpMarginLog > 0;
        }
    }
    return r;
}

}  // namespace dynsyslab::core::certify
