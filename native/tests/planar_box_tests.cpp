// Tests of core/PlanarBox.hpp: Theorem Q4' and the centred coupling of Chapter Q (section Q.11).
#include <dynsyslab/core/PlanarBox.hpp>

#include "../src/certify/BallSeries.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace {
int failures = 0;
void check(bool ok, const char* what) {
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what);
    if (!ok) ++failures;
}
}  // namespace

// divideByRoot: f = (w^n - (-c0)^n) + (w + c0) vanishes at -c0. Its first L coefficients form the polynomial part and
// E = w^n (n >= L) the error ball, so p(-c0) = -(-c0)^n is not 0: the remainder of the synthetic division equals -E(-c0).
// The true quotient is 1 + (w^n - (-c0)^n) / (w + c0); its distance to the computed polynomial (here 1) is
// (rho^n - c0^n) / (rho - c0), which must lie inside the error ball ||E|| / (rho - c0) = rho^n / (rho - c0), and nearly
// fill it. An implementation that dropped the division of E by (w + c0), or bounded it by ||E|| / rho, fails this.
void divideByRootGate() {
    using namespace dynsyslab::core::certify;
    const double rho = 1.5, c0 = 0.7;
    const std::size_t L = 10, n = 30;
    Disk D; D.rho = rho; D.length = L;
    Ball f(L);
    f.a[0] = Interval(c0) - Interval(std::pow(-c0, double(n)));
    f.a[1] = Interval(1);
    f.err = D.weight(n);   // ||w^n||
    const Ball q = D.divideByRoot(f, c0);
    double polyDistance = std::abs(q.a[0].mid() - 1) * 1 + q.a[0].r;   // the true quotient's polynomial part is 1
    for (std::size_t k = 1; k < q.a.size(); ++k) polyDistance += q.a[k].mag() * std::pow(rho, double(k));
    double truth = 0;   // || (w^n - (-c0)^n) / (w + c0) || = sum_{k<n} c0^(n-1-k) rho^k
    for (std::size_t k = 0; k < n; ++k) truth += std::pow(c0, double(n - 1 - k)) * std::pow(rho, double(k));
    std::printf("divideByRoot: true remainder norm %.6g, error ball %.6g (ratio %.6f), polynomial part off by %.3g\n", truth, q.err,
                truth / q.err, polyDistance);
    check(truth + polyDistance <= q.err * (1 + 1e-12), "divideByRoot: the true quotient lies in the ball (remainder p(-c0) = -E(-c0) is covered)");
    check(truth > 0.99 * q.err, "divideByRoot: the bound ||E|| / (rho - c0) is attained to 1 percent (no slack to drop)");
    check(truth > D.weight(n) / rho, "divideByRoot: a bound ||E|| / rho would fail");
}

int main() {
    using namespace dynsyslab::core;
    divideByRootGate();
    // 1. The original Theorem Q4 at the published numbers reproduces b0 = 1.57e-9 (Chapter Q, section Q.7).
    PlanarBoxInput in;
    in.mu = 4.658; in.beta = 0.00179; in.gamma = 0.0943; in.theta = 0.4113; in.r1 = 0.0015; in.c1 = 1 + 1e-14;
    in.CNsharp = 2.935e4; in.K = 3.088; in.e1 = 5e-4; in.etaMax = 0.008;
    const double old = planarBoxQ4(in);
    std::printf("Q4: b0 = %.4g\n", old);
    check(std::abs(old / 1.57e-9 - 1) < 0.01, "Theorem Q4 reproduces b0 = 1.57e-9");
    // 2. Theorem Q4' with the same constants: only the box and the allocation change.
    const PlanarBoxResult q = planarBoxQ4Prime(in);
    std::printf("Q4': b0 = %.4g lambda %.3g x1 %.3g x2 %.3g x3 %.3g x4 %.3g binding %s\n", q.b0, q.lambda, q.x1, q.x2, q.x3, q.x4,
                q.binding.c_str());
    check(q.holds && q.b0 > 10 * old, "Theorem Q4' holds with b0 more than 10 times the old one at the same C_N^#");
    check(q.marginMG > 0 && q.M - q.G > 1, "M - G > 1 is checked");
    const PlanarBoxResult over = planarBoxAt(in, 1.5 * q.b0);
    check(!over.holds, "the inequalities fail at 1.5 b0 (b0 is the largest)");
    // Lemma S: the smallest admissible slope satisfies both inequalities and is far below Q4's slope 1 (r1 0.0015: 0.01997).
    {
        const double sg = q.slope;
        std::printf("Lemma S: sigma %.5g (slope_u %.5g)\n", sg, q.slopeU);
        check(sg > 0 && sg < 0.05 && q.G * sg * sg - (q.M - q.T) * sg + q.B <= 0 && q.M - q.B / sg > 1,
              "Lemma S: admissible slope sigma < 0.05 (the stable manifold is almost flat)");
        PlanarBoxInput an = in;
        an.ru = in.r1 / 4;
        const PlanarBoxResult qa = planarBoxAt(an, 0.25 * q.b0);
        check(!qa.holds || std::abs(qa.slopeU - qa.slope / 4) <= 1e-12 + 1e-9 * qa.slope, "anisotropic: slope_u = sigma ru / r1");
    }
    // 3. The centred coupling at the chapter's ball: N(beta_f), N(alpha_f) enclosed; C_N^# per unit S_K.
    const CentredCouplingResult c = centredCoupling(20, 1.5e-3, 0.008, 1.0, 2.2);
    std::printf("centred: c2sharp %.5g (u %.4g, w %.4g) N(beta) %.5g (at g %.4g) N(alpha) %.5g (at g %.4g) |Rf''(0)| >= %.5g factor %.5g (w %.5g)\n",
                c.c2sharp, c.c2sharpU, c.c2sharpW, c.normBeta, c.normBetaG, c.normAlpha, c.normAlphaG, c.secondDerivativeLow, c.factor, c.factorW);
    check(std::isfinite(c.factor) && c.factor > 2 * c.c2sharp, "the centred factor is finite and includes 2 c2sharp");
    check(c.secondDerivativeLow > 1, "(R f)''(0) is bounded away from 0 on the ball");
    check(c.normBeta <= 1.5 * c.normBetaG && c.normAlpha <= 2 * c.normAlphaG,
          "centred form: N(beta_f), N(alpha_f) on the ball stay near their values at g (the direct ball bound is ~7x larger)");
    check(c.c2sharpU + c.c2sharpW >= c.c2sharp && c.c2sharpW < c.c2sharp, "split Parseval constants: c2U + c2W >= c2sharp > c2W");
    // |(R f)''(0)| at g is |g''(0)| = 3.0553 (Chapter Q, section Q.4): the ball of radius 0.008 keeps it near that.
    check(c.secondDerivativeLow < 3.06, "(R f)''(0) lower bound is below |g''(0)|");
    std::printf("%d failure(s)\n", failures);
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
