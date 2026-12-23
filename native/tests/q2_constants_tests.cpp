// Tests of core/Q2Constants.hpp: the Theorem Q2 constants in interval arithmetic against the exact-rational reference
// (research/koopman-renormalization/planar-quant/constants_box.py), and the first eta at which they fail.
#include <dynsyslab/core/PlanarBox.hpp>
#include <dynsyslab/core/Q2Constants.hpp>

#include <cmath>
#include <cstdio>

namespace {
int failures = 0;
void check(bool ok, const char* what) {
    std::printf("%s %s\n", ok ? "ok  " : "FAIL", what);
    if (!ok) ++failures;
}
void print(const dynsyslab::core::Q2Constants& q) {
    std::printf("eta %.4g tau0 %.4g sig0 %.4g r_W %.3g: holds %d (%s) K %.5g S_K %.5g (S_k %.5g r2 %.4g) C_N %.5g C_N,out %.5g "
                "Rouche %.4g out %.4g m_W %.5g univ %.4f univ_out %.4f\n",
                q.eta, q.tau0, q.sig0, q.rW, int(q.holds), q.failure.c_str(), q.K, q.SK, q.Sk, q.r2, q.CN, q.CNOut, q.rouche,
                q.roucheOut, q.mW, q.univ, q.univOut);
}
}  // namespace

int main() {
    using namespace dynsyslab::core;
    Q2Input in;
    in.arcs = 1024;
    in.eta = 0.008; in.tau0 = 0.001; in.sig0 = 0.012;
    const Q2Constants a = q2Constants(in);
    print(a);
    check(a.holds, "Q2 constants hold at eta 0.008 (constants_box.py: K 3.0388, S_K 20.842)");
    check(std::abs(a.s + 0.399535) < 1e-5, "s = g(1) = -0.399535");
    check(a.K <= 3.0388 && a.K > 2.7, "K at most the exact-rational reference 3.0388 (sup on the circle is sharper than the l1 bound)");
    check(a.SK <= 20.842 && a.SK > 15, "S_K at most the exact-rational reference 20.842");
    check(a.holds && a.univOut < 1, "psi univalent on W_out (radius 1.8, beyond the certified disc, through the fixed-point equation)");
    // Theorem Q1_n: K_n in dimension 2 + m (NDIM.md section 3.2; float estimate 4.237 with the script's S = 4.2363)
    const double K0 = transverseConstant(a, in.e1, 0), K1 = transverseConstant(a, in.e1, 1);
    std::printf("K (m = 0) %.6g, K_n (m >= 1) %.6g, S %.6g, kappa %.6g\n", K0, K1, a.S, a.kappa);
    check(std::abs(K0 - a.K) <= 1e-12 * a.K, "m = 0: K_n is the planar K = S / kappa");
    check(K1 >= a.S && K1 <= 4.237, "m >= 1: S <= K_n <= 4.237");
    // Theorem Q4'_n: K enters only x3, x4, so b0 on the certified row r1 = 0.0015 changes in the fourth digit at most
    PlanarBoxInput box;
    box.mu = 4.65819; box.beta = 1.788e-3; box.gamma = 0.094198; box.theta = 0.411251; box.r1 = 0.0015; box.c1 = 1 + 1e-14;
    box.CNsharp = 1714.24; box.CNsharpW = 1452.40; box.e1 = 1e-6; box.etaMax = 0.008;
    box.K = 3.0388;
    const double bPlane = planarBoxQ4Prime(box).b0;
    box.K = K1;
    const PlanarBoxResult nd = planarBoxQ4Prime(box);
    std::printf("Q4'_n at r1 0.0015: b0 plane %.5g, dimension n %.5g (%s)\n", bPlane, nd.b0, nd.binding.c_str());
    check(nd.holds && std::abs(nd.b0 / bPlane - 1) < 2e-3, "Theorem Q4'_n: b0 within 0.2 percent of the planar b0");
    // item 2(d): ||T||_omega = max_i sum_j |T_ij| w_j / w_i, w = (1, omega, ...); m = 0 is |d_y eps|
    const double e2 = transverseSize({{1e-7, 2e-7}, {4e-7, 3e-7}}, 2);   // rows 1e-7 + 4e-7, 2e-7 + 3e-7
    check(e2 >= 5e-7 && e2 <= 5e-7 * (1 + 1e-12), "transverse size: weighted row sums (omega = 2)");
    check(std::abs(transverseSize({{3e-7}}, 5) / 3e-7 - 1) < 1e-12, "transverse size: m = 0 is the planar Jacobian bound");
    in.eta = 0.014; in.sig0 = 0.018;
    const Q2Constants b = q2Constants(in);
    print(b);
    check(b.holds, "Q2 constants hold at eta 0.014 (constants_box.py: K 3.2193, S_K 24.044)");
    in.sig0 = 0.014 + 1e-9;
    const Q2Constants c = q2Constants(in);
    print(c);
    check(!c.holds && !c.failure.empty(), "a priori sigma bound below eta + sigma_e fails, with its reason");
    std::printf("%s\n", failures ? "FAILED" : "all passed");
    return failures ? 1 : 0;
}
