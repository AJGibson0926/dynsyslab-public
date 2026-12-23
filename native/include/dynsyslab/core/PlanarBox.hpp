#pragma once
// The certified box of the planar (Henon-like) renormalization step: Theorem Q4' of Chapter Q
// (docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md, section Q.11; docs/architecture/PLANAR_BOX.md).
//
// Two improvements over Theorem Q4 as first stated:
//  1. The centred coupling. The coupling Xi = f_new - R f of Theorem Q2 is written exactly as
//         Xi = Pi_0 K + K(0) beta_f + K'(0) alpha_f,
//     K = k + R_2 the raw coupling (k the change of f o f by the transverse part, R_2 the second-order remainder in the
//     normalization (t, sigma)), Pi_0 K = K - K(0) - K'(0) x, and beta_f = x (R f)' - R f + 1 (the scaling generator),
//     alpha_f = x - ((1 - x)(R f)' + R f - 1) / (R f)''(0) (the shift generator) explicit functions of R f. Then
//         N(Xi) <= S_K (2 c2sharp + N(beta_f) + N(alpha_f) / sqrt(rho_out - c)) e = C_N^# e,
//     with S_K = sup_{D_out} |K| / e from exact domain constants (research/.../constants_box.py) and N(beta_f), N(alpha_f)
//     enclosed here in ball arithmetic over the whole f-ball. The crude comparison of Theorem Q2 step 7 (Lipschitz bounds on
//     the t- and sigma-shifts, the factor 57 of C_N^# / C_N) is replaced by the exact generators.
//  2. The box. The transverse coordinate enters the box only through b, not through the cone norm: the box is
//     {|u| <= r1, N(w) <= r1, e(F) <= b} and the cone weight lambda is free, so the old term r1 Omega / (16 P C_N^#) (from
//     lambda b <= r1) disappears, the stay condition is P C_N^# b <= (1 - gamma - theta) r1, and the cone margins are
//     spent only where each perturbation enters.
// The method is the cone-field stable manifold theorem of Lanford (1982, Bull. AMS 6:427, section 3) with the planar
// coupling of de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611, Theorem 4.1); the centred (mean-value) forms are
// those of Moore (1966) and Neumaier (1990, section 2.3); Parseval and the maximum principle as in Chapter Q, section Q.7.
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

// Theorem Q4': the explicit inequalities (the certificate interface of the Lean closure; every field is checked here).
struct PlanarBoxInput {
    double mu{}, beta{}, gamma{}, theta{};   // H1 block bounds at radius r1 (Theorem Q5, CertifiedCone.cpp)
    double r1{}, c1{1}, P{1};
    double ru{0};                            // u-radius of an anisotropic box (0: ru = r1); needs ru <= r1
    double CNsharp{};                        // N(f_new - R f) <= CNsharp e(F) for N0(f - g) <= etaMax, e(F) <= e1
    double CNsharpW{0};                      // the same for its E-part (0: CNsharp); enters G, T and the stay condition
    double K{};                              // e(R F) <= K e(F)^2 on the same ball
    double e1{}, etaMax{};
};
struct PlanarBoxResult {
    bool holds{false};
    double b0{}, lambda{}, rhoF{};
    double x1{}, x2{}, x3{}, x4{};           // the perturbations of Theorem Q4 (Chapter Q, section Q.6)
    double x1w{};                            // x1 for the E-rows (the w-part of the coupling)
    double M{}, B{}, G{}, T{};               // cone constants: |u'| >= M|u| - B||s||, ||s'|| <= G|u| + T||s||
    double OmegaU{}, OmegaS{};               // mu - beta - 1 and 1 - gamma - theta
    double marginUnstable{}, marginStable{}, marginStay{}, marginExit{}, marginMG{};   // each must be >= 0 (MG: M - G - 1)
    std::string binding;                     // the condition that limits b0
    // Lemma S (HYPOTHESIS-F.md section 3): the smallest admissible sigma, G sigma^2 - (M - T) sigma + B <= 0 and M - B/sigma > 1,
    // bounds Lip(h) of the stable manifold u = h(s) in the box coordinates; slopeU = sigma ru / r1 is the slope in |u| per ||s||.
    double slope{}, slopeU{};
};
// The largest b0 (to 1e-6 relative) for which every inequality of Theorem Q4' holds, with lambda optimal for it.
[[nodiscard]] PlanarBoxResult planarBoxQ4Prime(const PlanarBoxInput& in);
// The same inequalities at a given b (no search); holds = all margins >= 0.
[[nodiscard]] PlanarBoxResult planarBoxAt(const PlanarBoxInput& in, double b);
// Theorem Q4 as first stated: b0 = min(e_max/2, Omega rho_f/(48 P C), Omega sqrt(rho_f/(384 P C K)), Omega/(48 K),
// r1 Omega/(16 P C)), Omega the smallest of the three cone margins.
[[nodiscard]] double planarBoxQ4(const PlanarBoxInput& in);

// The centred coupling constant C_N^# and its parts.
struct CentredCouplingResult {
    double c2sharp{};                 // N(h) <= c2sharp sup_{D_out} |h| (h in T_1)
    double normBeta{}, normAlpha{};   // sup of N(beta_f), N(alpha_f) over N0(f - g) <= eta
    double normBetaU{}, normAlphaU{}; // their u-coordinates (|omega_0 y_0|)
    double normBetaW{}, normAlphaW{}; // their E-parts
    double c2sharpU{}, c2sharpW{};    // c2sharp for the u-row and the E-rows of N
    double normBetaG{}, normAlphaG{}; // N(beta_g), N(alpha_g) at the fixed point
    double normDBeta{}, normDAlpha{}; // N(D beta[k]), N(D alpha[k]) over the f-ball and the unit N0-ball of k
    double secondDerivativeLow{};     // inf |(R f)''(0)|
    double factor{};                  // 2 c2sharp + N(beta) + N(alpha) / sqrt(rho_out - c)
    double factorW{};                 // the same for the E-part
    double CNsharp{}, CNsharpW{};     // S_K factor, S_K factorW
};
[[nodiscard]] CentredCouplingResult centredCoupling(std::size_t L, double r1, double eta, double SK, double rhoOut,
                                                    double tailWeight = 1);

// One row of the r1 scan: the cone certificate at r1 and both box formulas.
struct PlanarBoxRow {
    double r1{}, ru{}, mu{}, beta{}, gamma{}, theta{}, Omega{};
    double b0Q4{};                    // the original formula with the input's CNsharp (for comparison)
    PlanarBoxResult q4prime;
};
// Cone certificates at each r1 (L modes) and Theorem Q4' with the given coupling and ball.
// aspect > 1: the anisotropic box with ru = r1 / aspect (the cone at (r1, ru) and Theorem Q4' in the scaled norm).
[[nodiscard]] std::vector<PlanarBoxRow> planarBoxScan(std::size_t L, const std::vector<double>& radii, double CNsharp, double CNsharpOld,
                                                      double K, double e1, double etaMax, double aspect = 1, double CNsharpW = 0);

// Item 2(d) of the n-dimensional family certificate (research/theory-compendium/NDIM.md, sections 2 and 8): the transverse
// size e(F) = sup ||T_F||_omega of the (1+m)x(1+m) block T_F = d_v (F_1, F_3), v = (y, z), in the operator norm of
// |v|_omega = max(|y|, |z|_inf / omega) on both sides: ||T||_omega = max_i sum_j |T_ij| w_j / w_i with w = (1, omega, ...).
// supAbs[i][j] bounds sup |T_ij| over the complex domain (from the enclosed variational equation). Outward rounded.
[[nodiscard]] double transverseSize(const std::vector<std::vector<double>>& supAbs, double omega);

}  // namespace dynsyslab::core
