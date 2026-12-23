#pragma once
// The domain constants of Theorem Q2 (the planar renormalization step on the ball ||f - g||_D <= eta, ||eps||_* <= e)
// and of its coupling on the larger domain D_out (Chapter Q, sections Q.3 and Q.11, PLANAR_QUANTITATIVE.md), certified
// in interval arithmetic from the certified Feigenbaum fixed point g (core/CertifiedRenormalization). This is the native
// port of research/koopman-renormalization/planar-quant/constants.py and constants_box.py, with two changes:
//  - suprema and infima of holomorphic functions over discs are taken on the boundary circle (maximum and minimum modulus
//    principles), enclosed by complex interval boxes covering arcs, instead of l1 norms of Taylor shifts;
//  - psi beyond the certified disc |zeta - c| <= rho (the disc W_out of radius 1.8 > 1.5) is evaluated through the
//    fixed-point equation psi(zeta) = psi(psi(s^2 zeta)^2) / s, whose right side only uses psi inside the certified disc
//    (the Python scripts evaluated the centre polynomial there, which the certificate does not control).
// The inverse branch is Rouche's theorem; univalence is Noshiro-Warschawski (|psi' - psi'(c)| < |psi'(c)| on a convex
// disc). References: Lanford 1982 (Bull. AMS 6:427); de Carvalho, Lyubich & Martens 2005 (J. Stat. Phys. 121:611,
// section 4); Moore 1966 (Interval Analysis); Noshiro 1934, Warschawski 1935 (univalence).
#include <cstddef>
#include <string>

namespace dynsyslab::core {

struct Q2Input {
    double eta{0.008}, e1{1e-6};          // the ball
    double tau0{0.001}, sig0{0.012};      // a priori |t| <= tau0, |sigma - s| <= sig0
    double rW{1.45}, rWOut{1.8};          // the inverse-branch discs about c (inner, and for D_out)
    double rhoOut{2.2};                   // D_out = {X : |X^2 - c| <= rhoOut}
    std::size_t L{24};                    // terms of the certified fixed point
    std::size_t arcs{2048};               // boxes per circle
};

struct Q2Constants {
    bool holds{false};
    std::string failure;                  // the first inequality that fails
    double eta{}, tau0{}, sig0{}, rW{};   // the parameters these constants hold at
    // scalars of g and the inner branch
    double s{}, alpha{}, univ{}, mW{}, n0{}, rN{}, mN{}, kappa0{}, RN{}, RD{};   // RN = n0 + rN, RD = sup |x| on D
    // Theorem Q2 at (eta, e1, tau0, sig0)
    double kappa{}, S{}, K{}, Delta{}, tauE{}, sigmaE{}, CN{};   // CN = C_N per unit e (the sup bound on D)
    double rouche{};                      // |s| (m_W - nu) - (eta + R_U e): the inner Rouche margin
    // D_out
    double univOut{}, mWOut{}, mVOut{}, LgamOut{}, MgamOut{}, DeltaOut{}, CNOut{}, roucheOut{};
    double SK{}, Sk{}, r2{};              // S_K = S_k + r2 per unit e (the raw centred coupling, section Q.11)
};

[[nodiscard]] Q2Constants q2Constants(const Q2Input& in);

// The transverse constant of the step in dimension n = 2 + m: e(R_n F) <= K_n e(F)^2 (Theorem Q1_n of the n-dimensional
// chapter, research/theory-compendium/NDIM.md section 3.2; Nam's Proposition 2.1 is its order-of-magnitude form):
//     K_n = (S + e1) max(1/kappa, 1 + e1 R_D / (kappa m_N)) (1 + e1 R_N / m_N),   outward rounded;
// m = 0 gives the planar K = S / kappa (Theorem Q1). The weight omega of the z-coordinates cancels from the bound.
[[nodiscard]] double transverseConstant(const Q2Constants& q, double e1, std::size_t m);

// The largest eta on the grid eta0, eta0 + step, ... at which some (tau0, sig0 - eta, rW) of the small search grid passes;
// returns the constants there (holds == false if none passes at eta0).
[[nodiscard]] Q2Constants q2LargestEta(Q2Input in, double eta0, double step, double etaMax);

}  // namespace dynsyslab::core
