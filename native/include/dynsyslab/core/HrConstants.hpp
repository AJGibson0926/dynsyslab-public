#pragma once
// Constants of the Huberman-Rudnick theorems U and L (research/pendulum-atlas/HR_UPPER_BOUND.md, as computed in
// HR_CONSTANTS.md; docs/architecture/HR_CONSTANTS.md): C_0(m) of Lemma 1 from the radius-dependent cone certificates of
// Chapter Q (docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md, Theorems Q2, Q4, Q5), the trapping interval
// I, the distance d_K and M_K of Lemma 2, and the unstable eigenvector's plain norm. Port of
// research/pendulum-atlas/hr_constants/{c0,trap,eigvec}.py, with exact rationals replaced by outward-rounded intervals
// (Moore 1966; Moore, Kearfott & Cloud 2009). The fixed point g is the certified one (Lanford 1982).
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

// One cone certificate (CertifiedCone.cpp) at box radius r: mu (lower bound), beta, gamma, theta (upper bounds), Omega
// (lower bound) and the Lipschitz rates A, B, C, D of DR over the box (upper bounds).
// graphGap: a lower bound of mu - gamma; the graph transform contracts at rate 1/(mu - gamma) when it exceeds 1.
struct ConeRow { double r{}, mu{}, beta{}, gamma{}, theta{}, Omega{}, A{}, B{}, C{}, D{}, graphGap{}; };
// Runs the cone certificate at each radius (radius 0 is the certificate at g itself). About 90 s per radius at L = 24.
[[nodiscard]] std::vector<ConeRow> certifyConeRows(std::size_t L, const std::vector<double>& radii, double tailWeight = 1);

// The box and the constants of Chapter Q (Q.4, Q.7), all upper bounds except deltaLow.
struct HrBox {
    double r1{0.0038}, b0{5.44e-12};
    double K{3.088}, CN{2.935e4}, eMax{5e-4}, etaMax{0.008}, c1{1.0000000000000018};
    // A lower bound of delta = 4.669201609102990671853... (Briggs 1991; certified by CertifiedJets): the double one ulp
    // below the double nearest delta. The nearest double, 4.669201609102990424..., is already below delta, but only by
    // the luck of rounding; this one is 1.1e-15 below by construction (hr_constants_tests checks it in double-double).
    double deltaLow{4.6692016091029895};
    double inputPad{1e-15};                // relative outward pad of the cone rows (decimal printing)
    // The box of Theorem Q4' (Chapter Q, section Q.11; core/PlanarBox.hpp) in place of Theorem Q4: eMax is then the transverse
    // radius e1 of the coupling bound, CN its constant (CNw the part in E, 0 for CN), the cone weight is that theorem's
    // lambda = sqrt(C' rho_f / (2 K b0^2)) with C' = CN e1 / (e1 - b0) and x2 = C' / lambda. The box needs only e(F) <= b0,
    // not lambda b0 <= r1, so the first step of the stable orbit is bounded in box coordinates (see hrC0).
    bool q4prime{false};
    double CNw{0};
};
// The constants of Theorem Q4' at the box (r1, b0): K = 3.0388, C_N^# = 1714.24, C_{N,w}^# = 1452.40, e1 = 1e-6 (section Q.11).
[[nodiscard]] HrBox hrBoxQ4Prime(double r1, double b0);
struct C0Row { double m{}, sumS{}, sumD{}, stableL2{}, lnC0{}, C0{}, yMax{}, sumZeta{}; };
struct C0Table {
    double L2{}, LCD{}, growth{}, eigenvectorShift{}, q0{}, beta0{}, sumSigma{}, sumX1{};
    std::vector<C0Row> rows;
};
// rows must contain radius 0 and radius r1. Throws when a contraction factor of the stable orbit is not below 1.
[[nodiscard]] C0Table hrC0(const std::vector<ConeRow>& rows, const HrBox& box, const std::vector<double>& margins);

struct TrapResult {
    double r1{}, b0{}, etaD{}, eta{}, a{}, b{}, infG{}, supG{}, supDg{}, dK{}, MK{}, lnMK{}, marginTop{}, marginBottom{};
    bool trapping{false};
};
// The trapping interval I = [a, b] of Lemma 2 for every Henon-like map of the box, d_K and M_K (pieces of [0, b]).
[[nodiscard]] TrapResult hrTrap(double r1, double b0, int pieces = 4000, double c1 = 1.0000000000000018);

// [N] The unstable eigenvector of DR(g) on even tangents by power iteration (Lanford 1982), normalized h(z = 0) = 1, and
// its plain norm N0 = (c + rho) sum |h_j| rho^j.
struct UnstableEigenvector { double eigenvalue{}, plainNorm{}; std::vector<double> coefficients; };
[[nodiscard]] UnstableEigenvector hrUnstableEigenvector(int terms = 44, int samples = 256, double radius = 1.3, int iterations = 80);

}  // namespace dynsyslab::core
