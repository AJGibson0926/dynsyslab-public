#pragma once
// The family certificate (Hypothesis F of research/pendulum-atlas/HR_UPPER_BOUND.md; docs/architecture/FAMILY_CERTIFICATE.md):
// the forward-chart certificate of core/ForwardChart.hpp with the forcing amplitude gamma = gamma_c + R p as one more Taylor-model
// variable. The level map's normalized 1-D part f_gamma is compared with the Feigenbaum fixed point g in the adapted norm N of
// hypothesis H1 (Chapter Q, docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md, section Q.6), written as
//     f_gamma - g = P_gamma + r_gamma,
// with P_gamma an explicit polynomial in (x, p) on the first L modes (exact coordinates u, w from its coefficients) and r_gamma a
// remainder bounded in sup on D_out, hence in N by c2sharp (maximum principle and Parseval, Chapter Q).
//
// The critical point and value of the 1-D part depend on gamma; they are enclosed as Taylor models in p by a parametric Newton
// (Krawczyk) argument on the chain-rule derivative of F2 = A o F along the line (Krawczyk 1969, Computing 4:187; Moore,
// Kearfott & Cloud, Introduction to Interval Analysis, SIAM 2009, ch. 8), valid for complex p, so that Cauchy's estimate in p
// bounds the gamma-derivatives needed for transversality (Ahlfors, Complex Analysis, 1979). References for the pieces:
// Lanford (1982, Bull. AMS 6:427), de Carvalho, Lyubich & Martens (2005, J. Stat. Phys. 121:611), Makino & Berz (2003).
#include <dynsyslab/core/ForwardChart.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core {

// The adapted norm N of hypothesis H1, rebuilt by the cone certificate itself (certify::certifyCone at r1, which proves the cone
// for exactly this M): h = z hphi(z) + x z hbeta(z), z = x^2, hphi and hbeta series in z - c; the head vector holds the first L
// coefficients of hphi then of hbeta; y = M head, u = omega_0 y_0, N(w) = sum_{j >= 1} omega_j |y_j| + Lambda N0(tail).
struct AdaptedNorm {
    std::size_t L{};
    double c{0.7}, rho{1.5}, kappaPhi{}, kappaBeta{}, tailWeight{1};
    double r1{}, Omega{}, c2sharp{}, epsilonT{}, rhoOut{2.2};
    double c2sharpU{}, c2sharpW{};   // the same constant for |u| alone and for N(w) alone (Chapter Q, section Q.11)
    double ru{};                     // the u-radius of the anisotropic box |u| <= ru, N(w) <= r1 (section Q.12; = r1 if isotropic)
    double graphSlope{};             // Lip(h) of the stable manifold, |u| per ||s|| (Lemma S, planar_box "slope_u"); 0 = unknown
    std::vector<std::vector<double>> M;
    std::vector<double> omega;
};
// ru > 0: the cone is certified on the anisotropic box |u| <= ru, N(w) <= r1 (Chapter Q, section Q.12).
[[nodiscard]] AdaptedNorm adaptedNorm(std::size_t L = 24, double r1 = 3.8e-3, double tailWeight = 1, double rhoOut = 2.2, double ru = 0);
// |u(h)| <= c sup_{D_out} |h| (uPart) or N(w(h)) <= c sup_{D_out} |h| for h in T_1: the Parseval bound of c2sharp with the
// weights of one part of N only (row 0 of M, or rows >= 1 and the tail). c2sharpU + c2sharpW >= c2sharp.
[[nodiscard]] double adaptedOuterConstantPart(const AdaptedNorm& n, double rhoOut, bool uPart);

// The same function as a model of another shape: coefficients copied, terms that do not fit moved into the remainder.
[[nodiscard]] CTM reshapeModel(const CTM& m, int degree, int paramDegree);

// u (interval) and an upper bound of N(w) for a head vector given as intervals (no tail).
struct H1Coordinates {
    numerics::Interval u;
    double w{0};
};
[[nodiscard]] H1Coordinates h1Coordinates(const AdaptedNorm& n, const std::vector<numerics::Interval>& head);

// P(x, p) = x^2 sum_k a_k(p) (x^2 - c)^k + x^3 sum_k b_k(p) (x^2 - c)^k with a_k(p) = sum_l coefficient[l][k] p^l
// (k < L) and b_k(p) = sum_l coefficient[l][L + k] p^l: a polynomial of T_1 on the head modes, exact numbers.
struct HeadPolynomial {
    std::size_t L{};
    double c{0.7};
    std::vector<std::vector<double>> coefficient;   // [p-degree][2L]
};
// P(x, p0 + rp p) for a model x(z1, z2, p) (Horner in z = x^2 - c, in model arithmetic): rp < 1 when the models were
// restricted to the parameter band p0 + rp p (restrictParameter).
[[nodiscard]] CTM headPolynomialOf(const HeadPolynomial& P, const CTM& x, double p0 = 0, double rp = 1);
// u(P_p) and N(w(P_p)) over the real parameter interval [p0, p1] (interval arithmetic in p).
[[nodiscard]] H1Coordinates headCoordinates(const AdaptedNorm& n, const HeadPolynomial& P, double p0, double p1);
// The same for the p-derivative of P (per unit p).
[[nodiscard]] H1Coordinates headDerivativeCoordinates(const AdaptedNorm& n, const HeadPolynomial& P, double p0, double p1);

// --- The critical point and value as models in p (FamilyCritical.cpp) ---
// On the critical line piece (models in z2 and the amplitude parameter p), G = d/dz2 A(F(p(s))), A = pi o F, by the chain rule
// with the gradient of A from a thin polydisc enclosure about F(p(s*)) (as refineCriticalPoint, now with p kept). With
// zeta the coordinate of the working disc |z2 - z0| <= workRadius, a polynomial zeta_n(p) is found numerically and the zero
// zeta*(p) of G(., p) is enclosed by a Newton-Kantorovich (Krawczyk) contraction: with d = dG/dzeta at (zeta_n(0), 0),
//     a0 = sup_p |G(zeta_n(p), p)|,  b = sup |1 - G_zeta / d| on |zeta| <= theta,  epsilon = a0 / (|d| (1 - b)),
// and |zeta_n| + epsilon <= theta, the map zeta -> zeta - G / d contracts the disc of radius epsilon about zeta_n(p) into itself
// for every complex |p| <= 1, so it holds exactly one zero (Krawczyk 1969; Moore, Kearfott & Cloud 2009, Theorem 8.2).
// c(p) = X(s*(p)) (Cauchy for X along the disc) and v(p) = (A(F(p(s*))) - piC) / lambda, whose error is second order,
// sup |G_zeta| epsilon^2.
struct FamilyCritical {
    CTM zeta;          // zeta_n(p) (polynomial, no remainder)
    CTM c, v;          // the critical point and value as models in p (z-independent), remainders included
    double z0{0}, workRadius{0}, epsilon{0}, contraction{0}, residual{0}, derivative{0};
    double gradientError{0}, seconds{0};
    double derivativeModelError{0}, tangentError{0};   // G's remainder and the state tangent's remainder (diagnostics)
};
[[nodiscard]] FamilyCritical familyCriticalPoint(const DrivenSineOscillator& osc, const ComplexParameterDisc& amplitude,
                                                 const ForwardChartFrame& frame, const LinePiece& piece, double workRadius,
                                                 double theta, double gammaRadius, double gammaPerp,
                                                 const ComplexPeriodMapOptions& gammaOptions);

// --- The defect with P subtracted (FamilyDefect.cpp) ---
// H_p(x) = h((x - c(p)) / (v(p) - c(p))), h(t) = t + t (t - 1) sum_k h_k t^k, with c and v models in p.
struct FamilyNormalization {
    CTM c, v;
    std::vector<double> h;
};
[[nodiscard]] CTM familyChartCoordinate(const FamilyNormalization& n, const CTM& x);
// H_p'(x) as a model.
[[nodiscard]] CTM familyChartDerivative(const FamilyNormalization& n, const CTM& x);
// The normalization restricted to the parameter band p0 + rp p.
[[nodiscard]] FamilyNormalization restrictNormalization(const FamilyNormalization& n, double p0, double rp);
// As defectOnCell, for every |p| <= 1 at once: sup over the boundary sub-squares of |H(F2) - g(H(X)) - P(H(X), p0 + rp p)|.
[[nodiscard]] DefectReport familyDefectOnCell(const FeigenbaumG& g, const FamilyNormalization& n, const HeadPolynomial& P, double p0,
                                              double rp, const CTM& x, const CTM* f2, int m, double rhoOut, double half);
// As segmentImage: the margin by which H(X) avoids the closure of D_out on the segment, for every |p| <= 1, and the change
// of arg H(X) along it at p = 0.
[[nodiscard]] SegmentImage familySegmentImage(const FamilyNormalization& n, const CTM& x, std::complex<double> a, std::complex<double> b,
                                              int k, double rhoOut);

// --- The transverse part over the amplitude disc (FamilySlab.cpp) ---
// slabCellBounds with the family normalization: the bounds hold for every |p| <= 1, so the Jacobian bound
// e(F) <= det P^N sup (|H'(X)| |dX/ds|)_q / inf (|H'(Y)| |dX/ds|)_p holds for every amplitude of the (complex) disc.
[[nodiscard]] SlabCellBounds familySlabCellBounds(const SlabPiece& piece, const FamilyNormalization& n, double h1, double h2, int m,
                                                  double rhoX, double rhoY);

}  // namespace dynsyslab::core
