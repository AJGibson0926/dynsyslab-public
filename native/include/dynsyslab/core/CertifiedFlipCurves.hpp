#pragma once
// Computer-assisted proofs of flip (period-doubling) curves gamma_k(beta) of the driven damped pendulum
//     x'' + beta x' + a sin x = kappa A cos(omega t + phi),
// one certificate for a whole interval of damping beta (OscillatorJets.hpp encloses the period map P and its derivatives to
// order 3 for every beta in the interval).
//
// The flip of the period-p orbit is a zero of the augmented multiple-shooting system in U = (x_0, ..., x_{p-1}, A):
//     F_i = P(x_i) - x_{i+1} - (2 pi w_i, 0)                 (i = 0..p-1, x_p = x_0: a period-p orbit)
//     g   = 1 + tr M + exp(-2 pi p beta / omega),  M = DP(x_{p-1}) ... DP(x_0)
// Since div f = -beta, det M = exp(-2 pi p beta / omega) for every orbit (Liouville), so g = chi(-1), the characteristic
// polynomial of M at -1: g = 0 says -1 is a multiplier. (Extended or "defining" systems for bifurcation points: Seydel,
// Practical Bifurcation and Stability Analysis, 3rd ed., 2010, sec. 5.6; Kuznetsov, Elements of Applied Bifurcation Theory,
// 3rd ed., 2004, sec. 10.3.)
//
// Over a damping box B = [beta0 - w, beta0 + w] the zero is sought in moving boxes U in Uhat(beta) + Y, Uhat(beta) = U0 +
// T (beta - beta0) with T the numerical tangent, by the parametrized Krawczyk test (Krawczyk 1969, Computing 4:187; Moore 1977,
// SIAM J. Numer. Anal. 14:611; parameter-dependent boxes as in Kearfott & Xing 1994, SIAM J. Numer. Anal. 31:1004, and van den
// Berg, Lessard & Mischaikow 2010, Math. Comp. 79:1565). The residual at Uhat(beta) is bounded by the mean-value theorem in
// beta. If K(Y) lies in the interior of Y then, for every beta in B:
//  (1) a period-p orbit with a Floquet multiplier exactly -1 exists at a unique amplitude A*(beta) with (orbit, A*) in the box;
//      A*(beta) is real-analytic in beta and lies in A0 + T_A (beta - beta0) + K_A (the certified tube);
//  (2) every matrix in the enclosure of DG is invertible, so DG(U*) is. Its Schur complement on the A column is
//      det DG = det(D_x F) dg/dA along the orbit branch, and D_x F is invertible because the multipliers are -1 and
//      -exp(-2 pi p beta/omega), not 1. With g = (1 + lambda_1)(1 + lambda_2) and lambda_2 != -1, d lambda_1/dA != 0: the
//      multiplier crosses -1 transversally. Its sign is the sign of the A-component of DG^{-1} e_g, enclosed separately.
// The normal-form coefficient of the flip of P^p (Kuznetsov 2004, sec. 5.4):
//      c = (1/6) <p, C(q,q,q)> - (1/2) <p, B(q, (M - I)^{-1} B(q, q))>,   M q = -q, M^T p = -p, <p, q> = 1,
// with B and C the second and third derivatives of P^p at x_0, is enclosed at each box's centre damping beta0, over the
// Krawczyk box of that damping alone, with q and p built for the eigenvalue -1 exactly (valid at the bifurcation point, which
// lies in the box). 0 not in [c] proves the flip at beta0 nondegenerate. Over a whole damping box the interval third
// derivatives are too wide to exclude 0 (c ~ 250 at level 1; its enclosure widens by ~1e8 per unit of box width), so
// nondegeneracy between the centres is computed, not proved;
// with (1) and (2) the flip theorem (Kuznetsov 2004, Thm 4.3 with the centre-manifold reduction of sec. 5.4; Guckenheimer &
// Holmes 1983, Thm 3.5.1) gives a unique period-2p orbit bifurcating at A*(beta), on the side fixed by sign(c) (c > 0:
// supercritical, the period-2p orbit is born attracting where the period-p orbit has lost stability).
// Not proved here: that the period-p orbit is the one born in the previous flip (the cascade's identity across levels), the
// infinite cascade, or the absence of other attractors.
#include <dynsyslab/core/OscillatorJets.hpp>

#include <array>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct FlipCurveSettings {
    double a{2.25}, kappa{1}, omega{1}, phase{};
    std::size_t stepsPerPeriod{64}, order{18};
    // Shooting segments per period (must divide stepsPerPeriod). With m segments the unknowns are the orbit's states at the
    // times k T / m (N = p m nodes) and P is replaced by the segment maps; M is the product of all N segment Jacobians.
    // Shorter segments keep the interval enclosures of the higher derivatives from compounding over a whole period (multiple
    // shooting: Stoer & Bulirsch, Introduction to Numerical Analysis, 3rd ed., 2002, sec. 7.3.5; in validated form, Arioli &
    // Koch 2010, SIAM J. Appl. Dyn. Syst. 9:1033, and Wilczak & Zgliczynski 2011).
    std::size_t segments{1};
};

// The oscillator box of node i (segment i mod m) over the given damping and amplitude.
[[nodiscard]] OscillatorBox segmentBox(const FlipCurveSettings& settings, numerics::Interval beta, numerics::Interval amplitude,
                                       std::size_t node);

// A point of the augmented system: the orbit's nodes x_0..x_{N-1} (N = p m; node k m is the k-th point on the section
// t = 0 mod T), the amplitude A and the windings w_i (F_i = Phi_i(x_i) - x_{i+1} - (2 pi w_i, 0)).
struct FlipPoint {
    std::vector<std::array<double, 2>> points;
    double amplitude{};
    std::vector<int> winding;
};

// From one node per period (segments = 1) to settings.segments nodes per period: the intermediate nodes are the numerical
// segment images (lifted, winding 0); each period's winding moves to its last segment.
[[nodiscard]] FlipPoint subdivideFlipPoint(const FlipCurveSettings& settings, double beta, const FlipPoint& onePerPeriod);

// Enclosures of G and of its derivative in (U, beta), row-major n x (n + 1) with n = 2p + 1, over the boxes X_i, the amplitude
// interval and the damping interval (thin boxes give the values at a point).
struct AugmentedEnclosure {
    std::size_t n{};
    std::vector<numerics::Interval> value, derivative;
};
[[nodiscard]] AugmentedEnclosure encloseAugmented(const FlipCurveSettings& settings, const std::vector<numerics::IVec2>& boxes,
                                                  numerics::Interval amplitude, numerics::Interval beta,
                                                  const std::vector<int>& winding);

// Newton's method on G = 0 at a fixed damping, with the midpoints of the validated enclosures (numerical; no proof). Returns the
// last iterate; `residual` receives the max-norm of G there.
[[nodiscard]] FlipPoint refineFlipPoint(const FlipCurveSettings& settings, double beta, FlipPoint guess, int iterations,
                                        double* residual = nullptr);
// Numerical continuation of a flip point from damping `from` to `to` in `steps` tangent-predictor/Newton steps (no proof).
[[nodiscard]] FlipPoint continueFlipPoint(const FlipCurveSettings& settings, double from, double to, FlipPoint point,
                                          std::size_t steps);
// The numerical tangent dU/dbeta = -(D_U G)^{-1} d_beta G at a flip point (n = 2p + 1 entries: the points, then A).
[[nodiscard]] std::vector<double> flipTangent(const FlipCurveSettings& settings, double beta, const FlipPoint& point);

struct FlipBoxCertificate {
    bool proved{};                    // Krawczyk inclusion (existence, uniqueness, transversality) and minimal period
    bool krawczyk{}, minimalPeriod{};
    double betaLow{}, betaHigh{}, beta0{};
    double amplitude0{}, slope{};     // A*(beta) in amplitude0 + slope (beta - beta0) + offset
    numerics::Interval offset;
    numerics::Interval amplitudeLow, amplitudeHigh, amplitudeHull;   // A* at the ends and over the box
    double contraction{};             // max width(K) / width(Y)
    double radius{};                  // max |Y| over the components
    int crossing{};                   // sign of d lambda / dA at the flip (-1: the multiplier decreases through -1); 0 unknown
    numerics::Interval normalForm;    // c at the centre damping beta0 (on that damping's Krawczyk box)
    bool nondegenerate{};             // 0 not in c: the flip at beta0 is nondegenerate
    std::vector<numerics::IVec2> boxesLow, imagesLow, boxesHigh, imagesHigh;   // orbit boxes and Krawczyk images at the ends
    numerics::Interval amplitudeBoxLow, amplitudeImageLow, amplitudeBoxHigh, amplitudeImageHigh;
    std::size_t inflations{};
    double seconds{};
    std::string failure;
};

// The flip curve over the damping interval `beta` (its midpoint is the centre), from a flip point at the midpoint and its
// tangent. `minimumRadius` seeds Y (it is then inflated, at most `maxInflations` times, until K(Y) lies inside it).
[[nodiscard]] FlipBoxCertificate certifyFlipBox(const FlipCurveSettings& settings, numerics::Interval beta, const FlipPoint& center,
                                                const std::vector<double>& tangent, const std::vector<double>& minimumRadius = {},
                                                int maxInflations = 8, bool normalForm = true);

// Enclosure of the normal-form coefficient c of the flip of P^p over boxes containing the orbit at the bifurcation point.
[[nodiscard]] numerics::Interval flipNormalForm(const FlipCurveSettings& settings, const std::vector<numerics::IVec2>& boxes,
                                                numerics::Interval amplitude, numerics::Interval beta);

struct FlipCurveCover {
    std::vector<FlipBoxCertificate> boxes;   // consecutive, covering [from, reached]
    std::vector<bool> linked;                 // linked[i]: box i's Krawczyk image at its upper end lies in box i+1's
                                              // uniqueness box (boxes are only accepted linked, so all true)
    std::size_t failures{};                   // attempts that failed and were bisected
    double from{}, to{}, reached{};
    bool complete{};
    double seconds{};
};
struct FlipCoverOptions {
    double initialWidth{1e-3}, minimumWidth{1e-7}, growth{1.5};
    std::size_t maxBoxes{2000};
    bool normalForm{true};
};
// Covers [from, to] (from < to) by consecutive certified boxes, starting from a flip point at `from`: each box is tried at the
// current width, halved on failure (bisection), and the width grows by `growth` after a success. Adjacent boxes are linked
// (same curve) when the left box's Krawczyk image at the shared damping lies inside the right box's uniqueness box; if not,
// the right box is retried with Y enlarged to contain it.
[[nodiscard]] FlipCurveCover coverFlipCurve(const FlipCurveSettings& settings, double from, double to, FlipPoint seed,
                                            const FlipCoverOptions& options);

}  // namespace dynsyslab::core
