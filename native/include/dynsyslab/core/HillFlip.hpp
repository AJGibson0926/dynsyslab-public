#pragma once
// The first flip of the driven damped pendulum from harmonic balance and Hill's method, proved in Fourier space.
//
//     theta'' + beta theta' + a sin theta = kappa A cos t                   (the period-1 orbit, 2 pi-periodic)
//     u''     + beta u'     + a cos(theta(t)) u = 0                          (its linearization: a damped Hill equation)
//
// The period-1 orbit loses stability in a flip exactly when the Hill equation has a 2 pi-antiperiodic solution (Floquet
// multiplier -1; Magnus & Winkler, Hill's Equation, 1966, ch. 1-2). Both are posed in Fourier coefficients, theta =
// sum_n theta_n e^{int} and u = sum_{m in Z+1/2} u_m e^{imt}, as one zero-finding problem F(theta, u, A) = 0:
//     F1_n = (-n^2 + i beta n) theta_n + a (sin theta)_n - (kappa A / 2) [|n| = 1]        (harmonic balance)
//     F2_m = (-m^2 + i beta m) u_m + a (cos theta * u)_m                                   (Hill's method)
//     F3   = sum_{|m| <= N + 1/2} conj(ubar_m) u_m - 1                                      (normalization)
// in the Banach space l^1_rho x l^1_rho x C (Fourier models, numerics/FourierModel.hpp). The proof is the radii-polynomial
// (Newton-Kantorovich) theorem for T(x) = x - A F(x), A an approximate inverse of DF (finite part numerical, tail diagonal):
// if ||T(xbar) - xbar|| <= Y0 and ||DT(x)|| <= Z(r) on the ball of radius r with Y0 + Z(r) r < r, T is a contraction there
// and F has exactly one zero in the ball (Yamamoto 1998, SIAM J. Numer. Anal. 35:2004; van den Berg, Lessard & Mischaikow 2010,
// Math. Comp. 79:1565; Hungria, Lessard & Mireles James 2016, Math. Comp. 85:1427). A damping interval is covered by the
// predictor xbar(beta) = x0 + (beta - beta0) x1 with the residual bounded to second order in beta - beta0, and by the beta
// dependence of the linear part in Z.
//
// For every beta in the interval this proves: a real 2 pi-periodic orbit theta with a Floquet multiplier exactly -1 exists at
// a unique amplitude A*(beta) within the ball (real by uniqueness and the symmetry theta_{-n} = conj theta_n); A*(beta) lies
// in A0 + slope (beta - beta0) +- r. DT has norm < 1 on the ball, so DF is invertible at the zero; with the other multiplier
// exp(-2 pi beta) != -1 this is equivalent to transversality of the crossing (the bordered-operator argument in
// docs/architecture/FORCED_PERIODIC_ORBITS.md). It does not give the normal-form coefficient: that comes from the Taylor-model
// certificate (CertifiedFlipCurves.hpp).
#include <dynsyslab/numerics/FourierModel.hpp>

#include <array>
#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct HillFlipSettings {
    double a{2.25}, kappa{1};
    int harmonics{24};          // N: theta_n for |n| <= N, u_m for |m| <= N + 1/2
    double rho{1.02};           // weight rho^{|j|} of the doubled index j = 2 x frequency (nu = rho^2 per harmonic)
    int modelDegree{0};         // doubled degree of the sin/cos models (0: 6N + 8)
    int expTerms{60};
};

struct HillFlipPoint {
    std::vector<std::complex<double>> theta;   // n = -N..N
    std::vector<std::complex<double>> u;       // m = -(N + 1/2)..(N + 1/2), step 1
    double amplitude{};
    std::vector<std::complex<double>> reference;   // ubar in F3 (empty: u itself); a cover keeps one reference throughout
};

// Fourier coefficients of a 2 pi-periodic function from M equally spaced samples at t_k = 2 pi k / M, truncated to |n| <= N.
[[nodiscard]] std::vector<std::complex<double>> fourierFromSamples(const std::vector<double>& samples, int harmonics);
// A flip point from the period-1 orbit's Fourier coefficients and the amplitude: the Hill kernel by inverse iteration, then
// Newton on F (numerical; no proof). The point is symmetrized (theta_{-n} = conj theta_n) and u normalized so F3 = 0.
[[nodiscard]] HillFlipPoint hillFlipSeed(const HillFlipSettings& settings, double beta, std::vector<std::complex<double>> theta,
                                         double amplitude, int newtonIterations = 8);
// Newton on F at a fixed damping with the normalization reference ubar = the point's own u (numerical).
[[nodiscard]] HillFlipPoint refineHillFlip(const HillFlipSettings& settings, double beta, HillFlipPoint point, int iterations,
                                           double* residual = nullptr);
// The tangent d(theta, u, A)/d beta (numerical), with the normalization of `point` held fixed.
[[nodiscard]] HillFlipPoint hillFlipTangent(const HillFlipSettings& settings, double beta, const HillFlipPoint& point);
// theta(0) and theta'(0) of a point (numerical).
[[nodiscard]] std::array<double, 2> hillFlipState(const HillFlipPoint& point);

struct HillFlipCertificate {
    bool proved{};
    double betaLow{}, betaHigh{}, beta0{};
    double amplitude0{}, slope{}, radius{};   // A*(beta) in amplitude0 + slope (beta - beta0) +- radius
    numerics::Interval amplitudeHull;          // over the box
    double y0{}, z0{}, zTotal{};               // the bounds at the radius used
    std::array<numerics::Interval, 2> state;   // (theta(0), theta'(0)) at beta0
    double seconds{};
    std::string failure;
};
// `minimumRadius`: the smallest ball radius accepted (a cover uses it to contain the previous box's solution).
[[nodiscard]] HillFlipCertificate certifyHillFlipBox(const HillFlipSettings& settings, numerics::Interval beta,
                                                     const HillFlipPoint& center, const HillFlipPoint& tangent,
                                                     double minimumRadius = 0);

struct HillFlipCover {
    std::vector<HillFlipCertificate> boxes;   // consecutive; each box's ball contains the previous box's solution at the shared
                                              // damping, so the boxes prove one continuous curve
    std::size_t failures{};
    double from{}, to{}, reached{};
    bool complete{};
    double seconds{};
};
// Covers [from, to] by consecutive certified boxes starting from a flip point at `from` (adaptive widths, halved on failure).
[[nodiscard]] HillFlipCover coverHillFlip(const HillFlipSettings& settings, double from, double to, HillFlipPoint seed,
                                          double initialWidth, double minimumWidth, std::size_t maxBoxes);
// Numerical continuation of a flip point in the damping.
[[nodiscard]] HillFlipPoint continueHillFlip(const HillFlipSettings& settings, double from, double to, HillFlipPoint point,
                                             std::size_t steps);

}  // namespace dynsyslab::core
