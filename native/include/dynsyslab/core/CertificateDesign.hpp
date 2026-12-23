#pragma once
// Design of a forward-chart or family certificate from a target system (floating point only: nothing here is part of a
// proof; every number it chooses is re-checked by the validated pieces of core/ForwardChart.hpp and
// core/FamilyCertificate.hpp). Port of research/pendulum-atlas/runs/famcert/{oracle,design,designP,fitP,famlib}.py.
//
//  - ChartOracle: X(s) = (pi(P^N p(s)) - piC) / lambda and F2 = the same for P^{2N} on the line
//    p(s) = critical + Y lambda u + s |lambda| e, by classical RK4 with the variational equation, Richardson-extrapolated
//    (steps and 2 steps: the error falls as h^4; Richardson 1911).
//  - The critical point of F2 on the real line by Newton's method, the head of f - g in the basis x^2 w^k, x^3 w^k
//    (w = x^2 - c) by least squares (Householder QR; Golub & Van Loan, Matrix Computations, 4th ed., 2013, section 5.3),
//    and the polynomial P in the amplitude parameter p by a least-squares fit through the heads at several p.
//  - The choice of level (the smallest one whose Jacobian and 1-D distance fit the box of Chapter Q,
//    docs/reports/koopman-renormalization-2026-12/PLANAR_QUANTITATIVE.md) and of the interval J and the radius R.
// The target is the Feigenbaum fixed point g (Lanford 1982), here from the midpoints of the certified series.
#include <dynsyslab/core/FamilyCertificate.hpp>

#include <complex>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct ChartOracle {
    double beta{0}, a{0}, kappa{1}, omega{1}, phase{0}, linear{0}, cubic{0}, bias{0};
    ForwardChartFrame frame;
    int periods{32}, steps{160};          // steps per forcing period
    std::complex<double> gamma{0};
    struct Values { std::vector<std::complex<double>> x, dx, f2, df2; };
    // X, dX/ds (and F2, dF2/ds when both) at the points s of the line through the slice Y.
    [[nodiscard]] Values evaluate(const std::vector<std::complex<double>>& s, std::complex<double> gamma, double y, bool both) const;
    // Richardson extrapolation from steps and 2 steps.
    [[nodiscard]] Values extrapolated(const std::vector<std::complex<double>>& s, std::complex<double> gamma, double y) const;
};

// The tilted functional: e' = (e + t u) / |e + t u|, and piC = the u-coordinate of the critical point in the basis (u, e').
[[nodiscard]] ForwardChartFrame tiltedFrame(const ForwardChartFrame& f, double tilt);

struct DesignCritical { double s{0}, c{0}, v{0}; };
// The critical point s* of F2 on the real line (Newton with a central difference for F2''), c = X(s*), v = F2(s*). With
// guess = NaN the start is the sign change of F2' on [-span, span] with X nearest 0 and F2 nearest 1.
[[nodiscard]] DesignCritical designCritical(const ChartOracle& o, std::complex<double> gamma, double guess, double span = 12);

// psi(z) = sum q_k (z - c)^k and g(x) = alpha psi(psi(x^2 / alpha^2)^2) from the certified series' midpoints.
[[nodiscard]] std::complex<double> feigenbaumG(const FeigenbaumG& g, std::complex<double> x);

struct HeadFit {
    std::vector<double> head;   // 2L real coefficients of f - g: x^2 w^k (k < L), then x^3 w^k
    double residual{0};         // sample sup of the fit's residual
    int samples{0};
    DesignCritical critical;
};
// The head of f_gamma - g, f = H(F2) o H(X)^{-1}, H(x) = h((x - c) / (v - c)), h(t) = t + t (t - 1) sum h_k t^k, on the sample
// points s whose image H(X) lies in {|x^2 - c| <= rhoOut} (real gamma: the conjugate samples are added).
[[nodiscard]] HeadFit designHead(const ChartOracle& o, double gamma, const std::vector<std::complex<double>>& samples,
                                 const std::vector<double>& h, std::size_t L, double guess, double c = 0.7, double rhoOut = 2.2);
// designHead in two steps: the chart samples (the cost) and the fit for a given h.
struct HeadSamples { DesignCritical critical; ChartOracle::Values values; };
[[nodiscard]] HeadSamples sampleHead(const ChartOracle& o, double gamma, const std::vector<std::complex<double>>& samples, double guess);
[[nodiscard]] HeadFit fitHead(const HeadSamples& samples, const std::vector<double>& h, std::size_t L, double c = 0.7, double rhoOut = 2.2);
// x = H(X) and r = H(F2) - g(H(X)) at every sample and its conjugate (no D_out filter): what fitHead fits.
struct HeadResiduals { std::vector<std::complex<double>> x, r; };
[[nodiscard]] HeadResiduals headResiduals(const HeadSamples& samples, const std::vector<double>& h);
// The conjugacy h (first two coefficients varied from the given start) that minimizes w of the head at these samples.
[[nodiscard]] std::vector<double> fitChartConjugacy(const HeadSamples& samples, std::vector<double> h, const AdaptedNorm& n, std::size_t L,
                                                    double* w = nullptr);
// Least squares: coefficient rows [degree + 1][columns] of a polynomial in p through the rows values[i] at ps[i].
[[nodiscard]] std::vector<std::vector<double>> fitInParameter(const std::vector<double>& ps, const std::vector<std::vector<double>>& values,
                                                              int degree);
// Householder least squares min ||A x - b|| (A row-major, rows x cols, rows >= cols).
[[nodiscard]] std::vector<double> leastSquares(std::vector<double> A, std::size_t rows, std::size_t cols, std::vector<double> b);

// The level: the smallest one whose Jacobian b_N is at most b0 and whose 1-D distance after the best conjugacy, on the
// disc of the box, times c2sharp, is at most r1 (design rule; the certificate then decides).
struct LevelCandidate { int level{}; double jacobian{}, distance{}; };
struct LevelChoice { int level{-1}; std::string reason; };
[[nodiscard]] LevelChoice chooseLevel(const std::vector<LevelCandidate>& levels, double c2sharp, double r1, double b0);

// The interval J = [-a, a] (in p) and the predicted margins of items 1 to 3 for a defect target delta: a is the value that
// maximizes the smallest of the three relative margins. Floating-point design values.
struct IntervalProposal {
    double a{0}, margin1{0}, margin2{0}, lPrime{0}, l{0};
    bool feasible{false};
    std::string note;
};
[[nodiscard]] IntervalProposal proposeInterval(const AdaptedNorm& n, const HeadPolynomial& P, double delta, double R);

}  // namespace dynsyslab::core
