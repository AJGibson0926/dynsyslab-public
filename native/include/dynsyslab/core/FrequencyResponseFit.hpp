#pragma once
// Two readings of a sampled SISO frequency response H(jw) (a loop, a plant or a controller).
//
// Minimum-phase test. For a stable, minimum-phase H, Bode's gain-phase relation fixes the phase from
// the gain alone: phi_min(w0) = (1/pi) int (d ln|H| / du) ln coth(|u| / 2) du, u = ln(w / w0) (Bode
// 1945, Network Analysis and Feedback Amplifier Design, ch. 14). The measured phase minus phi_min is
// the excess lag of delays and right-half-plane zeros: a pure delay tau adds w tau.
//
// Rational fit. H(s) ~ N(s) / D(s), D monic, by Levy's linearised least squares: minimise
// sum |W(w) (H D - N)|^2 over the coefficients (Levy 1959, IRE Trans. Automatic Control 4:37), with
// the weight W = 1 / |s^d + 1| that keeps high frequencies from dominating. Poles and zeros are the
// roots of D and N (companion-matrix eigenvalues).
#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct MinimumPhaseReading {
    double frequency{};          // w0
    double measuredPhase{};      // unwrapped, on the minimum-phase branch at the lowest frequency (rad)
    double minimumPhase{};       // Bode's phi_min(w0) (rad)
    double excessPhase{};        // minimumPhase - measuredPhase (rad); > 0 is extra lag
    double equivalentDelay{};    // excessPhase / w0
};

// The reading at w0 on a strictly increasing positive grid of at least 40 points. The end slopes of
// ln|H| are extended over `extensionDecades` beyond each end (Bode's integral converges slowly).
[[nodiscard]] MinimumPhaseReading minimumPhaseReading(const std::vector<double>& frequencies,
                                                      const std::vector<std::complex<double>>& response, double w0,
                                                      double extensionDecades = 6.0);

struct RationalFit {
    std::vector<double> numerator, denominator;  // highest power first; denominator monic
    std::vector<std::complex<double>> zeros, poles;
    double maximumRelativeError{};               // max |fit - H| / |H| over the fitted band
    std::size_t samples{};
};

// N of degree numeratorDegree, D of degree denominatorDegree, on the samples with w <= maximumFrequency
// (all when not positive).
[[nodiscard]] RationalFit levyRationalFit(const std::vector<double>& frequencies,
                                          const std::vector<std::complex<double>>& response,
                                          std::size_t numeratorDegree, std::size_t denominatorDegree,
                                          double maximumFrequency = 0.0);

// Roots of a real polynomial, highest power first (leading zeros dropped).
[[nodiscard]] std::vector<std::complex<double>> polynomialRoots(std::vector<double> coefficients);

}  // namespace dynsyslab::core
