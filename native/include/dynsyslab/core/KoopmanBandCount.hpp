#pragma once
// Two spectral checks on fitted Koopman (ResDMD) spectra of a map P.
//
// Band counter. On an attractor made of n cyclically permuted bands (or an n-cycle), the Koopman
// operator of P has the n-th roots of unity as eigenvalues, with eigenfunctions the indicator
// combinations of the bands (Mezic 2005, Nonlinear Dyn. 41:309; Budisic, Mohr and Mezic 2012,
// Chaos 22:047510). Fitted eigenvalues are trusted only with a small eigenpair residual (ResDMD,
// Colbrook and Townsend 2024, Comm. Pure Appl. Math. 77:221). The count of unimodular eigenvalues
// with small residuals is n when they form the group of n-th roots of unity.
//
// Tower check. K_{P^p} = (K_P)^p, so by the spectral mapping theorem sigma(K_{P^p}) = sigma(K_P)^p:
// each eigenvalue mu of a fit of P, raised to the p-th power, must lie near an eigenvalue of a fit
// of P^p from the same data (research/koopman-renormalization THEORY.md, Theorem A).
#include <complex>
#include <cstddef>
#include <limits>
#include <vector>

namespace dynsyslab::core {

struct UnimodularCount {
    std::vector<std::size_t> modes;  // indices of the counted eigenvalues
    std::size_t count = 0;
    bool rootsOfUnity = false;       // max |z^count - 1| below the root tolerance
    double rootDefect = 0.0;         // max |z^count - 1| over the counted eigenvalues
};

// Eigenvalues with ||z| - 1| < modulusTolerance and residual < residualTolerance (a residual
// that is NaN or missing, as +infinity, never counts).
[[nodiscard]] UnimodularCount countUnimodularEigenvalues(const std::vector<std::complex<double>>& multipliers,
                                                         const std::vector<double>& residuals,
                                                         double modulusTolerance = 0.01,
                                                         double residualTolerance = 0.05,
                                                         double rootTolerance = 0.02);

struct TowerComparison {
    std::vector<std::size_t> modes;   // eigenvalues of P with |mu| >= minimumModulus
    std::vector<double> distances;    // min over eig(P^p) of |nu - mu^p|, per mode
    double maximumDistance = 0.0;
};

[[nodiscard]] TowerComparison compareKoopmanTower(const std::vector<std::complex<double>>& eigenvaluesOfP,
                                                  const std::vector<std::complex<double>>& eigenvaluesOfPower,
                                                  std::size_t power, double minimumModulus = 0.02);

}  // namespace dynsyslab::core
