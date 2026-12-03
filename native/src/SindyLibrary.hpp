#pragma once
// Internal pieces shared by the Koopman SINDy fits (SINDy.cpp, SindyEigenvalues.cpp).
#include <complex>
#include <cstddef>
#include <dynsyslab/core/SINDy.hpp>

#include <memory>
#include <vector>

namespace dynsyslab::core::sindy_detail {

// Per-axis center (the options' own, else the mean) and RMS deviation from it (0 and 1 when not normalizing).
void normalization(const std::vector<double>& states, std::size_t samples, std::size_t dimension,
                   const KoopmanSINDyOptions& options, std::vector<double>& center, std::vector<double>& scale);
// Theta: the polynomial library at each sample (samples x features), on normalized variables.
std::vector<double> featureMatrix(const std::vector<double>& states, std::size_t samples, std::size_t dimension,
                                  const std::vector<std::size_t>& exponents, const std::vector<double>& center,
                                  const std::vector<double>& scale);
// Second-order, nonuniform-step finite differences along the rows.
std::vector<double> finiteDifference(const std::vector<double>& values, std::size_t samples, std::size_t columns,
                                     const std::vector<double>& time);
// Gamma: the rate of every library function along the dynamics, grad(theta)·xdot (samples x features).
std::vector<double> featureDerivative(const std::vector<double>& states, const std::vector<double>& velocities,
                                      std::size_t samples, std::size_t dimension,
                                      const std::vector<std::size_t>& exponents, const std::vector<double>& center,
                                      const std::vector<double>& scale);
// [1 Theta Gamma] = Q [ones theta gamma]: the two matrices' action on coefficients and the constant function,
// reduced by QR to at most 2n + 1 rows once per fit (no squaring of their condition numbers).
struct ReducedPair { std::vector<double> theta, gamma, ones; std::size_t rows{}, n{}; };
ReducedPair reducePair(const std::vector<double>& theta, const std::vector<double>& gamma, std::size_t rows, std::size_t n);
// Sequentially thresholded minimizer of ||(Gamma - lambda Theta) xi|| / ||Theta xi|| (unit coefficient norm).
// Where the library holds the constant and the equation does not (lambda != 0), the size of psi is that of its
// variation, ||Theta xi - mean||, and the constant is the one that minimizes the residual: the constant alone
// has ratio |lambda|, which noisy rates of a true eigenfunction can exceed, but no variation.
// A term is dropped when its contribution |xi_j| ||theta_j|| is below `threshold` times the largest one (a term
// that varies, times the largest that varies).
std::vector<std::complex<double>> sparseNullVector(const ReducedPair& pair, std::complex<double> lambda,
                                                   double threshold, std::size_t maximumIterations);

// Real feature Gram blocks, formed once per fit: A = ThetaᵀTheta, B = GammaᵀTheta,
// C = GammaᵀGamma (all features x features, row-major).
struct GramBlocks { std::vector<double> A, B, C; std::size_t n{}; };
GramBlocks gramBlocks(const std::vector<double>& theta, const std::vector<double>& gamma, std::size_t rows,
                      std::size_t n);
bool conjugatePartner(std::complex<double> left, std::complex<double> right);
// Dense complex solve (Gaussian elimination with partial pivoting).
std::vector<std::complex<double>> solveDense(std::vector<std::complex<double>> matrix,
                                             std::vector<std::complex<double>> rhs, std::size_t n);
// The anchored fit's coefficients: the thresholded solution of
// (Theta_aᵀTheta_a + w G(lambda)) xi = Theta_aᵀ psi, w = weight tr(Theta_aᵀTheta_a) / tr(G(lambda)).
std::vector<std::complex<double>> anchoredVector(const std::vector<double>& anchorGram, const GramBlocks& g,
                                                 std::complex<double> lambda,
                                                 const std::vector<std::complex<double>>& rhs, double weight,
                                                 double threshold, std::size_t maximumIterations);

// The library the generator equation is written in: the normalized polynomial table, or a given
// ExpansionDictionary on the raw coordinates.
struct Library {
    std::vector<std::size_t> exponents;
    std::vector<double> center, scale;
    std::shared_ptr<const ExpansionDictionary> dictionary;
    std::size_t dimension{}, features{};
    Library(const std::vector<double>& states, std::size_t samples, std::size_t dimension, const KoopmanSINDyOptions& options);
    std::vector<double> theta(const std::vector<double>& q, std::size_t rows) const;
    std::vector<double> gamma(const std::vector<double>& q, const std::vector<double>& v, std::size_t rows,
                              const KoopmanSINDyOptions& options) const;
};
// The sparse coefficient vector at lambda by the options' sparsification (SINDy.hpp).
std::vector<std::complex<double>> nullVector(const ReducedPair& pair, std::complex<double> lambda,
                                             const KoopmanSINDyOptions& options);

}  // namespace dynsyslab::core::sindy_detail
