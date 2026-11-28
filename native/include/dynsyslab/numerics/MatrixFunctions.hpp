#pragma once
// The matrix exponential by scaling and squaring with Pade approximants (N. J. Higham, SIAM J. Matrix
// Anal. Appl. 26, 2005, 1179-1193), zero-order holds by the exponential of an augmented matrix (C. F.
// Van Loan, IEEE Trans. Autom. Control 23, 1978, 395-404) and Gramians (A. C. Antoulas, Approximation
// of Large-Scale Dynamical Systems, 2005, ch. 4).

#include <cstddef>
#include <vector>
#include <complex>

namespace dynsyslab::numerics {

struct SymmetricEigensystem {
    std::vector<double> eigenvalues;  // ascending
    std::vector<double> eigenvectors; // row-major, eigenvectors in columns
    std::size_t dimension{};
};

struct HermitianEigensystem {
    std::vector<double> eigenvalues; // ascending
    std::vector<std::complex<double>> eigenvectors; // columns, row major
};
[[nodiscard]] HermitianEigensystem hermitianEigensystem(
    const std::vector<std::complex<double>>& matrix,std::size_t dimension);

struct ZeroOrderHold {
    std::vector<double> transition; // states x states
    std::vector<double> response;   // states x inputs
    std::size_t states{};
    std::size_t inputs{};
};

[[nodiscard]] SymmetricEigensystem symmetricEigensystem(
    const std::vector<double>& matrix,std::size_t dimension);

[[nodiscard]] std::vector<double> matrixExponential(
    const std::vector<double>& matrix,std::size_t dimension,double scale=1.0);

[[nodiscard]] ZeroOrderHold zeroOrderHold(
    const std::vector<double>& generator,const std::vector<double>& input,
    std::size_t states,std::size_t inputs,double sampleTime);

[[nodiscard]] bool isDetectable(
    const std::vector<double>& generator,const std::vector<double>& output,
    std::size_t states,std::size_t outputs);

[[nodiscard]] std::vector<double> finiteObservabilityGramian(
    const std::vector<double>& generator,const std::vector<double>& output,
    std::size_t states,std::size_t outputs,double horizon);

[[nodiscard]] std::vector<double> infiniteObservabilityGramian(
    const std::vector<double>& generator,const std::vector<double>& output,
    std::size_t states,std::size_t outputs);

[[nodiscard]] std::vector<double> discreteInfiniteObservabilityGramian(
    const std::vector<double>& transition,const std::vector<double>& output,
    std::size_t states,std::size_t outputs);

}  // namespace dynsyslab::numerics
