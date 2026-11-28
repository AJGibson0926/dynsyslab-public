#pragma once
// Least squares by column-pivoted Householder QR or the SVD (Golub & Van Loan, Matrix Computations, 4th
// ed., 2013, secs. 5.4-5.5).

#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::numerics {

enum class LeastSquaresMethod {
    columnPivotedQr,
    divideAndConquerSvd
};

struct LeastSquaresOptions {
    LeastSquaresMethod method{LeastSquaresMethod::columnPivotedQr};
    double ridge{};
    double singularValueTolerance{};
};

[[nodiscard]] std::vector<double> solveLeastSquares(
    const std::vector<double>& matrix,std::size_t rows,std::size_t columns,
    const std::vector<double>& rightHandSide,std::size_t outputs,
    const LeastSquaresOptions& options={});

[[nodiscard]] std::vector<std::complex<double>> solveLeastSquares(
    const std::vector<std::complex<double>>& matrix,std::size_t rows,
    std::size_t columns,
    const std::vector<std::complex<double>>& rightHandSide,
    std::size_t outputs,const LeastSquaresOptions& options={});

}  // namespace dynsyslab::numerics
