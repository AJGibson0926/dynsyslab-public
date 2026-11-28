#pragma once
// A null vector as the right singular vector of the smallest singular value (Golub & Van Loan, Matrix
// Computations, 4th ed., 2013, sec. 2.4).

#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::numerics {

[[nodiscard]] std::vector<std::complex<double>> smallestRightSingularVector(
    const std::vector<std::complex<double>>& matrix,std::size_t rows,
    std::size_t columns);

}  // namespace dynsyslab::numerics
