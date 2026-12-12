#pragma once
// Internal layout and numerics shared by HillFlipNumerics.cpp and HillFlipProof.cpp (HillFlip.hpp).
#include <dynsyslab/core/HillFlip.hpp>

#include <complex>
#include <vector>

namespace dynsyslab::core::hill {

// Unknowns: theta_n (n = -N..N), then u at doubled odd indices j = 2k - 2N - 1 (k = 0..2N+1), then A.
struct Layout {
    int N, nTheta, nU;
    std::size_t size;
    explicit Layout(int harmonics);
    [[nodiscard]] std::size_t theta(int n) const { return std::size_t(n + N); }
    [[nodiscard]] std::size_t u(int k) const { return std::size_t(nTheta + k); }
    [[nodiscard]] int uIndex(int k) const { return 2 * k - 2 * N - 1; }   // doubled index of u-coefficient k
};

// The linear part -f^2 + i beta f at frequency f = j / 2.
inline std::complex<double> lin(int j, double beta) { const double f = 0.5 * j; return {-f * f, beta * f}; }

struct Evaluation {
    std::vector<std::complex<double>> value, beta, jacobian;   // F, dF/dbeta, DF (row-major size x size)
};
// F, dF/dbeta and (when asked) DF at a point, in double precision (sin, cos and products by a fine DFT grid).
Evaluation evaluate(const HillFlipSettings& settings, double beta, const HillFlipPoint& point, bool derivative);
std::vector<std::complex<double>> solve(std::vector<std::complex<double>> a, std::vector<std::complex<double>> b);
std::vector<std::complex<double>> inverse(const std::vector<std::complex<double>>& a, std::size_t n);
void symmetrize(HillFlipPoint& point);

}  // namespace dynsyslab::core::hill
