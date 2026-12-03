#pragma once
// The one-step residual of eigenpairs from their eigenfunctions' values at snapshot pairs (x, y = F(x)):
// sqrt(sum_k w_k |psi(y_k) - mu psi(x_k)|^2 / sum_k w_k |psi(x_k)|^2), one per pair (Eigenpair.hpp,
// "one-step"; Colbrook & Townsend, Comm. Pure Appl. Math. 77, 2024).
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core {

// `source` and `successor` are pairs x modes; `weights` one per pair (empty: uniform). NaN for a mode that
// vanishes at every source.
[[nodiscard]] inline std::vector<double> oneStepResiduals(const std::vector<std::complex<double>>& source,
    const std::vector<std::complex<double>>& successor, const std::vector<std::complex<double>>& multipliers,
    const std::vector<double>& weights = {}) {
    const std::size_t modes = multipliers.size(), pairs = modes ? source.size() / modes : 0;
    if (!pairs || source.size() != pairs * modes || successor.size() != source.size()
        || (!weights.empty() && weights.size() != pairs))
        throw std::invalid_argument("one-step residuals need the eigenfunctions' values at equally many sources and successors");
    std::vector<double> error(modes), norm(modes), out(modes, std::numeric_limits<double>::quiet_NaN());
    for (std::size_t k = 0; k < pairs; ++k)
        for (std::size_t j = 0; j < modes; ++j) {
            const double w = weights.empty() ? 1.0 : weights[k];
            const auto x = source[k * modes + j];
            error[j] += w * std::norm(successor[k * modes + j] - multipliers[j] * x);
            norm[j] += w * std::norm(x);
        }
    for (std::size_t j = 0; j < modes; ++j)
        if (norm[j] > 0) out[j] = std::sqrt(error[j] / norm[j]);
    return out;
}

}  // namespace dynsyslab::core
