#pragma once
// The estimator's account of its own accuracy, archived beside its traces by the standalone KLQE (EstimatorFactory) and by
// KLQE -> KLQR output feedback (EstimatedControl):
//   estimator_true_state     the plant state at every estimator sample (what the sensors were simulated from);
//   estimation_error         x_hat - x on the estimator clock, when the decoded output has one value per state;
//   state_estimate_variance  diag(C_x P C_x^T): the steady-state variance of the decoded estimate that the Kalman-Bucy
//                            design predicts, P the solution of the filter Riccati equation (Kalman & Bucy 1961). For a
//                            Koopman observer the lifted P is mapped through the K-ROM's state reconstruction
//                            (Surana & Banaszuk 2016, "Linear observer synthesis for nonlinear systems using Koopman
//                            operator framework", IFAC-PapersOnLine 49(18)).
#include <dynsyslab/core/Estimation.hpp>
#include <dynsyslab/core/Archive.hpp>

#include <vector>

namespace dynsyslab::workflow {

inline void storeEstimatorAccuracy(const core::KoopmanLQEDesign& design, const std::vector<double>& truth,
                                   const std::vector<double>& output, std::size_t rows, core::NpzRecord& archive) {
    if (!rows || truth.empty() || truth.size() % rows) return;
    const std::size_t states = truth.size() / rows;
    archive.arrays["estimator_true_state"] = core::NpyArray::fromDoubles({rows, states}, truth);
    if (output.size() == truth.size()) {
        std::vector<double> error(output.size());
        for (std::size_t k = 0; k < error.size(); ++k) error[k] = output[k] - truth[k];
        archive.arrays["estimation_error"] = core::NpyArray::fromDoubles({rows, states}, error);
    }
    const std::size_t m = design.outputDimension, n = design.solution.stateDimension;
    const auto& C = design.stateReconstructionMatrix;
    const auto& P = design.solution.covariance;
    if (!m || !n || C.size() != m * n || P.size() != n * n) return;
    std::vector<double> variance(m);
    for (std::size_t i = 0; i < m; ++i) {
        double sum = 0;
        for (std::size_t a = 0; a < n; ++a)
            for (std::size_t b = 0; b < n; ++b) sum += C[i * n + a] * P[a * n + b] * C[i * n + b];
        variance[i] = sum;
    }
    archive.arrays["state_estimate_variance"] = core::NpyArray::fromDoubles({m}, variance);
}

}  // namespace dynsyslab::workflow
