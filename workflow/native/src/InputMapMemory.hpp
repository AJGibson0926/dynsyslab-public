#pragma once
// input_map "input_memory": constant B_psi fitted jointly with the input memory of a causal-history estimate,
// and the window screening that needs only the fit (research/rpe-echo-xi-koopman-2026-12-03/REPORT.md).
#include "HeldInputRecords.hpp"

#include <dynsyslab/core/KoopmanModel.hpp>

#include <string>

namespace dynsyslab::workflow::postprocess_detail {

// Per mode j: q_k = psihat_{k+1} - mu_j psihat_k = beta_0 u_k + sum_{l=1..L} beta_l u_{k-l} (least squares on the
// held-input pairs, L = memory lags = the history window). With psihat_k = psi_k + sum_l F_l u_{k-l} and
// psi_{k+1} = mu psi_k + b_d u_k: beta_0 = b_d + F_1, beta_l = F_{l+1} - mu F_l, F_{L+1} = 0, so F follows by
// back-substitution and b_d = beta_0 - F_1. Stores the constant map (b continuous and discrete) with its inputMemory.
// Diagnostics: residual, the memory's lag centroid, the memoryless b (the plain held-input fit) with its magnitude
// ratio and phase error against b, and for oscillatory modes the loop-rate ceiling of one-pair KLQR with and
// without the memory removed (discrete loop, statement 2 of docs/architecture/TRACKING_PREDICTION.md).
[[nodiscard]] json::Value::Object heldInputMemoryRegression(dynsyslab::core::KoopmanModel& model,
    const HeldInputRecords& records, const json::Value& settings, const std::string& mapName, std::size_t lags);

}  // namespace dynsyslab::workflow::postprocess_detail
