#pragma once
// The "estimator" view of a solve with an online estimator (KLQE, LQE, ...), all on the estimator's clock: each state's
// estimate over its true value, and the error x_hat - x inside the +-2 sigma band the design predicts
// (state_estimate_variance, EstimatorAccuracy.hpp); then each measurement against the estimator's prediction of it, and
// the innovation. The Solver's Estimator page shows the same plots.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab_viewer/Json.hpp>

#include <filesystem>
#include <string>

namespace dsl {

[[nodiscard]] Payload estimatorPayload(const std::filesystem::path& source, const std::string& view,
                                       const dynsyslab::core::NpzRecord& record, const json::Value& metadata);

}  // namespace dsl
