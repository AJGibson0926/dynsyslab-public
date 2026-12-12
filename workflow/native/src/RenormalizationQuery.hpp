#pragma once
// Analytic query operations "feigenbaum_fixed_point" and "renormalization_profile" (RenormalizationQuery.cpp).
#include <dynsyslab/core/Json.hpp>
namespace dynsyslab::workflow {
core::json::Value evaluateFeigenbaumFixedPointQuery(const core::json::Value& request);
core::json::Value evaluateRenormalizationProfileQuery(const core::json::Value& request);
}  // namespace dynsyslab::workflow
