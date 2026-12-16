#pragma once
// Viewer pages of one-dimensional map query results (IntervalMapPayload.cpp): cobweb, orbit diagram, Lyapunov exponent
// and entropy against the parameter, invariant density against the exact one, transfer spectrum, correlations, returns.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <string>

namespace dsl {
[[nodiscard]] bool isIntervalMapDocument(const std::string& schema);
[[nodiscard]] Payload buildIntervalMapPayload(const dynsyslab::core::json::Value& document, const std::string& source);
}  // namespace dsl
