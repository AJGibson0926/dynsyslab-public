#pragma once
// Viewer pages of transfer_operator query results (TransferOperatorPayload.cpp): the spectrum on each function space
// against the unit circle and the essential radius, on its pseudospectrum, the densities, and the eigenpair table.
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Json.hpp>

#include <string>

namespace dsl {
[[nodiscard]] bool isTransferOperatorDocument(const std::string& schema);
[[nodiscard]] Payload buildTransferOperatorPayload(const dynsyslab::core::json::Value& document, const std::string& source);
}  // namespace dsl
