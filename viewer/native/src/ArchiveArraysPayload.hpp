#pragma once
// The "archive_arrays" view: archives whose declared kind (dynsyslab.data-object/v1) no other view
// presents, such as figure tables and reports. A table of the metadata's numbers and the scalar
// arrays, then one panel per array: a vector against the archive's clock when it lies on it, else
// against the index; a narrow matrix as one curve per column; any other matrix as a heat map.
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <filesystem>

namespace dsl {

[[nodiscard]] Payload buildArchiveArraysPayload(const std::filesystem::path& source,
    const dynsyslab::core::NpzRecord& record, const json::Value& metadata);

}  // namespace dsl
