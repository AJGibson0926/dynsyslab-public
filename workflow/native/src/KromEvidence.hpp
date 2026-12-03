#pragma once

#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>

#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace dynsyslab::workflow::postprocess_detail {

// The stable ids of `model`'s modes (its `selectedModes` of the krom in `parent`; empty: all).
[[nodiscard]] std::vector<std::size_t> inheritedSourceModes(
    const dynsyslab::core::NpzRecord& parent,
    const dynsyslab::core::KoopmanModel& model,
    const std::vector<std::size_t>& selectedModes);

}  // namespace dynsyslab::workflow::postprocess_detail
