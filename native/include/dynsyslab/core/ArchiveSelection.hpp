#pragma once
#include <dynsyslab/core/Archive.hpp>

namespace dynsyslab::core {
// Read only named stored NPY members, skipping unrelated scientific arrays without inflating
// them. Missing names are omitted. This does not replay recorded archives; callers requiring
// replay must use readNpz. ZIP/NPY decoding is shared with the ordinary archive reader.
[[nodiscard]] NpzRecord readNpzSelectedStored(const std::filesystem::path&,
    const std::vector<std::string>& names);
}
