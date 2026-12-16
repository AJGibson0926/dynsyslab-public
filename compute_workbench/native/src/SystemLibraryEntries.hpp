#pragma once

#include <cstddef>
#include <string>
#include <string_view>
#include <vector>

namespace dsl::compute {

// The classes of systems in the library, in display order, from library.json (SystemLibraryStore.hpp), read again when
// the file changes. Classes of one family of equations share a section.
struct SystemLibrarySection { std::string family, kind; std::wstring familyTitle, title; };
std::vector<SystemLibrarySection> systemLibrarySections();
// A system's place within its class.
std::size_t systemLibraryRank(std::string_view identifier);
// The section a system belongs to; the family's last section when its class is not listed.
std::size_t systemLibrarySectionOf(std::string_view identifier, std::string_view family);

}  // namespace dsl::compute
