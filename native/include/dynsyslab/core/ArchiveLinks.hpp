#pragma once
// Archive folders that are links to storage elsewhere: a symbolic link or a junction in the archive root, or one level
// below it, to another drive or another computer. Everything here reads only the local directory entries. A link is never
// followed, because the other computer may be slow or switched off.
#include <cstddef>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

namespace dynsyslab::core {

struct ArchiveLink {
    std::string relativePath;        // of the link, from the archive root: "jg/004c7bc4f4"
    std::filesystem::path target;
};

class ArchiveLinks {
public:
    ArchiveLinks() = default;
    static ArchiveLinks of(const std::filesystem::path& archiveRoot);
    [[nodiscard]] const std::vector<ArchiveLink>& items() const { return items_; }
    [[nodiscard]] bool empty() const { return items_.empty(); }
    // Whether a path from the archive root goes through a link.
    [[nodiscard]] bool containsRelative(std::string_view relativePath) const;
    // Whether a full path goes through a link or lies in the folder one points to. Compares names; touches no file.
    [[nodiscard]] bool contains(const std::filesystem::path& path) const;

private:
    std::vector<ArchiveLink> items_;
    std::vector<std::string> relative_, full_;   // folded, sorted, each ending in '/'
};

// Where archives are kept outside the archive root: the registered locations (StorageLocations.hpp) and the places that
// linked folders point to.
struct RemoteStorage {
    std::string name;                // of a registered location; empty for one only known from links
    std::filesystem::path root;
    std::size_t linkedFolders = 0;
};
[[nodiscard]] std::vector<RemoteStorage> remoteStorage(const std::filesystem::path& archiveRoot);

}  // namespace dynsyslab::core
