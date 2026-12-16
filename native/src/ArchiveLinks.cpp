#include <dynsyslab/core/ArchiveLinks.hpp>

#include <dynsyslab/core/StorageLocations.hpp>

#include <algorithm>
#include <cctype>
#include <system_error>

namespace dynsyslab::core {
namespace fs = std::filesystem;
namespace {

bool isLink(const fs::directory_entry& entry) {
    std::error_code error;
    const auto type = entry.symlink_status(error).type();
#ifdef _WIN32
    if (type == fs::file_type::junction) return true;
#endif
    return type == fs::file_type::symlink;
}

// Windows compares names without case; "\\?\UNC\host" and "\\host" are one place.
std::string folded(std::string text) {
    for (char& c : text) c = c == '\\' ? '/' : static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    if (text.rfind("//?/unc/", 0) == 0) text = "//" + text.substr(8);
    else if (text.rfind("//?/", 0) == 0) text = text.substr(4);
    return text;
}
std::string folder(const fs::path& path) {
    auto text = folded(path.lexically_normal().generic_u8string());
    if (!text.empty() && text.back() != '/') text += '/';
    return text;
}
bool under(const std::vector<std::string>& folders, std::string_view path) {
    for (const auto& item : folders)
        if (path.size() + 1 >= item.size() && path.substr(0, item.size() - 1) == std::string_view(item).substr(0, item.size() - 1)
            && (path.size() == item.size() - 1 || path[item.size() - 1] == '/')) return true;
    return false;
}

// "//host/share" of a network path, the drive of any other.
fs::path placeOf(const fs::path& target) {
    const auto text = target.generic_u8string();
    const bool unc = folded(text).rfind("//", 0) == 0;
    if (!unc) return target.root_path();
    const auto clean = folded(text).size() == text.size() ? text : "//" + text.substr(text.size() - folded(text).size() + 2);
    const auto share = clean.find('/', 2);
    return fs::u8path(clean.substr(0, share == std::string::npos ? share : clean.find('/', share + 1))).make_preferred();
}

}  // namespace

ArchiveLinks ArchiveLinks::of(const fs::path& archiveRoot) {
    ArchiveLinks result;
    const auto read = [&](const fs::path& parent, const std::string& prefix, bool deeper, auto&& self) -> void {
        std::error_code error;
        for (fs::directory_iterator entry(parent, fs::directory_options::skip_permission_denied, error), end;
             !error && entry != end; entry.increment(error)) {
            const auto name = prefix + entry->path().filename().u8string();
            if (isLink(*entry)) {
                std::error_code unreadable;
                result.items_.push_back({name, fs::read_symlink(entry->path(), unreadable)});
                continue;
            }
            std::error_code ignored;
            if (deeper && entry->is_directory(ignored)) self(entry->path(), name + '/', false, self);
        }
    };
    read(archiveRoot, "", true, read);
    for (const auto& link : result.items_) {
        result.relative_.push_back(folded(link.relativePath) + '/');
        result.full_.push_back(folder(fs::absolute(archiveRoot) / fs::u8path(link.relativePath)));
        if (!link.target.empty()) result.full_.push_back(folder(link.target));
    }
    return result;
}

bool ArchiveLinks::containsRelative(std::string_view relativePath) const {
    return !relative_.empty() && under(relative_, folded(std::string(relativePath)));
}

bool ArchiveLinks::contains(const fs::path& path) const {
    return !full_.empty() && under(full_, folded(path.lexically_normal().generic_u8string()));
}

std::vector<RemoteStorage> remoteStorage(const fs::path& archiveRoot) {
    std::vector<RemoteStorage> result;
    for (const auto& location : storageLocations(archiveRoot))
        if (location.name != "primary") result.push_back({location.name, location.root, 0});
    const auto links = ArchiveLinks::of(archiveRoot);
    for (const auto& link : links.items()) {
        if (link.target.empty()) continue;
        const auto target = folder(link.target);
        auto at = std::find_if(result.begin(), result.end(), [&](const auto& item) { return target.rfind(folder(item.root), 0) == 0; });
        if (at == result.end()) at = result.insert(result.end(), RemoteStorage{{}, placeOf(link.target), 0});
        ++at->linkedFolders;
    }
    return result;
}

}  // namespace dynsyslab::core
