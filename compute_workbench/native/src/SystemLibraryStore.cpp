#include "SystemLibraryStore.hpp"

#include <dynsyslab/core/Json.hpp>

#include <algorithm>
#include <fstream>
#include <map>
#include <mutex>
#include <sstream>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace dsl::compute {
namespace fs = std::filesystem;
namespace {

std::mutex lock;
fs::path chosen;   // set by setSystemLibraryDirectory

fs::path programPath() {
#ifdef _WIN32
    std::wstring buffer(32768, L'\0');
    const DWORD count = GetModuleFileNameW(nullptr, buffer.data(), static_cast<DWORD>(buffer.size()));
    if (count && count < buffer.size()) return fs::path(buffer.substr(0, count));
#endif
    return fs::current_path() / "program";
}

bool isLibrary(const fs::path& folder) {
    std::error_code ignored;
    return fs::is_regular_file(folder / "library.json", ignored);
}

fs::path search() {
    const auto program = programPath();
    const auto resources = program.parent_path().parent_path() / "resources";
    std::error_code ignored;
    if (const auto pointer = resources / "system-library.json"; fs::is_regular_file(pointer, ignored)) {
        try {
            const auto root = dynsyslab::core::json::load(pointer.wstring());
            const fs::path folder = fs::u8path(root.at("directory").string());
            if (isLibrary(folder)) return folder;
        } catch (...) {}   // an unreadable pointer falls back to the copy beside the program
    }
    if (isLibrary(resources / "system-library")) return resources / "system-library";
    for (auto folder = program.parent_path(); !folder.empty(); folder = folder.parent_path()) {
        if (isLibrary(folder / "resources" / "system-library")) return folder / "resources" / "system-library";
        if (folder == folder.parent_path()) break;
    }
    return resources / "system-library";
}

struct Cached { fs::file_time_type time; std::uintmax_t size = 0; std::string text; };
std::map<fs::path, Cached> cache;

}  // namespace

fs::path systemLibraryDirectory() {
    std::lock_guard guard(lock);
    static const fs::path found = search();   // where the library is does not change while the program runs; its files do
    return chosen.empty() ? found : chosen;
}

void setSystemLibraryDirectory(fs::path directory) {
    std::lock_guard guard(lock);
    chosen = std::move(directory);
}

std::string systemLibraryFile(const std::string& name) {
    const auto path = systemLibraryDirectory() / fs::path(name);
    std::error_code error;
    const auto time = fs::last_write_time(path, error);
    if (error) return {};
    const auto size = fs::file_size(path, error);
    if (error) return {};
    std::lock_guard guard(lock);
    auto& entry = cache[path];
    if (entry.time != time || entry.size != size || entry.text.empty()) {
        std::ifstream stream(path, std::ios::binary);
        std::ostringstream text;
        text << stream.rdbuf();
        entry = {time, size, text.str()};
        entry.text.erase(std::remove(entry.text.begin(), entry.text.end(), '\r'), entry.text.end());
    }
    return entry.text;
}

std::vector<std::string> systemLibraryNames() {
    std::vector<std::string> names;
    std::error_code error;
    for (fs::directory_iterator it(systemLibraryDirectory(), error), end; !error && it != end; it.increment(error))
        if (it->path().extension() == ".md") names.push_back(it->path().stem().string());
    std::sort(names.begin(), names.end());
    return names;
}

}  // namespace dsl::compute
