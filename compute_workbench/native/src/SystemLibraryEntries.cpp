#include "SystemLibraryEntries.hpp"
#include "SystemLibraryStore.hpp"

#include <dynsyslab/core/Json.hpp>

#include <algorithm>
#include <mutex>
#include <utility>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace dsl::compute {
namespace {

std::wstring wide(const std::string& utf8) {
#ifdef _WIN32
    if (utf8.empty()) return {};
    const int size = MultiByteToWideChar(CP_UTF8, 0, utf8.data(), static_cast<int>(utf8.size()), nullptr, 0);
    std::wstring out(static_cast<std::size_t>(size), L'\0');
    MultiByteToWideChar(CP_UTF8, 0, utf8.data(), static_cast<int>(utf8.size()), out.data(), size);
    return out;
#else
    return std::wstring(utf8.begin(), utf8.end());
#endif
}

struct Catalogue {
    std::vector<SystemLibrarySection> sections;
    std::vector<std::pair<std::string, std::string>> systems;   // identifier, class, in display order
};

// library.json as it is now; parsed again only when its text changes. Without it every system is in one section.
Catalogue catalogue() {
    static std::mutex lock;
    static std::string seen;
    static Catalogue parsed;
    const auto text = systemLibraryFile("library.json");
    std::lock_guard guard(lock);
    if (text != seen || parsed.sections.empty()) {
        Catalogue next;
        try {
            const auto root = dynsyslab::core::json::parse(text);
            for (const auto& s : root.at("sections").array())
                next.sections.push_back({s.at("family").string(), s.at("class").string(),
                                         wide(s.at("family_title").string()), wide(s.at("title").string())});
            for (const auto& s : root.at("systems").array())
                next.systems.emplace_back(s.at("id").string(), s.at("class").string());
        } catch (...) { next = {}; }
        if (next.sections.empty()) next.sections.push_back({"", "", L"Systems", L""});
        parsed = std::move(next);
        seen = text;
    }
    return parsed;
}

}  // namespace

std::vector<SystemLibrarySection> systemLibrarySections() { return catalogue().sections; }

std::size_t systemLibraryRank(std::string_view identifier) {
    const auto systems = catalogue().systems;
    return static_cast<std::size_t>(std::find_if(systems.begin(), systems.end(),
        [&](const auto& s) { return s.first == identifier; }) - systems.begin());
}

std::size_t systemLibrarySectionOf(std::string_view identifier, std::string_view family) {
    const auto all = catalogue();
    const auto known = std::find_if(all.systems.begin(), all.systems.end(), [&](const auto& s) { return s.first == identifier; });
    const std::string kind = known == all.systems.end() ? std::string() : known->second;
    std::size_t section = all.sections.size() - 1;
    for (std::size_t i = 0; i < all.sections.size(); ++i) {
        if (all.sections[i].family != family) continue;
        section = i;
        if (all.sections[i].kind == kind) break;
    }
    return section;
}

}  // namespace dsl::compute
