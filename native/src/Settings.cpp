#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

namespace dynsyslab::core::detail {
const std::map<std::string, std::string>& embeddedSettingsTexts();   // generated: SettingsData.cpp
}

namespace dynsyslab::core::settings {
namespace {
namespace fs = std::filesystem;

fs::path environmentPath(const char* name) {
#ifdef _WIN32
    const std::wstring wide(name, name + std::string(name).size());
    const DWORD size = GetEnvironmentVariableW(wide.c_str(), nullptr, 0);
    if (!size) return {};
    std::wstring value(size, L'\0');
    value.resize(GetEnvironmentVariableW(wide.c_str(), value.data(), size));
    return fs::path(value);
#else
    const char* value = std::getenv(name);
    return value ? fs::path(value) : fs::path();
#endif
}

// The file that holds this code: the core library, or the program it is linked into.
fs::path modulePath() {
#ifdef _WIN32
    HMODULE module = nullptr;
    if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                            reinterpret_cast<LPCWSTR>(&modulePath), &module)) return {};
    std::wstring buffer(32768, L'\0');
    buffer.resize(GetModuleFileNameW(module, buffer.data(), static_cast<DWORD>(buffer.size())));
    return fs::path(buffer);
#else
    Dl_info info{};
    return dladdr(reinterpret_cast<const void*>(&modulePath), &info) && info.dli_fname ? fs::absolute(info.dli_fname) : fs::path();
#endif
}

struct Places { fs::path base, user; };

const Places& places() {
    static const Places found = [] {
        Places p;
        std::error_code error;
        if (const auto chosen = environmentPath("DYNSYSLAB_SETTINGS"); !chosen.empty()) {
            if (!fs::is_directory(chosen, error))
                throw std::runtime_error("DYNSYSLAB_SETTINGS names no folder: " + chosen.u8string());
            p.base = chosen;
            return p;
        }
        const auto bin = modulePath().parent_path();
        for (auto at = bin; !at.empty(); at = at.parent_path()) {
            if (fs::is_directory(at / "resources" / "settings" / "systems", error)) { p.base = at / "resources" / "settings"; break; }
            if (at == at.parent_path()) break;
        }
        // A source checkout (it has the core's sources beside resources) runs with its own values only, so tests and
        // published computations do not depend on whose computer they run on.
        const bool checkout = !p.base.empty() && fs::is_directory(p.base.parent_path().parent_path() / "native" / "src", error);
        if (!checkout)
            if (const auto local = environmentPath("LOCALAPPDATA"); !local.empty()) p.user = local / "DynSysLab" / "settings";
        return p;
    }();
    return found;
}

json::Value parsed(const std::string& content, const std::string& where) {
    try { return json::parse(content); }
    catch (const std::exception& error) { throw std::runtime_error("the settings file " + where + " is not valid JSON: " + error.what()); }
}

bool readFile(const fs::path& root, const std::string& name, json::Value& out) {
    if (root.empty()) return false;
    const auto path = root / fs::u8path(name + ".json");
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::string content{std::istreambuf_iterator<char>(in), {}};
    if (content.rfind("\xEF\xBB\xBF", 0) == 0) content.erase(0, 3);   // a byte-order mark, as Notepad may write
    out = parsed(content, path.u8string());
    return true;
}

// Null when there is no such document.
const json::Value* find(const std::string& name) {
    static std::mutex mutex;
    static std::map<std::string, std::unique_ptr<const json::Value>> loaded;
    std::lock_guard<std::mutex> lock(mutex);
    const auto known = loaded.find(name);
    if (known != loaded.end()) return known->second.get();
    json::Value result, own;
    bool present = readFile(places().base, name, result);
    if (!present) {
        const auto& texts = detail::embeddedSettingsTexts();
        if (const auto text = texts.find(name); text != texts.end()) { result = parsed(text->second, name); present = true; }
    }
    if (present && readFile(places().user, name, own)) result = merged(std::move(result), own);
    auto& slot = loaded[name];
    if (present) slot = std::make_unique<const json::Value>(std::move(result));
    return slot.get();
}

template <class Type>
const Type& typed(const std::string& name, const std::string& path, const char* kind) {
    const auto* held = std::get_if<Type>(&value(name, path).storage());
    if (!held) throw std::runtime_error("the setting " + path + " of " + name + ".json must be " + kind);
    return *held;
}
}  // namespace

json::Value merged(json::Value base, const json::Value& changes) {
    using Object = json::Value::Object;
    using Array = json::Value::Array;
    if (std::holds_alternative<Object>(base.storage()) && std::holds_alternative<Object>(changes.storage())) {
        for (const auto& [name, item] : changes.object()) {
            auto& slot = base.object()[name];
            slot = merged(std::move(slot), item);
        }
        return base;
    }
    const auto keyed = [](const json::Value& list) {
        if (!std::holds_alternative<Array>(list.storage()) || list.array().empty()) return false;
        for (const auto& item : list.array())
            if (!std::holds_alternative<Object>(item.storage()) || !item.object().count("key")) return false;
        return true;
    };
    if (keyed(base) && keyed(changes)) {
        for (const auto& item : changes.array()) {
            bool placed = false;
            for (auto& own : base.array())
                if (own.at("key").string() == item.at("key").string()) { own = merged(std::move(own), item); placed = true; break; }
            if (!placed) base.array().push_back(item);
        }
        return base;
    }
    return changes;
}

const json::Value& document(const std::string& name) {
    if (const auto* found = find(name)) return *found;
    throw std::runtime_error("no settings file " + name + ".json");
}

bool has(const std::string& name) { return find(name) != nullptr; }

const json::Value& value(const std::string& name, const std::string& path) {
    const json::Value* at = &document(name);
    for (std::size_t begin = 0; begin <= path.size();) {
        const auto end = std::min(path.find('.', begin), path.size());
        at = &at->at(path.substr(begin, end - begin));
        begin = end + 1;
    }
    if (at->isNull()) throw std::runtime_error("the settings file " + name + ".json has no value " + path);
    return *at;
}

double number(const std::string& name, const std::string& path) { return typed<double>(name, path, "a number"); }
bool flag(const std::string& name, const std::string& path) { return typed<bool>(name, path, "true or false"); }
std::string text(const std::string& name, const std::string& path) { return typed<std::string>(name, path, "text"); }

fs::path folder() { return places().base; }
fs::path userFolder() { return places().user; }

}  // namespace dynsyslab::core::settings
