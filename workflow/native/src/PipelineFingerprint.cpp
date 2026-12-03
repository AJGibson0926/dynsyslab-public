#include "PipelineFingerprint.hpp"

#include <dynsyslab/core/BuildInfo.hpp>
#include <dynsyslab/core/FileDigest.hpp>
#include <dynsyslab/core/LongPath.hpp>

#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <variant>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace dynsyslab::workflow::detail {
namespace {

std::filesystem::path thisModule() {
#ifdef _WIN32
    HMODULE module = nullptr;
    if (GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                           reinterpret_cast<LPCWSTR>(&thisModule), &module)) {
        std::wstring path(32768, L'\0');
        const DWORD length = GetModuleFileNameW(module, path.data(), DWORD(path.size()));
        if (length > 0 && length < path.size()) { path.resize(length); return path; }
    }
#endif
    return {};
}

std::string compute() {
    const auto module = thisModule();
    if (module.empty()) return "build:" + core::sha256Text(core::buildIdentityJson());  // no binary to read
    std::vector<std::filesystem::path> files{module};
    std::error_code error;
    for (const auto& entry : std::filesystem::directory_iterator(module.parent_path(), error)) {
        const auto name = entry.path().filename().u8string();
        if (entry.path() != module && name.rfind("dynsyslab", 0) == 0 && entry.path().extension() == L".dll")
            files.push_back(entry.path());
    }
    std::sort(files.begin() + 1, files.end());
    core::Sha256Stream digest;
    for (const auto& file : files) {
        digest.update(file.filename().u8string());
        digest.update(core::sha256File(file));
    }
    return digest.finish();
}

void addInputFiles(const core::json::Value& value, const std::string& key, std::string& text) {
    if (const auto* item = std::get_if<std::string>(&value.storage())) {
        if (key.rfind("output", 0) == 0 || key == "job_file" || key == "label") return;
        if (item->find_first_of("./\\") == std::string::npos || item->size() > 1024 || item->find('\n') != std::string::npos) return;
        std::error_code error;
        const auto path = core::extendedLengthPath(std::filesystem::absolute(std::filesystem::u8path(*item), error));
        if (error || !std::filesystem::is_regular_file(path, error) || error) return;
        const auto size = std::filesystem::file_size(path, error);
        text += "|" + *item + ":" + (size <= (std::uintmax_t(16) << 20) ? core::sha256File(path)
            : std::to_string(size) + "@" + std::to_string(std::filesystem::last_write_time(path, error).time_since_epoch().count()));
    }
    for (const auto& item : value.array()) addInputFiles(item, key, text);
    for (const auto& [name, item] : value.object()) addInputFiles(item, name, text);
}

}  // namespace

std::string inputFilesState(const core::json::Value& job) {
    std::string text;
    addInputFiles(job, "", text);
    return text;
}

const std::string& pipelineFingerprint() {
    static const std::string value = compute();
    return value;
}

}  // namespace dynsyslab::workflow::detail
