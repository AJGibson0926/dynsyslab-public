#pragma once

#include <cstddef>
#include <filesystem>
#include <string>

namespace dynsyslab::workflow::detail {

[[nodiscard]] std::string jsonEscape(const std::string& value);
[[nodiscard]] std::string timestamp();
[[nodiscard]] std::string safeName(std::string value,
                                   const std::string& fallback = "native-result");
// Unique within and across processes (clock ticks, process id, a counter): seeds identifiers that
// must differ even when the same label is submitted twice within one second.
[[nodiscard]] std::string uniqueToken();
// Current UTC time as 2026-12-10T21:04:05Z.
[[nodiscard]] std::string isoUtcNow();
// Writes text to path.partial and renames it over path (retrying while a reader holds the file);
// false when the file could not be published.
bool atomicTextFile(const std::filesystem::path& path, const std::string& text, int attempts = 40);
void atomicProgress(const std::filesystem::path& path, double fraction,
                    std::size_t complete, std::size_t planned,
                    const std::string& message);

}  // namespace dynsyslab::workflow::detail
