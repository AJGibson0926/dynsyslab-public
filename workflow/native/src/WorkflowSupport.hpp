#pragma once

#include <cstddef>
#include <filesystem>
#include <string>

namespace dynsyslab::workflow::detail {

[[nodiscard]] std::string jsonEscape(const std::string& value);
[[nodiscard]] std::string timestamp();
// For a file: letters, digits, - and _, shortened to 64 characters.
[[nodiscard]] std::string safeName(std::string value,
                                   const std::string& fallback = "native-result");
// A name of at most `limit` (over 32) characters: a longer one keeps its start and its end with a hash of the whole between them.
// Windows refuses a path of 260 characters, and labels and derived names grow without bound; the full name is in the metadata.
[[nodiscard]] std::string shortenedName(std::string value, std::size_t limit);
// Unique within and across processes (clock ticks, process id, a counter): seeds identifiers that
// must differ even when the same label is submitted twice within one second.
[[nodiscard]] std::string uniqueToken();
// Current UTC time as 2026-12-10T21:04:05Z.
[[nodiscard]] std::string isoUtcNow();
// Writes text to path.partial and renames it over path (retrying while a reader holds the file);
// false when the file could not be published.
bool atomicTextFile(const std::filesystem::path& path, const std::string& text, int attempts = 40);
// The same with its folder made, as an error when it fails; `what` names the file in the message.
void publishTextFile(const std::filesystem::path& path, const std::string& text, const char* what);
void atomicProgress(const std::filesystem::path& path, double fraction,
                    std::size_t complete, std::size_t planned,
                    const std::string& message);

}  // namespace dynsyslab::workflow::detail
