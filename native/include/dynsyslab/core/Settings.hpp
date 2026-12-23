#pragma once
// Default settings as data. Every default of the suite (systems and their presets, views, solver and analysis settings) is a
// value in a JSON file under resources/settings, read when the program runs: changing one needs an edit and a restart, no
// build. docs/architecture/SETTINGS.md.
//
// A document is named by its path without the extension ("systems/nonlinear_pendulum"). It is looked for in
//   1. the folder of the environment variable DYNSYSLAB_SETTINGS, when set (nothing else is then read);
//   2. resources/settings beside the program's folder (an installed copy) or above it (a source checkout);
//   3. the copy compiled into the library, so a program that embeds the core without its files still runs.
// With an installed copy, a file of the same name in the user's settings folder (%LOCALAPPDATA%/DynSysLab/settings) is laid
// over it: only the values it names change, and they survive the installation of a new version. Objects are merged by
// name, lists of keyed objects (such as presets) by "key", and anything else is replaced.
#include <dynsyslab/core/Json.hpp>

#include <filesystem>
#include <string>

namespace dynsyslab::core::settings {

// The document, read once per run. Throws std::runtime_error naming the file when it is missing or malformed.
[[nodiscard]] const json::Value& document(const std::string& name);
[[nodiscard]] bool has(const std::string& name);
// The value at a dotted path of a document; throws when it is absent: a default has no second copy in the code.
[[nodiscard]] const json::Value& value(const std::string& name, const std::string& path);
[[nodiscard]] double number(const std::string& name, const std::string& path);
[[nodiscard]] bool flag(const std::string& name, const std::string& path);
[[nodiscard]] std::string text(const std::string& name, const std::string& path);

[[nodiscard]] std::filesystem::path folder();       // the files in use; empty when only the compiled copy is there
[[nodiscard]] std::filesystem::path userFolder();   // the user's own values; empty when they do not apply
// base with the values of changes laid over it, by the rule above.
[[nodiscard]] json::Value merged(json::Value base, const json::Value& changes);

}  // namespace dynsyslab::core::settings
