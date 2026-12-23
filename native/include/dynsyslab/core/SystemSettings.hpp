#pragma once
// The default parameters, initial state and presets of a library system, from resources/settings/systems/<id>.json (schema
// dynsyslab.system-settings/v1; docs/architecture/SETTINGS.md). A default may be a number or an expression in the
// parameters settled before it, e.g. "equilibrium_radius_m" or "8/3".
#include <dynsyslab/core/System.hpp>

#include <map>
#include <string>
#include <variant>
#include <vector>

namespace dynsyslab::core {

using SettingNumber = std::variant<double, std::string>;   // a number, or an expression in the parameters

struct SystemValues {
    std::map<std::string, SettingNumber> parameters;
    std::vector<SettingNumber> initialState;   // empty: the system's own rule (or, in a preset, the default's)
};

struct SystemSettings {
    std::string defaultPreset;                 // the preset an unnamed one stands for; may be empty
    SystemValues defaults;
    std::vector<PresetDescriptor> presets;     // in the file's order
    std::map<std::string, SystemValues> presetValues;
};

// Throws when the system has no settings file, so a library system cannot lack one.
[[nodiscard]] const SystemSettings& systemSettings(const std::string& identifier);
// The default of one parameter for the configuration's preset, given the parameters it already holds: the preset's value,
// else the named bubble medium's (bubble-media.json), else the system's. Throws when the files give none.
[[nodiscard]] double defaultParameter(const SystemConfiguration& configuration, const std::string& name);
// The preset's initial state, else the system's; empty when the files give none.
[[nodiscard]] std::vector<double> defaultInitialState(const SystemConfiguration& configuration);
// The configuration's preset, or the system's default one when it names none; throws for a preset the system lacks.
[[nodiscard]] std::string settledPreset(const SystemConfiguration& configuration);

}  // namespace dynsyslab::core
