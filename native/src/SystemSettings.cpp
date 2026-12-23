#include <dynsyslab/core/SystemSettings.hpp>

#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/Settings.hpp>

#include <cmath>
#include <memory>
#include <mutex>
#include <stdexcept>

namespace dynsyslab::core {
namespace {

SettingNumber settingNumber(const json::Value& value, const std::string& where) {
    if (const auto* number = std::get_if<double>(&value.storage())) return *number;
    if (const auto* text = std::get_if<std::string>(&value.storage())) return *text;
    throw std::runtime_error(where + " must be a number or an expression");
}

SystemValues valuesOf(const json::Value& entry, const std::string& where) {
    SystemValues out;
    if (!entry.at("parameters").isNull())
        for (const auto& [name, value] : entry.at("parameters").object())
            out.parameters.emplace(name, settingNumber(value, where + ": " + name));
    if (!entry.at("initial_state").isNull())
        for (const auto& value : entry.at("initial_state").array()) out.initialState.push_back(settingNumber(value, where + ": initial_state"));
    return out;
}

SystemSettings load(const std::string& identifier) {
    const std::string where = "systems/" + identifier;
    const auto& file = settings::document(where);
    if (file.at("schema").string() != "dynsyslab.system-settings/v1" || file.at("system").string() != identifier)
        throw std::runtime_error("the settings file " + where + ".json is not a dynsyslab.system-settings/v1 entry for " + identifier);
    SystemSettings out;
    out.defaultPreset = file.at("default_preset").string();
    out.defaults = valuesOf(file, where);
    if (file.at("presets").isNull()) return out;
    for (const auto& entry : file.at("presets").array()) {
        PresetDescriptor preset;
        preset.key = entry.at("key").string();
        preset.description = entry.at("description").string();
        const auto& driver = entry.at("driver");
        if (!driver.isNull())
            preset.driver = {driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number()};
        preset.reference = entry.at("reference").string();
        if (!entry.at("processing").isNull()) preset.processingJson = json::dump(entry.at("processing"));
        out.presetValues[preset.key] = valuesOf(entry, where + ": preset " + preset.key);
        out.presets.push_back(std::move(preset));
    }
    return out;
}

double settled(const SettingNumber& value, const std::map<std::string, double>& parameters, const std::string& where) {
    if (const auto* number = std::get_if<double>(&value)) return *number;
    const auto& text = std::get<std::string>(value);
    try {
        const double none = 0.0;
        const double result = AnalyticExpression::parse(text, {"state"}, parameters).evaluate(&none);
        if (!std::isfinite(result)) throw std::invalid_argument("the value is not finite");
        return result;
    } catch (const std::exception& error) {
        throw std::runtime_error("the setting " + where + " = \"" + text + "\": " + error.what());
    }
}

const std::map<std::string, std::map<std::string, SettingNumber>>& bubbleMedia() {
    static const auto all = [] {
        std::map<std::string, std::map<std::string, SettingNumber>> out;
        for (const auto& [medium, entry] : settings::value("bubble-media", "media").object())
            for (const auto& [name, value] : entry.object()) out[medium].emplace(name, settingNumber(value, "bubble-media: " + medium));
        return out;
    }();
    return all;
}

const SystemValues* presetOf(const SystemSettings& settings, const std::string& preset) {
    const auto found = settings.presetValues.find(preset);
    return found == settings.presetValues.end() ? nullptr : &found->second;
}
}  // namespace

const SystemSettings& systemSettings(const std::string& identifier) {
    static std::mutex mutex;
    static std::map<std::string, std::unique_ptr<const SystemSettings>> all;
    std::lock_guard<std::mutex> lock(mutex);
    auto& slot = all[identifier];
    if (!slot) slot = std::make_unique<const SystemSettings>(load(identifier));
    return *slot;
}

double defaultParameter(const SystemConfiguration& configuration, const std::string& name) {
    const auto& own = systemSettings(configuration.identifier);
    const std::string where = configuration.identifier + ": " + name;
    if (const auto* preset = presetOf(own, configuration.preset))
        if (const auto found = preset->parameters.find(name); found != preset->parameters.end())
            return settled(found->second, configuration.parameters, where);
    if (name == "rho_kg_m3" || name == "mu_pa_s" || name == "sigma_n_m" || name == "vapor_pressure_pa" || name == "kappa")
        if (const auto medium = bubbleMedia().find(configuration.preset); medium != bubbleMedia().end())
            if (const auto found = medium->second.find(name); found != medium->second.end())
                return settled(found->second, configuration.parameters, where);
    const auto found = own.defaults.parameters.find(name);
    if (found == own.defaults.parameters.end())
        throw std::runtime_error("the settings file systems/" + configuration.identifier + ".json gives no default for " + name);
    return settled(found->second, configuration.parameters, where);
}

std::vector<double> defaultInitialState(const SystemConfiguration& configuration) {
    const auto& own = systemSettings(configuration.identifier);
    const auto* preset = presetOf(own, configuration.preset);
    std::vector<double> out;
    for (const auto& value : preset && !preset->initialState.empty() ? preset->initialState : own.defaults.initialState)
        out.push_back(settled(value, configuration.parameters, configuration.identifier + ": initial_state"));
    return out;
}

std::string settledPreset(const SystemConfiguration& configuration) {
    const auto& own = systemSettings(configuration.identifier);
    const std::string preset = configuration.preset.empty() ? own.defaultPreset : configuration.preset;
    if (!preset.empty() && !presetOf(own, preset))
        throw std::invalid_argument("Unknown preset of " + configuration.identifier + ": " + preset);
    return preset;
}

}  // namespace dynsyslab::core
