#include "ViewerPlotSettingsCli.hpp"

#include "dynsyslab_viewer/PlotSettings.hpp"

#include <sstream>
#include <stdexcept>

void applyPlotSettingsFile(dsl::Payload& payload, const std::filesystem::path& file) {
    const auto kinds = dsl::readPlotSettings(file);
    for (std::size_t k = 0; k < payload.figures.size(); ++k)
        if (const auto found = kinds.find(dsl::plotKind(payload.figures[k])); found != kinds.end()) (void)dsl::applyPlotSettings(payload, k, found->second);
}

void applyPlotSettingsText(dsl::Payload& payload, const std::string& text) {
    std::stringstream parts(text);
    for (std::string part; std::getline(parts, part, ';');) {
        if (part.empty()) continue;
        const auto at = part.rfind('=');
        if (at == std::string::npos) throw std::invalid_argument("--set takes key=value;key=value");
        const auto key = part.substr(0, at), value = part.substr(at + 1);
        bool used = false;
        std::string why;
        for (std::size_t k = 0; k < payload.figures.size(); ++k) {
            try {
                if (dsl::setPlotSetting(payload, k, key, value)) throw std::runtime_error(key + " is chosen before the plot is built: --complex-display, --time-domain, --lattice-order or --pseudospectrum");
                used = true;
            } catch (const std::invalid_argument& error) { why = error.what(); }
        }
        if (!used) throw std::invalid_argument(why);
    }
}

dsl::json::Value plotSettingsList(const dsl::Payload& payload) {
    using J = dsl::json::Value;
    J::Array figures;
    for (std::size_t k = 0; k < payload.figures.size(); ++k) {
        J::Array settings;
        for (const auto& setting : dsl::plotSettings(payload, k)) {
            J::Array choices;
            for (const auto& choice : setting.choices) choices.emplace_back(choice.first);
            J::Object entry{{"key", setting.key}, {"section", setting.section}, {"label", setting.label}, {"value", setting.value}};
            if (!choices.empty()) entry["choices"] = J(std::move(choices));
            if (!setting.help.empty()) entry["help"] = setting.help;
            settings.emplace_back(std::move(entry));
        }
        figures.emplace_back(J::Object{{"figure", double(k)}, {"kind", dsl::plotKind(payload.figures[k])}, {"name", dsl::panelName(payload.figures[k])}, {"settings", J(std::move(settings))}});
    }
    return J(J::Object{{"figures", J(std::move(figures))}});
}
