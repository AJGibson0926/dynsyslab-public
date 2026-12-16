#include "dynsyslab_compute/SolverPanel.hpp"
#include "EstimatorPage.hpp"

#include "ControllerSettingsDialog.hpp"
#include "KoopmanSettingsPane.hpp"
#include "SettingsMerge.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/WaveformPreview.hpp"
#include "dynsyslab_viewer/Json.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <variant>
#include <vector>

namespace dsl::compute {
namespace {
int choice(HWND combo) {
    return static_cast<int>(SendMessageW(combo, CB_GETCURSEL, 0, 0));
}

void selectComboText(HWND combo, const char* text) {
    SendMessageA(combo, CB_SELECTSTRING, static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(text));
}

std::string arrayLiteral(std::string value, const char* fallback = "[]") {
    const auto begin = value.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return fallback;
    if (value[begin] != '[') value = '[' + value + ']';
    const auto parsed = dsl::json::parse(value);
    if (!std::holds_alternative<dsl::json::Value::Array>(parsed.storage()))
        throw std::invalid_argument("Expected a comma-separated list of values.");
    return dsl::json::dump(parsed);
}

std::string scalarOrArray(std::string value, const char* fallback) {
    const auto begin = value.find_first_not_of(" \t\r\n");
    if (begin == std::string::npos) return fallback;
    try { return dsl::json::dump(dsl::json::parse(value)); }
    catch (...) { return arrayLiteral(value, fallback); }
}

std::vector<double> numbers(std::string value, double fallback) {
    const auto parsed = dsl::json::parse(arrayLiteral(std::move(value)));
    std::vector<double> result;
    for (const auto& item : parsed.array()) result.push_back(item.number());
    if (result.empty()) result.push_back(fallback);
    return result;
}

std::string compact(const std::vector<double>& values) {
    std::ostringstream result;
    for (std::size_t index = 0; index < values.size(); ++index) {
        if (index) result << ", ";
        result << values[index];
    }
    return result.str();
}

std::string display(const dsl::json::Value& value, const char* fallback) {
    if (value.isNull()) return fallback;
    std::string encoded = dsl::json::dump(value);
    if (encoded.size() >= 2 && encoded.front() == '[' && encoded.back() == ']')
        encoded = encoded.substr(1, encoded.size() - 2);
    return encoded;
}

double numeric(HWND window, double fallback) {
    try { return std::stod(utf8Text(window)); }
    catch (...) { return fallback; }
}

}  // namespace

std::string SolverPanel::controllerKind() const { return selectedText(controller_); }

void SolverPanel::addKrom(std::size_t index, bool control) {
    if (index >= registry_->kroms.size()) return;
    if (std::find(visibleKroms_.begin(), visibleKroms_.end(), index) == visibleKroms_.end()) {
        visibleKroms_.push_back(index);
        if (kromsListed_) SendMessageW(krom_, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(dsl::wide(registry_->kroms[index].label).c_str()));
    }
    if (!control) return;
    if (!isKoopman(selectedText(controller_))) {
        selectComboText(controller_, "klqr");
        changeControllerKind();   // lists the system's K-ROMs again, this one among them
    } else {   // what named parts of the K-ROM used before
        SetWindowTextW(controllerSettings_, dsl::wide(mergeSettingsObject(controlSettings(),
            {{"selected_modes", "null"}, {"control_map_archive", "null"}, {"control_map_prefix", "null"}})).c_str());
        loadKoopmanSettings(koopmanSettings_, utf8Text(controllerSettings_));
        selectComboText(representation_, "exact");
    }
    listKroms();
    const auto at = std::find(visibleKroms_.begin(), visibleKroms_.end(), index);
    SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(at - visibleKroms_.begin() + 1), 0);
    kromDefaultsWanted_ = true;
    controlTab_ = ControlTab::controller;
    showPage(EditorPage::control);
}

void SolverPanel::useInEstimation(std::size_t index) {
    if (index >= registry_->kroms.size()) return;
    addKrom(index, false);
    estimator_->setSystem(systemConfiguration());
    estimator_->useKrom(registry_->kroms[index].source);
    showPage(EditorPage::estimator);
}

void SolverPanel::useInputMap(std::size_t index, const std::string& map) {
    if (index >= registry_->kroms.size() || !isKoopman(selectedText(controller_))) return;
    addKrom(index, false);
    SetWindowTextW(controllerSettings_, dsl::wide(mergeSettingsObject(controlSettings(),
        {{"control_map_archive", "null"}, {"control_map_prefix", "null"}})).c_str());   // a map of the K-ROM before
    loadKoopmanSettings(koopmanSettings_, utf8Text(controllerSettings_));
    selectComboText(representation_, map.c_str());
    listKroms();
    const auto at = std::find(visibleKroms_.begin(), visibleKroms_.end(), index);
    SendMessageW(krom_, CB_SETCURSEL, static_cast<WPARAM>(at - visibleKroms_.begin() + 1), 0);
    kromDefaultsWanted_ = false;
    showControlTab(controlTab_);
}

void SolverPanel::updateWaveformControls() {
    try {
        const auto settings = dsl::json::parse(jsonObject(utf8Text(controllerSettings_)));
        const bool model = !settings.at("model_amplitudes").isNull()
            || !settings.at("model_amplitude").isNull()
            || !settings.at("frequencies").isNull();
        SendMessageW(waveformCoordinates_, CB_SETCURSEL, model ? 1 : 0, 0);
        const auto& frequencies = settings.at(model ? "frequencies" : "frequencies_hz");
        const auto& amplitudes = settings.at(model ? "model_amplitudes" : "amplitudes");
        SetWindowTextW(waveformFrequencies_, dsl::wide(display(frequencies, "1")).c_str());
        SetWindowTextW(waveformAmplitudes_, dsl::wide(display(amplitudes, "1")).c_str());
        SetWindowTextW(waveformPhases_, dsl::wide(display(settings.at("phases_rad"), "0")).c_str());
        SetWindowTextW(waveformOffset_, dsl::wide(display(
            settings.at(model ? "model_offset" : "offset"), "0")).c_str());
    } catch (...) {
        SetWindowTextW(waveformFrequencies_, L"1");
        SetWindowTextW(waveformAmplitudes_, L"1");
        SetWindowTextW(waveformPhases_, L"0");
        SetWindowTextW(waveformOffset_, L"0");
    }
    setWaveformPreview(waveformPreview_, utf8Text(controllerSettings_),
        numeric(start_, 0.0), numeric(stop_, 10.0));
}

void SolverPanel::updateWaveformSettings() {
    const bool model = choice(waveformCoordinates_) == 1;
    std::vector<std::pair<std::string, std::string>> values{
        {model ? "frequencies" : "frequencies_hz",
            arrayLiteral(utf8Text(waveformFrequencies_))},
        {model ? "model_amplitudes" : "amplitudes",
            arrayLiteral(utf8Text(waveformAmplitudes_))},
        {"phases_rad", arrayLiteral(utf8Text(waveformPhases_))},
        {model ? "model_offset" : "offset",
            jsonObject(utf8Text(waveformOffset_), "0")},
        {model ? "frequencies_hz" : "frequencies", "null"},
        {model ? "amplitudes" : "model_amplitudes", "null"},
        {model ? "offset" : "model_offset", "null"},
        {"frequency", "null"}, {"frequency_hz", "null"},
        {"amplitude", "null"}, {"model_amplitude", "null"}};
    try {
        const std::string settings = mergeSettingsObject(
            jsonObject(utf8Text(controllerSettings_)), values);
        SetWindowTextW(controllerSettings_, dsl::wide(settings).c_str());
        setWaveformPreview(waveformPreview_, settings,
            numeric(start_, 0.0), numeric(stop_, 10.0));
    } catch (const std::exception& error) {
        setWaveformPreview(waveformPreview_,
            "{\"frequencies\":[],\"model_amplitudes\":[]}", 0.0, 1.0);
        MessageBoxW(parent_, dsl::wide(error.what()).c_str(),
            L"Invalid waveform", MB_OK | MB_ICONWARNING);
    }
}

void SolverPanel::adjustWaveformComponents(bool add) {
    try {
        auto frequencies = numbers(utf8Text(waveformFrequencies_), 1.0);
        auto amplitudes = numbers(utf8Text(waveformAmplitudes_), 1.0);
        auto phases = numbers(utf8Text(waveformPhases_), 0.0);
        const std::size_t count = std::max({frequencies.size(), amplitudes.size(), phases.size()});
        frequencies.resize(count, frequencies.back()); amplitudes.resize(count, 0.0);
        phases.resize(count, 0.0);
        if (add) {
            frequencies.push_back(frequencies.back() + 1.0);
            amplitudes.push_back(0.0); phases.push_back(0.0);
        } else if (count > 1) {
            frequencies.pop_back(); amplitudes.pop_back(); phases.pop_back();
        }
        SetWindowTextW(waveformFrequencies_, dsl::wide(compact(frequencies)).c_str());
        SetWindowTextW(waveformAmplitudes_, dsl::wide(compact(amplitudes)).c_str());
        SetWindowTextW(waveformPhases_, dsl::wide(compact(phases)).c_str());
        updateWaveformSettings();
    } catch (const std::exception& error) {
        MessageBoxW(parent_, dsl::wide(error.what()).c_str(),
            L"Invalid waveform components", MB_OK | MB_ICONWARNING);
    }
}

void SolverPanel::editControllerSettings() {
    const auto result = showControllerSettingsDialog(parent_, selectedText(controller_),
        utf8Text(controllerSettings_), *fonts_);
    if (result) {
        SetWindowTextW(controllerSettings_, dsl::wide(*result).c_str());
        if (selectedText(controller_) == "waveform") updateWaveformControls();
    }
}

std::string SolverPanel::controlSettings() const {
    const std::string type = selectedText(controller_);
    std::string settings = jsonObject(utf8Text(controllerSettings_));
    if (type == "waveform" || type == "random_pulse" || type == "none") return settings;
    const bool riccati = type == "lqr" || type == "sdre" || type == "mpc"
        || (isKoopman(type) && type != "kpid");
    std::vector<std::pair<std::string, std::string>> values;
    if (riccati) {
        values.push_back({"Q", scalarOrArray(utf8Text(q_), "1.0")});
        values.push_back({"R", scalarOrArray(utf8Text(r_), "1.0")});
    }
    if (type == "lqr") {
        if (!utf8Text(lqrA_).empty()) values.push_back({"A", arrayLiteral(utf8Text(lqrA_))});
        if (!utf8Text(lqrB_).empty()) values.push_back({"B", arrayLiteral(utf8Text(lqrB_))});
        if (utf8Text(lqrA_).empty() && dsl::json::parse(settings).at("linearization_state").isNull())   // at the point to hold
            values.push_back({"linearization_state", dsl::json::dump(dsl::json::parse(targetSettings()).at("state"))});
    }
    const bool koopman = isKoopman(type);
    if (koopman) {
        const int model = choice(krom_);
        const std::string source = model > 0
            && static_cast<std::size_t>(model - 1) < visibleKroms_.size()
            ? registry_->kroms[visibleKroms_[static_cast<std::size_t>(model - 1)]].source : "";
        values.insert(values.begin(), {"krom", "\"" + jsonEscape(source) + "\""});
        values.push_back({"control_representation",
            "\"" + jsonEscape(selectedText(representation_)) + "\""});
    }
    if (type == "mpc" || type == "kmpc") values.push_back({"horizon", jsonObject(utf8Text(horizon_), "20")});
    auto limit = scalarOrArray(utf8Text(controlLimit_), "null");
    if (limit != "null" || !dsl::json::parse(settings).at("control_limit").isNull()) values.push_back({"control_limit", std::move(limit)});
    auto opening = capRampSettings();
    if (opening != "null" || !dsl::json::parse(settings).at("control_limit_ramp").isNull()) values.push_back({"control_limit_ramp", std::move(opening)});
    settings = mergeSettingsObject(settings, values);
    return koopman ? mergedKoopmanSettings(koopmanSettings_, settings) : settings;
}

}  // namespace dsl::compute
