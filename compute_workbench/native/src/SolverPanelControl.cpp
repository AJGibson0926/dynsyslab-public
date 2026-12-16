// The Solver's Control page: the tabs Controller, Target and Stability, the law's settings as inline text (InlineSettings.hpp) with
// the starting values (core/ControlDefaults.hpp), and beside them the eigenvalues and the properties of a Koopman law's K-ROM.
#include "dynsyslab_compute/SolverPanel.hpp"

#include "InputMapPane.hpp"
#include "KoopmanSettingsPane.hpp"
#include "TargetEditor.hpp"
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

#include <dynsyslab/core/ControlDefaults.hpp>
#include <dynsyslab/core/KoopmanArchive.hpp>
#include <dynsyslab/core/KoopmanInspection.hpp>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <utility>

namespace dsl::compute {
namespace {
using J = dsl::json::Value;

bool shown(HWND window) { return (GetWindowLongPtrW(window, GWL_STYLE) & WS_VISIBLE) != 0; }
void visible(HWND window, bool show) {
    if (shown(window) != show) ShowWindow(window, show ? SW_SHOW : SW_HIDE);
}
void choose(HWND combo, const std::string& text) {
    const auto at = SendMessageW(combo, CB_FINDSTRINGEXACT, static_cast<WPARAM>(-1), reinterpret_cast<LPARAM>(dsl::wide(text).c_str()));
    if (at != CB_ERR) SendMessageW(combo, CB_SETCURSEL, static_cast<WPARAM>(at), 0);
}
// A number, or a list without its brackets; empty when absent.
void enter(HWND field, const J& value) {
    const auto one = [](const J& v) {   // a number in its shortest form: 0.05, not its 17 digits
        if (!std::holds_alternative<double>(v.storage())) return dsl::json::dump(v);
        char out[40];
        const auto end = std::to_chars(out, out + sizeof out, v.number()).ptr;
        return std::string(out, end);
    };
    std::string text;
    if (std::holds_alternative<J::Array>(value.storage())) for (const auto& v : value.array()) text += (text.empty() ? "" : ", ") + one(v);
    else if (!value.isNull()) text = one(value);
    SetWindowTextW(field, dsl::wide(text).c_str());
}
std::wstring number(double value) {
    char out[40];
    std::snprintf(out, sizeof out, "%.5g", value);
    const std::string text = out;
    const auto e = text.find('e');
    return dsl::wide(e == std::string::npos ? text : text.substr(0, e) + " \\times 10^{" + std::to_string(std::stoi(text.substr(e + 1))) + "}");
}
InlineSetting fact(std::wstring label, std::wstring value, bool math = false) {
    InlineSetting out;
    out.label = std::move(label); out.value = std::move(value); out.math = math;
    return out;
}
InlineSetting symbol(const wchar_t* label, HWND source, const wchar_t* blank = L"") {
    InlineSetting out;
    out.label = label; out.math = true; out.source = source; out.blank = blank;
    return out;
}
InlineSetting word(const wchar_t* label, HWND source, const wchar_t* blank = L"") {
    auto out = symbol(label, source, blank);
    out.math = false;
    return out;
}
}  // namespace

// What the Controller tab shows of the chosen K-ROM, and the settings that suit it; read on another thread.
struct KromFacts {
    std::string source, error;
    std::vector<InlineSettingGroup> groups;
    std::map<std::string, J> defaults;   // by law
};

namespace {
std::shared_ptr<KromFacts> readKrom(const std::string& source) {
    auto out = std::make_shared<KromFacts>();
    out->source = source;
    try {
        const auto model = dynsyslab::core::loadKoopmanModel(std::filesystem::u8path(source));
        const auto info = dynsyslab::core::inspectKoopmanModel(model);
        InlineSettingGroup general{L"Model", {}};
        general.items.push_back(fact(L"System", dsl::wide(model.hasPhysicalSystem() ? model.systemConfiguration().identifier : std::string("none attached"))));
        general.items.push_back(fact(L"Eigenfunctions", std::to_wstring(model.eigenfunctionCount())));
        general.items.push_back(fact(L"Real lifted states", std::to_wstring(model.realLiftedDimension())));
        general.items.push_back(fact(L"Represented by", dsl::wide(info.at("representation").string())));
        std::string names;
        for (const auto& name : model.coordinates().names) names += (names.empty() ? "" : ", ") + name;
        if (names.size() > 90) names = names.substr(0, 87) + "...";
        general.items.push_back(fact(L"Coordinates", dsl::wide(names)));
        if (const double step = model.spectrum().sampleInterval(); step > 0) general.items.push_back(fact(L"\\Delta t", number(step), true));
        out->groups.push_back(std::move(general));

        InlineSettingGroup values{L"Eigenvalues", {}};
        const auto& spectrum = model.spectrum();
        for (std::size_t j = 0; j < spectrum.size() && j < 24; ++j) {
            const auto rate = spectrum.continuousRate(j);
            const auto z = rate.value_or(spectrum.values()[j]);
            auto text = number(z.real());
            if (std::abs(z.imag()) > 1e-12) text += (z.imag() < 0 ? L" - " : L" + ") + number(std::abs(z.imag())) + L"\\,i";
            if (const auto& residual = spectrum.residual(j)) text += L"\\;\\;(\\mathrm{residual}\\;" + number(residual->value) + L")";
            values.items.push_back(fact((rate ? L"\\lambda_{" : L"\\mu_{") + std::to_wstring(spectrum.modeId(j)) + L"}", text, true));
        }
        if (spectrum.size() > 24) values.items.push_back(fact(L"More", std::to_wstring(spectrum.size() - 24) + L" in the plot"));
        out->groups.push_back(std::move(values));

        InlineSettingGroup control{L"For control", {}};
        std::string maps, readouts;
        for (const auto& map : info.at("input_maps").array()) maps += (maps.empty() ? "" : ", ") + map.at("name").string();
        for (const auto& item : model.reconstructions()) readouts += (readouts.empty() ? "" : ", ") + item.first;
        control.items.push_back(fact(L"Stored input maps", maps.empty() ? L"none (exact from the equations)" : dsl::wide(maps)));
        control.items.push_back(fact(L"Readouts", readouts.empty() ? L"none" : dsl::wide(readouts)));
        out->groups.push_back(std::move(control));
        if (model.hasPhysicalSystem())
            for (const char* law : {"klqr", "kpid", "kmpc"}) out->defaults[law] = dynsyslab::core::controlDefaults(law, model.systemConfiguration(), &model);
    } catch (const std::exception& error) {
        out->error = error.what();
    }
    return out;
}
}  // namespace

bool SolverPanel::isKoopman(const std::string& law) { return law == "klqr" || law == "kpid" || law == "kmpc"; }
bool SolverPanel::isTargeted(const std::string& law) { return law == "pid" || law == "lqr" || law == "sdre" || law == "mpc" || isKoopman(law); }

bool SolverPanel::createControlTabs(const dsl::theme::Fonts& fonts) {
    controllerTab_ = makeButton(parent_, kSolverControllerTabId, L"Controller", fonts.caption);
    targetTab_ = makeButton(parent_, kSolverTargetTabId, L"Target", fonts.caption);
    stabilityTab_ = makeButton(parent_, kSolverStabilityTabId, L"Stability", fonts.caption);
    inputMapTab_ = makeButton(parent_, kSolverInputMapTabId, L"Input map", fonts.caption);
    controlStrip_ = makeInlineSettings(parent_, fonts);
    kromStrip_ = makeInlineSettings(parent_, fonts);
    kromPanel_.setStill();
    if (!controlStrip_ || !kromStrip_ || !loopPanel_.create(parent_, fonts) || !kromPanel_.create(parent_, fonts)
        || !inputMap_->create(parent_, fonts)) return false;
    setTitlesBeside(kromStrip_);
    capRamp_ = makeInlineValue(parent_, kSolverCapRampId, L"", fonts.mono);
    capFrom_ = makeInlineValue(parent_, 0, L"0", fonts.mono);
    capShape_ = makeCombo(parent_, 0, fonts.body);
    setComboItems(capShape_, {"smooth", "cosine", "linear"});
    for (const HWND item : {capRamp_, capFrom_, capShape_}) ShowWindow(item, SW_HIDE);
    for (const HWND item : {controllerTab_, targetTab_, stabilityTab_, inputMapTab_, controlStrip_, kromStrip_, loopPanel_.handle(), kromPanel_.handle(),
             inputMap_->handle()}) add(item);
    return true;
}

std::string SolverPanel::selectedKrom() const {
    const auto at = SendMessageW(krom_, CB_GETCURSEL, 0, 0);
    return at > 0 && std::size_t(at - 1) < visibleKroms_.size() ? registry_->kroms[visibleKroms_[std::size_t(at - 1)]].source : std::string{};
}

void SolverPanel::applyControlDefaults(const J& defaults, bool withTarget) {
    const auto& settings = defaults.at("settings");
    SetWindowTextW(controllerSettings_, dsl::wide(dsl::json::dump(settings.isNull() ? J(J::Object{}) : settings)).c_str());
    loadKoopmanSettings(koopmanSettings_, dsl::json::dump(settings));
    if (!settings.at("Q").isNull()) enter(q_, settings.at("Q"));
    if (!settings.at("R").isNull()) enter(r_, settings.at("R"));
    if (!settings.at("horizon").isNull()) enter(horizon_, settings.at("horizon"));
    enter(controlLimit_, settings.at("control_limit"));
    loadCapRamp(settings.at("control_limit_ramp"));
    if (const auto map = settings.at("control_representation").string(); !map.empty()) choose(representation_, map);
    const auto& solver = defaults.at("solver");
    choose(controlEvaluation_, solver.at("control_evaluation").string() == "sampled" ? "sampled" : "continuous RHS");
    enter(controlSampleTime_, solver.at("control_sample_time"));
    if (withTarget && !defaults.at("target").isNull()) target_->load(defaults.at("target"));
}

// How the cap opens (control_limit_ramp); nothing: at its full value from the start.
void SolverPanel::loadCapRamp(const J& ramp) {
    const bool on = std::holds_alternative<J::Object>(ramp.storage()) && ramp.at("enabled").boolean(true);
    capLoaded_ = on ? ramp : J{};
    enter(capRamp_, on ? ramp.at("duration") : J{});
    enter(capFrom_, on && !ramp.at("from").isNull() ? ramp.at("from") : J(0.0));
    choose(capShape_, on ? ramp.at("shape").string("smooth") : "smooth");
}
std::string SolverPanel::capRampSettings() const {
    if (GetWindowTextLengthW(capRamp_) == 0 || GetWindowTextLengthW(controlLimit_) == 0) return "null";
    auto out = std::holds_alternative<J::Object>(capLoaded_.storage()) ? capLoaded_.object() : J::Object{};
    const auto read = [](HWND field, const char* name) {
        const auto value = dsl::json::parse("[" + utf8Text(field) + "]").array();
        if (value.size() != 1 || !std::isfinite(value.front().number(NAN))) throw std::invalid_argument(std::string("Controller: ") + name + " is not a number");
        return value.front().number();
    };
    if (const double time = read(capRamp_, "the time over which the cap opens"); time > 0) out["duration"] = time;
    else return "null";
    out["from"] = read(capFrom_, "the fraction of the cap at the start");
    out["shape"] = selectedText(capShape_);
    return dsl::json::dump(J(std::move(out)));
}

void SolverPanel::changeControllerKind() {
    const std::string kind = selectedText(controller_);
    if (kind == "none") page_ = EditorPage::system;
    else updateSystemChoices();
    if (!isTargeted(kind) || (controlTab_ == ControlTab::inputMap && !isKoopman(kind))) controlTab_ = ControlTab::controller;
    SetWindowTextW(controllerSettings_, L"{}");
    loadKoopmanSettings(koopmanSettings_, "{}");
    if (kind != "none") try {
        // A target chosen for the law before stays.
        applyControlDefaults(dynsyslab::core::controlDefaults(kind, systemConfiguration()), !isTargeted(previousLaw_));
    } catch (const std::exception&) {}   // a system without a known rest state: the form's plain values stay
    previousLaw_ = kind;
    kromDefaultsWanted_ = isKoopman(kind);
    if (kind == "waveform") {
        SetWindowTextW(waveformFrequencies_, L"1");
        SetWindowTextW(waveformAmplitudes_, L"1");
        SetWindowTextW(waveformPhases_, L"0");
        SetWindowTextW(waveformOffset_, L"0");
        SendMessageW(waveformCoordinates_, CB_SETCURSEL, 0, 0);
        updateWaveformSettings();
    }
    updatePanelPageVisibility();
    refreshControlPage();
}

void SolverPanel::refreshControlPage() {
    if (layoutWidth_ > 0) layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
    RECT upper{layoutX_, layoutY_, layoutX_ + layoutWidth_, layoutY_ + layoutHeight_};
    RedrawWindow(parent_, &upper, nullptr, RDW_INVALIDATE | RDW_ALLCHILDREN);
}

void SolverPanel::showControlTab(ControlTab tab) {
    controlTab_ = tab;
    updateControllerControls();
    refreshControlPage();
}

bool SolverPanel::controlCommand(int id, int notification) {
    if (notification == BN_CLICKED && id == kSolverControllerTabId) showControlTab(ControlTab::controller);
    else if (notification == BN_CLICKED && id == kSolverTargetTabId) showControlTab(ControlTab::target);
    else if (notification == BN_CLICKED && id == kSolverStabilityTabId) showControlTab(ControlTab::stability);
    else if (notification == BN_CLICKED && id == kSolverInputMapTabId) showControlTab(ControlTab::inputMap);
    else if (id == kSolverKromId && notification == CBN_SELCHANGE) {
        kromDefaultsWanted_ = true;
        updateControllerControls();
        refreshControlPage();
    } else if (id == kSolverCapRampId && notification == EN_CHANGE) updateControllerControls();
    else return target_->command(id, notification);
    return true;
}

// Reads the chosen K-ROM on another thread, then (pollKrom) shows it and takes the settings that suit it.
void SolverPanel::updateKrom() {
    const auto source = selectedKrom();
    if (source.empty()) {
        kromFacts_.reset();
        setInlineSettings(kromStrip_, {{L"", {fact(L"K-ROM", L"choose one, or extract one in the Koopman spectrum tab")}}});
        return;
    }
    if (!kromFacts_ || kromFacts_->source != source) {
        setInlineSettings(kromStrip_, {{L"", {fact(L"K-ROM", L"reading…")}}});
        if (!kromTask_.valid()) kromTask_ = std::async(std::launch::async, [source] { return readKrom(source); });
    } else {
        if (!kromFacts_->error.empty()) setInlineSettings(kromStrip_, {{L"", {fact(L"This K-ROM cannot be read", dsl::wide(kromFacts_->error))}}});
        else setInlineSettings(kromStrip_, kromFacts_->groups);
        const auto defaults = kromFacts_->defaults.find(selectedText(controller_));
        if (std::exchange(kromDefaultsWanted_, false) && defaults != kromFacts_->defaults.end()) applyControlDefaults(defaults->second, false);
    }
    if (controlTab_ == ControlTab::controller) kromPanel_.show(source, [source] { return std::filesystem::u8path(source); });
}

void SolverPanel::pollKrom() {
    using namespace std::chrono_literals;
    if (!kromTask_.valid() || kromTask_.wait_for(0ms) != std::future_status::ready) return;
    kromFacts_ = kromTask_.get();
    updateControllerControls();   // another K-ROM may have been chosen meanwhile: then that one is read
}

void SolverPanel::updateControllerControls() {
    const auto law = hasControl() ? selectedText(controller_) : std::string("none");
    target_->setLaw(isTargeted(law), isKoopman(law), law == "lqr");
    for (const HWND window : {controllerEmpty_, waveformPreview_.handle(), waveformAdd_, waveformRemove_, controllerSettingsButton_, koopmanSettings_,
             labels_[10], krom_, controllerTab_, targetTab_, stabilityTab_, inputMapTab_, controlStrip_, kromStrip_,
             loopPanel_.handle(), kromPanel_.handle(), inputMap_->handle()}) visible(window, false);
    if (!targetShown()) target_->show(false);
    if (!editorVisible_ || libraryOpen_ || page_ != EditorPage::control || !hasControl()) return;
    const std::string type = selectedText(controller_);
    const bool waveform = type == "waveform", koopman = isKoopman(type), targeted = isTargeted(type);
    if (koopman) { listKroms(); setKoopmanLaw(koopmanSettings_, type); updateKrom(); }
    visible(controllerTab_, true); visible(targetTab_, targeted); visible(stabilityTab_, targeted); visible(inputMapTab_, koopman);

    if (controlTab_ == ControlTab::target) {
        target_->show(true);
    } else if (controlTab_ == ControlTab::stability) {
        visible(loopPanel_.handle(), true);
        updateStability();
    } else if (controlTab_ == ControlTab::inputMap) {
        visible(inputMap_->handle(), true);
        inputMap_->show(selectedKrom());
    } else {
        InlineSettingGroup group{L"", {word(L"Law", controller_)}};
        auto& items = group.items;
        if (koopman) items.push_back(word(L"K-ROM", krom_));
        if (type == "lqr") for (const auto& [label, field] : {std::pair{L"A", lqrA_}, {L"B", lqrB_}}) items.push_back(symbol(label, field, L"linearized"));
        if (type == "lqr" || type == "sdre" || type == "mpc" || (koopman && type != "kpid")) { items.push_back(symbol(L"Q", q_)); items.push_back(symbol(L"R", r_)); }
        if (koopman) items.push_back(symbol(L"B_{\\psi}", representation_));
        if (type == "mpc" || type == "kmpc") items.push_back(symbol(L"N", horizon_));
        if (targeted) items.push_back(symbol(L"u_{\\max}", controlLimit_, L"none"));
        if (targeted && GetWindowTextLengthW(controlLimit_) > 0) {   // a cap can open gradually
            items.push_back(word(L"Cap opens over a time", capRamp_, L"at once"));
            if (GetWindowTextLengthW(capRamp_) > 0) {
                items.push_back(word(L"from the fraction", capFrom_));
                items.push_back(word(L"Shape", capShape_));
            }
        }
        if (waveform) {
            items.push_back(word(L"Units", waveformCoordinates_));
            items.push_back(symbol(L"f", waveformFrequencies_));
            items.push_back(symbol(L"A", waveformAmplitudes_));
            items.push_back(symbol(L"\\varphi", waveformPhases_));
            items.push_back(symbol(L"u_{0}", waveformOffset_));
        } else if (type != "random_pulse") {
            items.push_back(word(L"Evaluated", controlEvaluation_));
            if (selectedText(controlEvaluation_) == "sampled") items.push_back(symbol(L"\\Delta t_{u}", controlSampleTime_, L"automatic"));
        }
        setInlineSettings(controlStrip_, {std::move(group)});
        visible(controlStrip_, true);
        visible(koopmanSettings_, koopman);
        visible(kromStrip_, koopman);
        visible(kromPanel_.handle(), koopman && !selectedKrom().empty());
        visible(controllerSettingsButton_, !koopman && type != "lqr");
        for (const HWND window : {waveformPreview_.handle(), waveformAdd_, waveformRemove_}) visible(window, waveform);
        if (waveform) updateWaveformControls();
    }
    if (layoutWidth_ > 0) layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
}

void SolverPanel::layoutControllerArea(int x, int y, int width, int height) {
    const auto px = [&](int v) { return scalePixels(parent_, v); };
    const int gap = px(10), row = px(27), bottom = y + height;
    const int side = px(dsl::kSideTabWidth);
    int tab = y;
    for (const HWND window : {controllerTab_, targetTab_, stabilityTab_, inputMapTab_}) {
        if (!shown(window)) continue;
        MoveWindow(window, x, tab, side, px(92), TRUE);
        tab += px(95);
    }
    MoveWindow(controllerSeparator_, x + side - 1, y, 1, height, TRUE);
    x += side + gap; width = std::max(1, width - side - gap);
    int top = y;
    const auto strip = [&](HWND window, int wide, bool fill) {
        const int tall = fill ? bottom - top : std::min(inlineSettingsHeight(window, wide), bottom - top);
        MoveWindow(window, x, top, wide, std::max(1, tall), TRUE);
        return std::max(1, tall);
    };
    if (controlTab_ == ControlTab::target) {
        target_->layout(x, top, width, std::max(1, bottom - top));
    } else if (controlTab_ == ControlTab::stability) {
        MoveWindow(loopPanel_.handle(), x, top, width, std::max(1, bottom - top), TRUE);
    } else if (controlTab_ == ControlTab::inputMap) {
        MoveWindow(inputMap_->handle(), x, top, width, std::max(1, bottom - top), TRUE);
    } else if (shown(koopmanSettings_)) {
        // The eigenvalues in the middle of the page; below them the law, and its K-ROM's properties beside it when that is shorter.
        const bool plot = shown(kromPanel_.handle());
        const int space = px(8), half = (width - 2 * gap) / 2;
        const auto law = [&](int wide) { return inlineSettingsHeight(controlStrip_, wide) + space + koopmanSettingsHeight(koopmanSettings_, wide); };
        const int stacked = law(width) + space + inlineSettingsHeight(kromStrip_, width), beside = std::max(law(half), inlineSettingsHeight(kromStrip_, half));
        const bool columns = beside < stacked;
        const int settings = std::min(columns ? beside : stacked, plot ? height * 3 / 5 : height), plotH = std::max(1, height - settings - gap);
        if (plot) {
            const int wide = std::min(width, plotH * 19 / 10);
            MoveWindow(kromPanel_.handle(), x + (width - wide) / 2, top, wide, plotH, TRUE);
            top += plotH + gap;
        }
        const int first = top, lawW = columns ? half : width;
        top += strip(controlStrip_, lawW, false) + space;
        const int tall = std::clamp(koopmanSettingsHeight(koopmanSettings_, lawW), 1, std::max(1, bottom - top));
        MoveWindow(koopmanSettings_, x, top, lawW, tall, TRUE);
        top += tall + space;
        if (columns) MoveWindow(kromStrip_, x + half + 2 * gap, first, half, std::max(1, bottom - first), TRUE);
        else strip(kromStrip_, width, true);
    } else {
        top += strip(controlStrip_, width, false) + px(8);
        int left = x;
        for (const HWND button : {waveformAdd_, waveformRemove_, controllerSettingsButton_}) {
            if (!shown(button)) continue;
            MoveWindow(button, left, top, px(92), row, TRUE);
            left += px(98);
        }
        top += row + px(8);
        MoveWindow(waveformPreview_.handle(), x, top, width, std::max(1, bottom - top), TRUE);
    }
}

}  // namespace dsl::compute
