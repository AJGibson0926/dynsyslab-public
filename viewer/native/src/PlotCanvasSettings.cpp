// A plot's right-click menu, and its display settings (PlotSettings.hpp) kept while its data are loaded again.
#include "PlotSettingsWindow.hpp"
#include "SweepPlot.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "PlotProbeOverlay.hpp"

#include <cmath>
#include <cstring>
#include "dynsyslab_viewer/PlotExport.hpp"
#include "dynsyslab_viewer/PlotSettings.hpp"

#include <algorithm>
#include <cstdio>
#include <stdexcept>

namespace dsl {
namespace {
std::string range(double low, double high) { char out[80]; std::snprintf(out, sizeof out, "%.6g, %.6g", low, high); return out; }
enum Command : UINT { copy = 1, save, resetView, settings, resetSettings, firstSetting = 100 };
}  // namespace

// The settings remembered for the payload's plots: those saved for their kind, then those changed in this window.
void PlotCanvas::restorePlotSettings() {
    if (!payload_) return;
    for (std::size_t k = 0; k < payload_->figures.size(); ++k) {
        auto& figure = payload_->figures[k];
        const auto name = plotSettingsName(figure);
        auto values = savedPlotSettings(plotKind(figure));
        if (const auto own = plotSettings_.find(name); own != plotSettings_.end()) for (const auto& [key, value] : own->second) values[key] = value;
        // What a spectrum is built from comes with its payload.
        for (const char* key : {"complex_display", "pseudospectrum", "plane", "lattice_order"}) if (payload_->eigenpairView || isKrom()) values.erase(key);
        if (!values.empty()) (void)applyPlotSettings(*payload_, k, values);
    }
}

std::vector<PlotSetting> PlotCanvas::plotSettings(std::size_t figure) const {
    if (!payload_ || figure >= payload_->figures.size()) return {};
    auto out = dsl::plotSettings(*payload_, figure);
    if (const auto limits = axisLimits_.find(figure); limits != axisLimits_.end()) for (auto& setting : out) {   // the ranges on screen
        if (setting.key == "x_range") setting.value = range(limits->second.xMin, limits->second.xMax);
        if (setting.key == "y_range") setting.value = range(limits->second.yMin, limits->second.yMax);
    }
    return out;
}

void PlotCanvas::refreshPlot(std::size_t figure, bool ranges) {
    selectFonts();
    if (ranges) showFocus(figure);
    rasterCache_.reset(); hoverProbe_.reset(); hitRegions_.clear();
    InvalidateRect(window_, nullptr, FALSE);
}

void PlotCanvas::setPlotSetting(std::size_t figure, const std::string& key, const std::string& value) {
    if (!payload_ || figure >= payload_->figures.size()) return;
    const bool ranges = key == "x_range" || key == "y_range" || key == "value_scale";
    auto& changed = payload_->figures[figure];
    if (const auto shown = axisLimits_.find(figure); (key == "x_range" || key == "y_range") && !value.empty() && shown != axisLimits_.end()) {
        // The other axis keeps the range on screen.
        if (key == "x_range") changed.focusY = std::pair{shown->second.yMin, shown->second.yMax};
        else changed.focusX = std::pair{shown->second.xMin, shown->second.xMax};
    }
    const auto count = payload_->figures.size();
    const auto name = plotSettingsName(changed);
    const bool rebuild = dsl::setPlotSetting(*payload_, figure, key, value);
    if (key == "regions") {   // other figures now: each shows what it opens with
        if (payload_->figures.size() == count) return;
        axisLimits_.clear(); cameras3D_.clear(); pinnedProbes_.clear();
        for (std::size_t k = 0; k < payload_->figures.size(); ++k) showFocus(k);
        refreshPlot(std::min(figure, payload_->figures.size() - 1), false);
        return;
    }
    if (key == "y_axes") axisLimits_.erase(figure);
    if (key == "plane" || key == "lattice_order") axisLimits_.erase(figure);
    auto& kept = plotSettings_[name];
    kept[key] = value;
    if (key == "plane") { kept.erase("x_range"); kept.erase("y_range"); }
    refreshPlot(figure, ranges);
    if (rebuild) PostMessageW(GetParent(window_), kPlotSettingsChangedMessage, 0, 0);
}

void PlotCanvas::resetPlot(std::size_t figure) {
    if (!payload_ || figure >= payload_->figures.size()) return;
    plotSettings_.erase(plotSettingsName(payload_->figures[figure]));
    resetPlotSettings(*payload_, figure);
    refreshPlot(figure, true);
    if (payload_->eigenpairView || isKrom()) PostMessageW(GetParent(window_), kPlotSettingsChangedMessage, 0, 0);
}

void PlotCanvas::savePlotForKind(std::size_t figure) {
    if (!payload_ || figure >= payload_->figures.size()) return;
    const auto kind = plotKind(payload_->figures[figure]);
    auto values = savedPlotSettings(kind);
    const auto own = plotSettings_.find(plotSettingsName(payload_->figures[figure]));
    if (own != plotSettings_.end()) for (const auto& [key, value] : own->second) values[key] = value;
    savePlotSettings(kind, std::move(values));
    restorePlotSettings();
    refreshPlot(figure, false);
}

HWND PlotCanvas::openPlotSettings(std::size_t figure) { return showPlotSettingsWindow(*this, figure, *baseFonts_); }

HMENU PlotCanvas::plotMenu(std::size_t figure, std::vector<std::pair<std::string, std::string>>& actions) const {
    const auto menu = CreatePopupMenu();
    AppendMenuW(menu, MF_STRING, Command::copy, L"Copy image");
    AppendMenuW(menu, MF_STRING, Command::save, L"Save as…");
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, MF_STRING, Command::resetView, L"Show all the data");
    bool any = false;
    for (const auto& setting : plotSettings(figure)) {
        static const char* offered[] = {"grid", "color_bar", "pseudospectrum", "notes", "legend", "value_scale", "complex_display", "color_map", "plane"};
        if (std::none_of(std::begin(offered), std::end(offered), [&](const char* key) { return setting.key == key; })) continue;
        if (!any) AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
        any = true;
        const auto entry = [&](HMENU in, const std::string& label, const std::string& value, bool checked) {
            actions.emplace_back(setting.key, value);
            AppendMenuW(in, MF_STRING | (checked ? MF_CHECKED : 0), firstSetting + UINT(actions.size()) - 1, wide(label).c_str());
        };
        if (setting.kind == PlotSettingKind::flag) entry(menu, setting.label, setting.value == "on" ? "off" : "on", setting.value == "on");
        else {
            const auto choices = CreatePopupMenu();
            for (const auto& [value, label] : setting.choices) entry(choices, label, value, value == setting.value);
            AppendMenuW(menu, MF_POPUP, reinterpret_cast<UINT_PTR>(choices), wide(setting.label).c_str());
        }
    }
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    const bool changed = payload_ && figure < payload_->figures.size() && !payload_->figures[figure].settingsBefore.empty();
    AppendMenuW(menu, MF_STRING | (changed ? 0 : MF_GRAYED), Command::resetSettings, L"Undo display changes");
    AppendMenuW(menu, MF_STRING, Command::settings, L"Plot settings…");
    return menu;
}

std::optional<std::size_t> PlotCanvas::figureAt(POINT point) const {
    if (!payload_ || payload_->figures.empty()) return std::nullopt;
    if (sweepMode()) return std::size_t(std::max(0, page_)) < payload_->figures.size() ? std::size_t(std::max(0, page_)) : 0;
    for (const auto& hit : hitRegions_) if (hit.figureIndex < payload_->figures.size() && PtInRect(&hit.card, point)) return hit.figureIndex;
    return std::nullopt;
}

void PlotCanvas::showPlotMenu(POINT point) {
    const auto figure = figureAt(point);
    if (!figure) return;
    std::vector<std::pair<std::string, std::string>> actions;
    const auto menu = plotMenu(*figure, actions);
    POINT screen = point;
    ClientToScreen(window_, &screen);
    const auto chosen = UINT(TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_RIGHTBUTTON, screen.x, screen.y, 0, window_, nullptr));
    DestroyMenu(menu);
    const auto owner = GetAncestor(window_, GA_ROOT);
    if (chosen == Command::copy) (void)copyPlotToClipboard(owner, *this);
    else if (chosen == Command::save) (void)savePlotToDisk(owner, *this, L"dynsyslab-plot");
    else if (chosen == Command::resetView) {
        if (auto* sweep = shownSweepPlot()) (void)sweep->reset();
        axisLimits_.erase(*figure); cameras3D_.erase(cameraSlot(*figure));
        refreshPlot(*figure, false);
    } else if (chosen == Command::settings) openPlotSettings(*figure);
    else if (chosen == Command::resetSettings) resetPlot(*figure);
    else if (chosen >= Command::firstSetting && chosen - Command::firstSetting < actions.size()) {
        const auto& [key, value] = actions[chosen - Command::firstSetting];
        setPlotSetting(*figure, key, value);
    }
}

std::optional<std::size_t> PlotCanvas::pinnedProbeAt(POINT point) const {
    for (const auto& [figure, probe] : pinnedProbes_)
        if (std::hypot(probe.pixelX - point.x, probe.pixelY - point.y) <= 10.0) return figure;
    return std::nullopt;
}

bool PlotCanvas::deleteSelectedProbe() {
    if (!selectedProbe_) return false;
    const bool removed = pinnedProbes_.erase(*std::exchange(selectedProbe_, {})) > 0;
    if (hoverProbe_) hoverProbe_.reset();
    InvalidateRect(window_, nullptr, FALSE);
    return removed;
}

// A placed point's own menu: its coordinates, and Delete.
void PlotCanvas::showPointMenu(std::size_t figure, POINT point) {
    selectedProbe_ = figure;
    InvalidateRect(window_, nullptr, FALSE);
    enum : UINT { copyPoint = 1, deletePoint = 2 };
    const auto menu = CreatePopupMenu();
    AppendMenuW(menu, MF_STRING, copyPoint, L"Copy coordinates");
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, MF_STRING, deletePoint, L"Delete point\tDel");
    POINT screen = point;
    ClientToScreen(window_, &screen);
    const auto chosen = UINT(TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_RIGHTBUTTON, screen.x, screen.y, 0, window_, nullptr));
    DestroyMenu(menu);
    const auto found = pinnedProbes_.find(figure);
    if (found == pinnedProbes_.end() || !payload_ || figure >= payload_->figures.size()) return;
    if (chosen == deletePoint) { (void)deleteSelectedProbe(); return; }
    if (chosen != copyPoint || !OpenClipboard(window_)) return;
    const auto text = probeCoordinates(payload_->figures[figure], found->second);
    EmptyClipboard();
    if (const auto memory = GlobalAlloc(GMEM_MOVEABLE, (text.size() + 1) * sizeof(wchar_t))) {
        std::memcpy(GlobalLock(memory), text.c_str(), (text.size() + 1) * sizeof(wchar_t));
        GlobalUnlock(memory);
        if (!SetClipboardData(CF_UNICODETEXT, memory)) GlobalFree(memory);
    }
    CloseClipboard();
}

}  // namespace dsl
