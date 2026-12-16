// A plot's display settings (PlotSettings.hpp): listing, setting, undoing, keeping them across a reload and in a file, the
// right-click menu and the settings window.
#include "../src/PlotSettingsWindow.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotSettings.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>

namespace {
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
std::string valueOf(const std::vector<dsl::PlotSetting>& settings, const std::string& key) {
    for (const auto& s : settings) if (s.key == key) return s.value;
    throw std::runtime_error("no setting " + key);
}
bool has(const std::vector<dsl::PlotSetting>& settings, const std::string& key) {
    return std::any_of(settings.begin(), settings.end(), [&](const auto& s) { return s.key == key; });
}
std::shared_ptr<dsl::Payload> payload() {
    auto out = std::make_shared<dsl::Payload>();
    dsl::Figure curves;
    curves.kind = "time"; curves.title = "Run"; curves.xLabel = "t"; curves.yLabel = "x";
    for (const char* name : {"a", "b.c"}) {
        dsl::Trace trace;
        trace.label = name;
        for (int k = 0; k < 200; ++k) { trace.x.push_back(k * 0.1); trace.y.push_back(std::sin(k * 0.1)); }
        curves.traces.push_back(trace);
    }
    dsl::Figure map;
    map.kind = "domain_field"; map.title = "Field"; map.square = true;
    dsl::Trace heat;
    heat.heatmap = true; heat.encoding = "scalar"; heat.zShape = {20, 20};
    for (int k = 0; k < 20; ++k) { heat.x.push_back(k); heat.y.push_back(k); }
    for (int k = 0; k < 400; ++k) heat.z.push_back(k / 400.0);
    map.traces.push_back(heat);
    out->view = "test"; out->figures = {curves, map};
    return out;
}

void values() {
    auto p = *payload();
    const auto curves = dsl::plotSettings(p, 0), map = dsl::plotSettings(p, 1);
    require(dsl::plotKind(p.figures[0]) == "time_series" && dsl::plotKind(p.figures[1]) == "heatmap", "the kinds of plot");
    require(has(curves, "grid") && has(curves, "legend") && has(curves, "curve.b.c.width") && !has(curves, "color_map"), "what a time plot offers");
    require(has(map, "color_map") && has(map, "color_bands") && has(map, "contour_levels") && !has(map, "legend"), "what a heat map offers");
    (void)dsl::setPlotSetting(p, 0, "curve.b.c.color", "#AA0011");
    (void)dsl::setPlotSetting(p, 0, "curve.b.c.label", "renamed");
    (void)dsl::setPlotSetting(p, 0, "curve.b.c.width", "3");   // filed under its first name
    (void)dsl::setPlotSetting(p, 0, "legend", "right");
    (void)dsl::setPlotSetting(p, 0, "y_range", "-2, 2");
    const auto& f = p.figures[0];
    require(f.traces[1].color == "#AA0011" && f.traces[1].label == "renamed" && f.traces[1].lineWidthPoints == 3 && f.traces[0].color.empty(), "one curve's settings");
    require(f.legendPlacement == "right" && f.focusY && f.focusY->second == 2 && f.focusX, "legend and range");
    (void)dsl::setPlotSetting(p, 0, "interaction", "none");
    require(p.figures[0].interaction == "none" && p.figures[1].interaction != "none", "a plot that does not answer the mouse");
    (void)dsl::setPlotSetting(p, 1, "color_map", "viridis");
    (void)dsl::setPlotSetting(p, 1, "contour_levels", "0.5, 0.25");
    require(p.figures[1].traces[0].contourLevels == std::vector<double>{0.25, 0.5} && p.figures[1].traces[0].contourValues.size() == 400, "contours of the map's own values");
    for (const auto& [key, value] : {std::pair<std::string, std::string>{"grid", "maybe"}, {"legend", "middle"}, {"nothing", "1"}, {"x_range", "3, 1"}, {"font_scale", "90"}}) {
        bool refused = false;
        try { (void)dsl::setPlotSetting(p, 0, key, value); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, key + " = " + value + " must be refused");
    }
    dsl::resetPlotSettings(p, 0); dsl::resetPlotSettings(p, 1);
    for (std::size_t k = 0; k < 2; ++k) {
        const auto now = dsl::plotSettings(p, k);
        const auto& before = k ? map : curves;
        for (const auto& s : before) require(valueOf(now, s.key) == s.value, s.key + " returns to " + s.value + ", not " + valueOf(now, s.key));
    }
    require(dsl::sharedPlotSetting("grid") && !dsl::sharedPlotSetting("title") && !dsl::sharedPlotSetting("curve.a.color"), "what other plots can share");
}

void window() {
    ULONG_PTR token{};
    Gdiplus::GdiplusStartupInput input;
    Gdiplus::GdiplusStartup(&token, &input, nullptr);
    const auto folder = std::filesystem::temp_directory_path() / "dynsyslab-plot-settings";
    std::filesystem::remove_all(folder);
    {
        const auto instance = GetModuleHandleW(nullptr);
        const HWND parent = CreateWindowExW(WS_EX_NOACTIVATE, L"STATIC", L"", WS_POPUP, 0, 0, 1000, 800, nullptr, nullptr, instance, nullptr);
        dsl::theme::Fonts fonts;
        dsl::PlotCanvas canvas;
        require(dsl::PlotCanvas::registerClass(instance) && canvas.create(parent, fonts), "a hidden canvas");
        MoveWindow(canvas.handle(), 0, 0, 1000, 800, FALSE);
        dsl::usePlotSettingsFile(folder / "plot-settings.json");
        canvas.setPayload(payload());
        // The menu: a flag's entry turns it over, a choice's entries are its values.
        std::vector<std::pair<std::string, std::string>> actions;
        const auto menu = canvas.plotMenu(0, actions);
        require(GetMenuItemCount(menu) > 6, "the menu of a time plot");
        DestroyMenu(menu);
        require(std::find(actions.begin(), actions.end(), std::pair<std::string, std::string>{"grid", "off"}) != actions.end()
                && std::find(actions.begin(), actions.end(), std::pair<std::string, std::string>{"legend", "right"}) != actions.end(), "its commands");
        canvas.setPlotSetting(0, "grid", "off");
        canvas.setPlotSetting(0, "title", "Mine");
        canvas.setPlotSetting(0, "x_range", "1, 5");
        canvas.setPayload(payload());   // the same data loaded again
        const auto now = canvas.plotSettings(0);
        require(valueOf(now, "grid") == "off" && valueOf(now, "title") == "Mine" && valueOf(now, "x_range") == "1, 5", "the settings stay when the data are loaded again");
        require(canvas.captureState().axisLimits.at(0).xMax == 5, "and the range is the one shown");
        canvas.savePlotForKind(0);
        const auto kept = dsl::readPlotSettings(folder / "plot-settings.json");
        require(kept.at("time_series").count("grid") && !kept.at("time_series").count("title"), "kept for the kind: the grid, not the title");
        dsl::PlotCanvas other;
        require(other.create(parent, fonts), "a second canvas");
        other.setPayload(payload());
        require(valueOf(other.plotSettings(0), "grid") == "off" && valueOf(other.plotSettings(0), "title") == "Run", "another plot of the kind has them");
        canvas.resetPlot(0);
        require(valueOf(canvas.plotSettings(0), "title") == "Run", "undone");
        // The window: type a title and press Enter.
        const auto settings = dsl::showPlotSettingsWindow(canvas, 0, fonts);
        require(settings && !IsWindowVisible(settings), "the window of a hidden plot stays hidden");
        const auto title = GetDlgItem(settings, 740);
        SetWindowTextW(title, L"Typed");
        SendMessageW(title, WM_KEYDOWN, VK_RETURN, 0);
        require(valueOf(canvas.plotSettings(0), "title") == "Typed", "a value typed in the window");
        for (int tab = 700; GetDlgItem(settings, tab); ++tab) SendMessageW(settings, WM_COMMAND, MAKEWPARAM(tab, BN_CLICKED), 0);
        require(dsl::showPlotSettingsWindow(canvas, 1, fonts) == settings, "one window a canvas");
        DestroyWindow(canvas.handle());
        require(!IsWindow(settings), "it closes with its plot");
        dsl::usePlotSettingsFile({});
        DestroyWindow(parent);
    }
    std::filesystem::remove_all(folder);
    Gdiplus::GdiplusShutdown(token);
}
}  // namespace

int main() {
    try {
        values();
        window();
        std::cout << "plot settings tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "plot settings tests failed: " << error.what() << "\n";
        return 1;
    }
}
