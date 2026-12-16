#include "dynsyslab_viewer/PlotSettings.hpp"

#include "ComplexHeatmap.hpp"
#include "dynsyslab_viewer/CurveSeparation.hpp"
#include "PlotHeatmap.hpp"
#include "PlotSeries.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iterator>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {
using Choices = std::vector<std::pair<std::string, std::string>>;
// One setting and how it is changed; the change returns true when the plot has to be built again.
struct Entry { PlotSetting setting; std::function<bool(const std::string&)> set; };

std::string text(double v) { char out[40]; std::snprintf(out, sizeof out, "%.6g", v); return out; }
std::string hex(const Gdiplus::Color& c) { char out[8]; std::snprintf(out, sizeof out, "#%02X%02X%02X", c.GetR(), c.GetG(), c.GetB()); return out; }
std::string list(const std::vector<double>& values) {
    std::string out;
    for (const double v : values) out += (out.empty() ? "" : ", ") + text(v);
    return out;
}
std::string pair(const std::optional<std::pair<double, double>>& range) { return range ? text(range->first) + ", " + text(range->second) : std::string{}; }

std::vector<double> numbers(std::string value) {
    std::replace(value.begin(), value.end(), ',', ' ');
    std::istringstream in(value);
    std::vector<double> out;
    for (std::string word; in >> word;) {
        std::size_t used = 0;
        double v = 0;
        try { v = std::stod(word, &used); } catch (const std::exception&) { used = 0; }
        if (!used || used != word.size() || !std::isfinite(v)) throw std::invalid_argument("\"" + word + "\" is not a number");
        out.push_back(v);
    }
    return out;
}
double number(const std::string& value, double low, double high) {
    const auto all = numbers(value);
    if (all.size() != 1 || all[0] < low || all[0] > high) throw std::invalid_argument("a number from " + text(low) + " to " + text(high) + " is needed");
    return all[0];
}
std::optional<std::pair<double, double>> range(const std::string& value) {
    const auto all = numbers(value);
    if (all.empty()) return std::nullopt;
    if (all.size() != 2 || !(all[1] > all[0])) throw std::invalid_argument("two increasing numbers are needed, or nothing for the automatic range");
    return std::pair{all[0], all[1]};
}
bool flag(const std::string& value) {
    if (value == "on") return true;
    if (value == "off") return false;
    throw std::invalid_argument("on or off is needed");
}
std::string checkedColor(const std::string& value) {
    if (value.size() != 7 || value[0] != '#' || value.find_first_not_of("0123456789abcdefABCDEF", 1) != std::string::npos)
        throw std::invalid_argument("a colour such as #0B6FBF is needed");
    return value;
}
Trace* heatmap(Figure& figure) {
    for (auto& trace : figure.traces) if (trace.heatmap) return &trace;
    return nullptr;
}
bool phaseCoded(const Trace& trace) { return trace.encoding == "phase" || trace.encoding == "domain-color"; }
// What a curve's settings are filed under: its first label, or its position.
void nameCurves(Figure& figure) {
    for (std::size_t k = 0; k < figure.traces.size(); ++k)
        if (auto& trace = figure.traces[k]; trace.settingsName.empty()) trace.settingsName = trace.label.empty() ? "#" + std::to_string(k + 1) : trace.label;
}

std::vector<Entry> entries(Payload& payload, std::size_t index) {
    std::vector<Entry> out;
    if (index >= payload.figures.size()) throw std::invalid_argument("The plot has no such panel");
    auto& figure = payload.figures[index];
    nameCurves(figure);
    const auto kind = plotKind(figure);
    const auto add = [&](const char* section, std::string key, std::string label, PlotSettingKind type, std::string value,
                         std::function<bool(const std::string&)> set, std::string help = {}, Choices choices = {}) -> PlotSetting& {
        out.push_back({{std::move(key), section, std::move(label), type, std::move(value), std::move(choices), std::move(help), {}}, std::move(set)});
        return out.back().setting;
    };
    const auto words = [&](const char* section, const char* key, const char* label, std::string& field, const char* help = "Mathematics is written as LaTeX.") {
        add(section, key, label, PlotSettingKind::text, field, [&field](const std::string& v) { field = v; return false; }, help);
    };
    const auto toggle = [&](const char* section, const char* key, const char* label, bool& field, const char* help = "") {
        add(section, key, label, PlotSettingKind::flag, field ? "on" : "off", [&field](const std::string& v) { field = flag(v); return false; }, help);
    };
    const auto choose = [&](const char* section, const char* key, const char* label, std::string value, Choices choices,
                            std::function<bool(const std::string&)> set, const char* help = "") {
        add(section, key, label, PlotSettingKind::choice, std::move(value), std::move(set), help, std::move(choices));
    };

    if (!payload.complexDisplay.empty())
        choose("Colours", "complex_display", "Complex values", payload.complexDisplay,
            {{"phase-contours", "Phase and |ψ| contours"}, {"domain-coloring", "Domain colouring"}, {"real-imaginary", "Real and imaginary"}, {"magnitude-phase", "Magnitude and phase"}},
            [&payload](const std::string& v) {
                payload.complexDisplay = v;
                if (payload.layout == "krom" || payload.layout == "eigenpairs" || payload.eigenpairView) return true;
                for (auto& f : payload.figures) encodeComplexHeatmap(f, v);
                return false;
            }, "Phase and contours: the angle as a cyclic colour, the size as contour lines. Domain colouring: angle as hue, size as brightness.");

    if (kind != "sweep") {
        words("Text", "title", "Title", figure.title);
        if (kind != "table") {
            words("Text", "x_label", "Horizontal axis", figure.xLabel);
            words("Text", "y_label", "Vertical axis", figure.yLabel);
            if (kind == "three_d") words("Text", "z_label", "Third axis", figure.zLabel);
            if (heatmap(figure) || !figure.colorLabel.empty()) words("Text", "color_label", "Colour bar", figure.colorLabel);
            words("Text", "caption", "Line under the plot", figure.caption);
        }
    }
    add("Text", "font_scale", "Text size", PlotSettingKind::number, text(payload.plotFontScale()),
        [&payload](const std::string& v) { payload.fontScale = number(v, 0.5, 4); return false; }, "Relative to the window's text; every panel of the page.");
    if (!figure.notes.empty()) toggle("Text", "notes", "Note box", figure.showNotes);
    if (!figure.annotations.empty()) toggle("Text", "point_labels", "Names beside points", figure.showPointLabels);

    if (kind != "sweep" && kind != "table") {
        if (kind != "three_d") {
            add("Axes", "x_range", "Horizontal range", PlotSettingKind::text, pair(figure.focusX), [&figure](const std::string& v) {
                figure.focusX = range(v);
                if (!figure.focusX) figure.focusY.reset();
                return false; }, "Lowest, highest. Empty: all the data.");
            add("Axes", "y_range", "Vertical range", PlotSettingKind::text, pair(figure.focusY), [&figure](const std::string& v) {
                figure.focusY = range(v);
                if (figure.focusY && !figure.focusX) { const auto all = automaticAxisLimits(figure); figure.focusX = std::pair{all.xMin, all.xMax}; }
                return false; }, "Lowest, highest. Empty: all the data.");
            if (figure.kind != "phase") toggle("Axes", "square", "Square plot", figure.square);
            toggle("Axes", "grid", "Grid lines", figure.showGrid);
            if (kind == "time_series" || kind == "curves")
                toggle("Axes", "inset", "Detail inset", figure.automaticInset, "A small plot of a short or small detail, where one helps.");
        }
        if (figure.sharedOrdinate || canSplitOrdinates(figure))
            choose("Axes", "y_axes", "Vertical axes", figure.sharedOrdinate ? "split" : "shared", {{"shared", "One for both curves"}, {"split", "Left and right"}},
                [&figure](const std::string& v) { if (v == "split") (void)splitOrdinates(figure); else joinOrdinates(figure); return false; },
                "Left and right: each curve fills the height, with ticks in its own colour.");
        if (figure.subplots || maySeparateRegions(figure))
            choose("Axes", "regions", "Curves far apart", figure.subplots ? "split" : "shared", {{"shared", "In one plot"}, {"split", "A plot for each region"}},
                [&payload, index](const std::string& v) { (void)(v == "split" ? separateRegions(payload, index) : joinRegions(payload, index)); return false; },
                "A plot for each region is zoomed to the curves there; one legend serves them all.");
        if (supportsValueScale(figure) && !figure.sharedOrdinate)
            choose("Axes", "value_scale", scalesColorValues(figure) ? "Colour scale" : "Vertical scale", figure.valueScale,
                {{"auto", "Automatic"}, {"linear", "Linear"}, {"log", "Logarithmic"}, {"symlog", "Symmetric logarithmic"}},
                [&figure](const std::string& v) { figure.valueScale = v; return false; });
    }

    if (std::any_of(figure.traces.begin(), figure.traces.end(), [](const Trace& t) { return !t.label.empty(); }) && kind != "sweep") {
        Choices places{{"auto", "Automatic"}, {"top", "Above"}, {"bottom", "Below"}, {"right", "Right"}, {"left", "Left"}, {"top-right", "Inside, top right"},
            {"top-left", "Inside, top left"}, {"bottom-right", "Inside, bottom right"}, {"bottom-left", "Inside, bottom left"}, {"none", "None"}};
        if (!figure.legends.empty() || !figure.plannedLegends.empty()) places.insert(places.begin() + 1, {"planned", "As designed"});
        choose("Legend", "legend", "Legend", !figure.legends.empty() ? "planned" : figure.legendPlacement.empty() ? "auto" : figure.legendPlacement, std::move(places),
            [&figure](const std::string& v) {
                if ((v == "planned") == figure.legends.empty()) std::swap(figure.legends, figure.plannedLegends);
                if (v != "planned") figure.legendPlacement = v == "auto" ? "" : v;
                return false;
            });
        add("Legend", "legend_columns", "Columns", PlotSettingKind::number, std::to_string(figure.legendColumns),
            [&figure](const std::string& v) { figure.legendColumns = int(number(v, 0, 12)); return false; }, "0: as many as fit.");
    }

    if (auto* map = heatmap(figure)) {
        toggle("Colours", "color_bar", "Colour bar", figure.colorKey);
        if (map->encoding == "phase")
            choose("Colours", "color_map", "Colours of the angle", map->colorMap, {{"twilight", "Twilight"}, {"", "Hue wheel"}},
                [map](const std::string& v) { map->colorMap = v; return false; });
        else if (!phaseCoded(*map)) {
            choose("Colours", "color_map", "Colour map", map->colorMap, {{"", "Standard"}, {"viridis", "Viridis"}, {"viridis-reversed", "Viridis, reversed"},
                {"signed", "Blue to red"}, {"gray", "Grey"}}, [map](const std::string& v) { map->colorMap = v; return false; });
            add("Colours", "color_bands", "Bands", PlotSettingKind::number, std::to_string(map->colorBands),
                [map](const std::string& v) { map->colorBands = int(number(v, 0, 64)); return false; }, "0: a smooth scale.");
            add("Colours", "color_range", "Range", PlotSettingKind::text, pair(map->colorLimits),
                [map](const std::string& v) { map->colorLimits = range(v); return false; }, "Lowest, highest. Empty: that of the data.");
        }
        const bool sized = !phaseCoded(*map) || !map->contourValues.empty() || map->complexValues.size() == map->z.size();
        if (sized) add("Colours", "contour_levels", "Contour lines at", PlotSettingKind::text, list(map->contourLevels), [map, &figure](const std::string& v) {
            auto levels = numbers(v);
            std::sort(levels.begin(), levels.end());
            if (!levels.empty() && map->contourValues.empty()) {
                if (!phaseCoded(*map)) map->contourValues = map->z;
                else for (const auto& z : map->complexValues) map->contourValues.push_back(std::abs(z));
            }
            map->contourLevels = std::move(levels);
            if (const auto at = figure.caption.find("| = "); figure.caption.rfind("contours |", 0) == 0 && at != std::string::npos)
                figure.caption = figure.caption.substr(0, at + 4) + list(map->contourLevels);
            return false; }, "Values separated by commas. Empty: none.");
        add("Colours", "contour_color", "Contour colour", PlotSettingKind::color, map->contourColor.empty() ? "#000000" : hex(theme::plotColor(map->contourColor, 0)),
            [map](const std::string& v) { map->contourColor = checkedColor(v); return false; });
    }

    if (kind != "table" && kind != "sweep")
        choose("Mouse", "interaction", "The mouse", figure.interaction, {{"", "Reads, selects and moves"}, {"view", "Only moves and zooms"}, {"none", "Does nothing"}},
            [&figure](const std::string& v) { figure.interaction = v; return false; }, "A still plot shows no values under the pointer and its eigenvalues cannot be selected.");

    if (payload.eigenpairView && spectrumPanel(figure)) {
        auto& view = *payload.eigenpairView;
        if (view.hasPseudospectrum)
            add("Spectrum", "pseudospectrum", "Pseudospectrum", PlotSettingKind::flag, view.pseudospectrum ? "on" : "off",
                [&view](const std::string& v) { view.pseudospectrum = flag(v); return true; }, view.pseudospectrumNote);
        if (view.hasContinuous && view.hasDiscrete)
            choose("Spectrum", "plane", "Eigenvalues as", view.discrete ? "discrete" : "continuous", {{"continuous", "Rates λ"}, {"discrete", "Multipliers μ"}},
                [&view, &figure](const std::string& v) { view.discrete = v == "discrete"; figure.focusX.reset(); figure.focusY.reset(); return true; });
        if (view.latticeOrder)
            add("Spectrum", "lattice_order", "Largest sum of powers", PlotSettingKind::number, std::to_string(view.latticeOrder),
                [&view](const std::string& v) { view.latticeOrder = std::size_t(number(v, 1, 12)); return true; }, "Of the products of eigenfunctions drawn.");
    }

    if (kind != "sweep" && kind != "table") for (std::size_t k = 0; k < figure.traces.size(); ++k) {
        auto& trace = figure.traces[k];
        if (trace.heatmap || trace.label.empty()) continue;   // unnamed traces (guides, single points of a series) keep the plot's style
        if (std::any_of(figure.traces.begin(), figure.traces.begin() + std::ptrdiff_t(k), [&](const Trace& t) { return t.settingsName == trace.settingsName; })) continue;
        const auto name = trace.settingsName;
        const auto own = [&](const char* key, const char* label, PlotSettingKind type, std::string value,
                             std::function<void(Trace&, const std::string&)> set, const char* help = "", Choices choices = {}) {
            add("Curves", "curve." + name + "." + key, label, type, std::move(value), [&figure, name, set](const std::string& v) {
                for (auto& t : figure.traces) if (t.settingsName == name) set(t, v);
                return false; }, help, std::move(choices)).curve = name;
        };
        own("label", "Name", PlotSettingKind::text, trace.label, [](Trace& t, const std::string& v) { t.label = v; }, "As it stands in the legend; LaTeX is allowed.");
        if (trace.colorValues.empty()) own("color", "Colour", PlotSettingKind::color, hex(theme::plotColor(trace.color, k)), [](Trace& t, const std::string& v) { t.color = checkedColor(v); });
        own("opacity", "Opacity", PlotSettingKind::number, text(trace.opacity), [](Trace& t, const std::string& v) { t.opacity = number(v, 0, 1); }, "0 hides it, 1 is solid.");
        if (trace.fillArea) continue;
        if (trace.lineStyle != "none" && !(trace.marker && trace.x.size() == 1)) {
            own("width", "Line width", PlotSettingKind::number, text(plotSeriesWidthPoints(trace)), [](Trace& t, const std::string& v) { t.lineWidthPoints = number(v, 0.1, 32); }, "In points.");
            own("style", "Line", PlotSettingKind::choice, trace.lineStyle == "solid" ? "" : trace.lineStyle, [](Trace& t, const std::string& v) { t.lineStyle = v; }, "",
                {{"", "Solid"}, {"dash", "Dashed"}, {"sparse-dash", "Long dashes"}, {"dot", "Dotted"}, {"dash-dot", "Dash and dot"}, {"time-dash", "Dashed in time"}});
        }
        if (trace.marker) {
            own("marker", "Marker", PlotSettingKind::choice, trace.markerShape, [](Trace& t, const std::string& v) { t.markerShape = v; }, "",
                {{"", "Small dot"}, {"filled", "Dot with a ring"}, {"open-circle", "Open circle"}, {"large-circle", "Large dot"}, {"large-open-circle", "Large open circle"},
                 {"star", "Star"}, {"diamond", "Diamond"}, {"cross", "Cross"}, {"large-cross", "Bold cross"}, {"plus", "Plus"}});
            own("marker_size", "Marker size", PlotSettingKind::number, text(trace.markerScale), [](Trace& t, const std::string& v) { t.markerScale = number(v, 0.1, 10); }, "1 is the usual size.");
        }
    }
    return out;
}

struct Saved { std::filesystem::path file; std::map<std::string, PlotSettingValues> kinds; };
Saved& saved() { static Saved out; return out; }
}  // namespace

std::string plotKind(const Figure& figure) {
    if (figure.kind == "sweep_bifurcation") return "sweep";
    if (!figure.table.empty()) return "table";
    if (figure.kind == "three_d") return "three_d";
    if (spectrumPanel(figure)) return "spectrum";
    for (const auto& trace : figure.traces) if (trace.heatmap) return phaseCoded(trace) ? "complex_field" : "heatmap";
    if (figure.kind == "phase") return "phase_portrait";
    return figure.kind == "time" || figure.kind == "observable_time" || figure.kind == "krom_time" || figure.kind == "control" ? "time_series" : "curves";
}

std::vector<PlotSetting> plotSettings(const Payload& payload, std::size_t index) {
    std::vector<PlotSetting> out;
    for (auto& entry : entries(const_cast<Payload&>(payload), index)) out.push_back(std::move(entry.setting));   // only the setters change it
    return out;
}

bool setPlotSetting(Payload& payload, std::size_t index, const std::string& key, const std::string& value) {
    for (const auto& entry : entries(payload, index)) {
        if (entry.setting.key != key) continue;
        const auto& choices = entry.setting.choices;
        if (!choices.empty() && std::none_of(choices.begin(), choices.end(), [&](const auto& c) { return c.first == value; })) {
            std::string names;
            for (const auto& c : choices) names += (names.empty() ? "" : ", ") + (c.first.empty() ? std::string("\"\"") : c.first);
            throw std::invalid_argument(key + ": " + names + " are the choices");
        }
        try {
            if (key == "y_range") payload.figures[index].settingsBefore.emplace("x_range", pair(payload.figures[index].focusX));   // it may set that one
            const bool rebuild = entry.set(value);
            payload.figures[index].settingsBefore.emplace(key, entry.setting.value);
            return rebuild;
        } catch (const std::invalid_argument& error) { throw std::invalid_argument(key + ": " + error.what()); }
    }
    throw std::invalid_argument("This plot (" + plotKind(payload.figures[index]) + ") has no setting \"" + key + "\"");
}

void resetPlotSettings(Payload& payload, std::size_t index) {
    if (index >= payload.figures.size()) return;
    const auto before = std::exchange(payload.figures[index].settingsBefore, {});
    for (const auto& [key, value] : before) try { (void)setPlotSetting(payload, index, key, value); } catch (const std::invalid_argument&) {}
    payload.figures[index].settingsBefore.clear();
}

std::string plotSettingsName(Figure& figure) {
    if (figure.settingsName.empty()) figure.settingsName = plotKind(figure) + "|" + panelName(figure);
    return figure.settingsName;
}

bool sharedPlotSetting(const std::string& key) {
    static const char* own[] = {"title", "x_label", "y_label", "z_label", "color_label", "caption", "x_range", "y_range", "color_range", "contour_levels"};
    return key.rfind("curve.", 0) != 0 && std::none_of(std::begin(own), std::end(own), [&](const char* k) { return key == k; });
}

bool applyPlotSettings(Payload& payload, std::size_t index, const PlotSettingValues& values) {
    bool rebuild = false;
    for (const auto& [key, value] : values) try { rebuild = setPlotSetting(payload, index, key, value) || rebuild; } catch (const std::invalid_argument&) {}
    return rebuild;
}

std::map<std::string, PlotSettingValues> readPlotSettings(const std::filesystem::path& file) {
    std::ifstream in(file, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot read the plot settings " + file.u8string());
    const auto content = json::parse(std::string(std::istreambuf_iterator<char>(in), {}));
    if (content.at("version").number() != 1) throw std::runtime_error("Unknown version of the plot settings " + file.u8string());
    std::map<std::string, PlotSettingValues> out;
    for (const auto& [kind, values] : content.at("plots").object())
        for (const auto& [key, value] : values.object()) out[kind][key] = value.string();
    return out;
}

void usePlotSettingsFile(const std::filesystem::path& file) {
    saved() = {file, {}};
    std::error_code ignored;
    if (std::filesystem::exists(file, ignored)) try { saved().kinds = readPlotSettings(file); } catch (const std::exception&) {}   // a damaged file: the defaults
}

const PlotSettingValues& savedPlotSettings(const std::string& kind) {
    static const PlotSettingValues none;
    const auto found = saved().kinds.find(kind);
    return found == saved().kinds.end() ? none : found->second;
}

void savePlotSettings(const std::string& kind, PlotSettingValues values) {
    for (auto it = values.begin(); it != values.end();) it = sharedPlotSetting(it->first) ? std::next(it) : values.erase(it);
    auto& all = saved();
    if (values.empty()) all.kinds.erase(kind); else all.kinds[kind] = std::move(values);
    if (all.file.empty()) return;
    json::Value::Object plots;
    for (const auto& [name, entries] : all.kinds) {
        json::Value::Object object;
        for (const auto& [key, value] : entries) object[key] = value;
        plots[name] = json::Value(std::move(object));
    }
    std::error_code ignored;
    std::filesystem::create_directories(all.file.parent_path(), ignored);
    auto part = all.file; part += L".part";
    {
        std::ofstream out(part, std::ios::binary | std::ios::trunc);
        out << json::dump(json::Value(json::Value::Object{{"version", 1.0}, {"plots", json::Value(std::move(plots))}})) << '\n';
        if (!out) throw std::runtime_error("Cannot write the plot settings " + all.file.u8string());
    }
    std::filesystem::rename(part, all.file);
}

}  // namespace dsl
