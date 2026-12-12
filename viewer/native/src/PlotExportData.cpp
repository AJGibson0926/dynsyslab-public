// Shared data of the SVG and HTML exports (PlotExportData.hpp). Scalar heat maps use the viridis colour
// map (van der Walt & Smith, matplotlib, 2015); complex ones use domain colouring (DomainColor.hpp).
#include "PlotExportData.hpp"

#include "DomainColor.hpp"
#include "SweepLod.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace dsl {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr const char* kPalette[] = {"#1F77B4", "#D62728", "#2CA02C", "#FF7F0E", "#9467BD",
                                    "#8C564B", "#E377C2", "#7F7F7F", "#BCBD22", "#17BECF"};

std::string hex(int red, int green, int blue) {
    char text[8];
    std::snprintf(text, sizeof(text), "#%02X%02X%02X", red & 255, green & 255, blue & 255);
    return text;
}

std::string viridis(double t) {
    static constexpr std::array<std::array<double, 3>, 5> stops{{
        {68, 1, 84}, {59, 82, 139}, {33, 145, 140}, {94, 201, 98}, {253, 231, 37}}};
    t = std::clamp(std::isfinite(t) ? t : 0.0, 0.0, 1.0) * 4.0;
    const auto k = std::min<std::size_t>(3, static_cast<std::size_t>(t));
    const double f = t - static_cast<double>(k);
    const auto channel = [&](std::size_t c) { return static_cast<int>(stops[k][c] + f * (stops[k + 1][c] - stops[k][c])); };
    return hex(channel(0), channel(1), channel(2));
}

std::string domainHex(double phase, double magnitude) {
    const auto color = domainColor(phase, magnitude);
    return hex(color.GetR(), color.GetG(), color.GetB());
}

bool domainEncoded(const Trace& trace) { return trace.encoding == "domain-color"; }

// The value scale of a heat map's colours and the range they span, in plotted coordinates.
struct ColorScale { ValueScale scale; double low = 0, high = 1; };
ColorScale colorScale(const Figure& figure, const Trace& trace) {
    ColorScale out;
    if (scalesColorValues(figure)) out.scale = resolveValueScale(figure);
    if (trace.colorLimits && trace.colorLimits->second > trace.colorLimits->first) {
        out.low = out.scale.forward(trace.colorLimits->first); out.high = out.scale.forward(trace.colorLimits->second);
    } else {
        out.low = std::numeric_limits<double>::infinity(); out.high = -out.low;
        for (const double value : trace.z) {
            const double v = out.scale.forward(value);
            if (std::isfinite(v)) { out.low = std::min(out.low, v); out.high = std::max(out.high, v); }
        }
    }
    if (!std::isfinite(out.low) || !std::isfinite(out.high)) { out.low = 0; out.high = 1; }
    if (!(out.high > out.low)) { out.low -= 0.5; out.high += 0.5; }
    return out;
}

bool matrixTrace(const Trace& trace) {
    return trace.heatmap && trace.zShape.size() == 2 && trace.zShape[0] > 0 && trace.zShape[1] > 0
        && trace.z.size() >= static_cast<std::size_t>(trace.zShape[0]) * static_cast<std::size_t>(trace.zShape[1]);
}

}  // namespace

std::string exportColor(const Trace& trace, std::size_t index) {
    return trace.color.empty() ? kPalette[index % 10] : trace.color;
}

Payload exportSelection(const Payload& payload, const PlotExportOptions& options, int width, int height) {
    Payload one = payload;
    if (options.figure) {
        if (*options.figure >= payload.figures.size()) throw std::invalid_argument("Figure index is out of range");
        one.figures = {payload.figures[*options.figure]};
        one.figures[0].dashboardPage = -1;
        one.pageLabels.clear(); one.layout.clear(); one.columns = 1;
    }
    // Vector/HTML exports get a bounded display-resolution selection too, instead of empty traces
    // or millions of SVG elements. The native Viewer can still zoom down to the original samples.
    for (auto& figure : one.figures) {
        if (!figure.sweepData || std::any_of(figure.traces.begin(), figure.traces.end(),
            [](const auto& trace) { return !trace.x.empty(); })) continue;
        const auto limits = automaticAxisLimits(figure);
        SweepProjection projection{{limits.xMin, limits.xMax, limits.yMin, limits.yMax},
            std::clamp(width, 1, 2048), std::clamp(height, 1, 2048)};
        if (options.xRange) { projection.view.x0 = options.xRange->first; projection.view.x1 = options.xRange->second; }
        if (options.yRange) { projection.view.y0 = options.yRange->first; projection.view.y1 = options.yRange->second; }
        if (!(projection.view.x1 > projection.view.x0 && projection.view.y1 > projection.view.y0))
            throw std::invalid_argument("Invalid sweep export range");
        const double period = figure.sweepWrapPeriod;
        if (period > 0 && projection.view.y1 - projection.view.y0 <= period
            && (projection.view.y0 < -period / 2 || projection.view.y1 > period / 2))
            projection.valuePeriod = period;
        std::vector<bool> occupied(std::size_t(projection.width) * projection.height);
        std::map<std::uint16_t, Trace> traces;
        const auto mode = std::min<std::size_t>(4, figure.sweepMode);
        SweepLodStats statistics;
        for (const auto& part : figure.sweepData->parts) part.visit(projection, [&](const SweepPoint& point, std::uint64_t) {
            const auto& v = projection.view;
            const int x = std::clamp(int((point.x - v.x0) / (v.x1 - v.x0) * projection.width), 0, projection.width - 1);
            const int y = std::clamp(int((point.y - v.y0) / (v.y1 - v.y0) * projection.height), 0, projection.height - 1);
            const auto cell = std::size_t(y) * projection.width + x;
            if (occupied[cell]) return;
            occupied[cell] = true;
            const auto category = point.orbit < part.styles.size() ? part.styles[point.orbit].at(mode, point.sample) : std::uint16_t{0};
            auto& trace = traces[category]; trace.x.push_back(point.x); trace.y.push_back(point.y);
            trace.marker = true; trace.lineStyle = "none"; trace.opacity = 0.7;
            if (mode < figure.sweepModes.size()) {
                const auto& colors = figure.sweepModes[mode];
                if (category < colors.colors.size()) trace.color = colors.colors[category];
                if (category < colors.labels.size()) trace.label = colors.labels[category];
            }
        }, {}, statistics);
        figure.traces.clear();
        for (auto& entry : traces) figure.traces.push_back(std::move(entry.second));
        figure.notes.push_back("Display level of detail from " + std::to_string(figure.sweepData->count) + " original samples");
    }
    return one;
}

ExportLimits exportLimits(const Figure& figure, const PlotExportOptions& options) {
    const bool spatial = figure.kind == "three_d";
    if (spatial && (options.xRange || options.yRange))
        throw std::invalid_argument("Axis ranges do not apply to three-state views");
    constexpr double inf = std::numeric_limits<double>::infinity();
    ExportLimits limits{inf, -inf, inf, -inf};
    const auto scale = ordinateScale(figure);
    const auto plotted = [&](double y) { return spatial ? y : scale.forward(y); };
    const auto window = options.xRange ? options.xRange : figure.focusX;
    const auto include = [&](double x, double y) {
        if (std::isfinite(x)) { limits.x0 = std::min(limits.x0, x); limits.x1 = std::max(limits.x1, x); }
        if (std::isfinite(y)) { limits.y0 = std::min(limits.y0, y); limits.y1 = std::max(limits.y1, y); }
    };
    bool heat = false;
    for (const auto& trace : figure.traces) {
        if (matrixTrace(trace)) {
            heat = true;
            const bool domain = scalesColorValues(figure) && trace.x.size() >= 2 && trace.y.size() >= 2;
            const auto xs = domain ? trace.x : heatmapEdges(trace.x, static_cast<std::size_t>(trace.zShape[1]));
            const auto ys = domain ? trace.y : heatmapEdges(trace.y, static_cast<std::size_t>(trace.zShape[0]));
            for (const double x : xs) include(x, std::numeric_limits<double>::quiet_NaN());
            for (const double y : ys) include(std::numeric_limits<double>::quiet_NaN(), y);
            continue;
        }
        const auto p = projectedTrace(figure, trace);
        for (std::size_t i = 0; i < p.x.size() && i < p.y.size(); ++i) {
            const double y = plotted(p.y[i]);
            if (!std::isfinite(p.x[i]) || !std::isfinite(y)) continue;
            if (window && (p.x[i] < window->first || p.x[i] > window->second)) continue;
            include(p.x[i], y);
        }
    }
    if (window) { limits.x0 = window->first; limits.x1 = window->second; }
    if (!std::isfinite(limits.x0)) { limits.x0 = 0; limits.x1 = 1; }
    if (!std::isfinite(limits.y0)) { limits.y0 = 0; limits.y1 = 1; }
    if (limits.x1 <= limits.x0) { limits.x0 -= 0.5; limits.x1 += 0.5; }
    if (limits.y1 <= limits.y0) { limits.y0 -= 0.5; limits.y1 += 0.5; }
    if (!heat || figure.kind == "krom_spectrum") {  // a heat map fills its axes
        const double pad = 0.05 * (limits.y1 - limits.y0);
        limits.y0 -= pad; limits.y1 += pad;
        if (figure.kind == "krom_spectrum" && !window) {
            const double side = 0.05 * (limits.x1 - limits.x0);
            limits.x0 -= side; limits.x1 += side;
        }
    }
    if (options.yRange) {
        limits.y0 = plotted(options.yRange->first); limits.y1 = plotted(options.yRange->second);
        if (!std::isfinite(limits.y0) || !std::isfinite(limits.y1) || !(limits.y1 > limits.y0))
            throw std::invalid_argument("Invalid ordinate range (a logarithmic ordinate needs positive bounds)");
    } else if (const auto shared = sharedOrdinate(figure, scale)) {
        limits.y0 = shared->first; limits.y1 = shared->second;
    }
    return limits;
}

std::optional<ExportHeatmap> exportHeatmap(const Figure& figure, const Trace& trace) {
    if (!matrixTrace(trace)) return std::nullopt;
    const auto rows = static_cast<std::size_t>(trace.zShape[0]), columns = static_cast<std::size_t>(trace.zShape[1]);
    ExportHeatmap out{heatmapEdges(trace.x, columns), heatmapEdges(trace.y, rows), {}};
    const auto color = colorScale(figure, trace);
    out.colors.reserve(rows * columns);
    for (std::size_t k = 0; k < rows * columns; ++k) {
        if (domainEncoded(trace)) {
            out.colors.push_back(domainHex(trace.z[k], k < trace.magnitudes.size() ? trace.magnitudes[k] : 1.0));
            continue;
        }
        const double value = color.scale.forward(trace.z[k]);
        out.colors.push_back(std::isfinite(value) ? viridis((value - color.low) / (color.high - color.low)) : std::string{});
    }
    return out;
}

std::optional<ExportColorbar> exportColorbar(const Figure& figure) {
    const auto found = std::find_if(figure.traces.begin(), figure.traces.end(), matrixTrace);
    if (found == figure.traces.end()) return std::nullopt;
    constexpr int slices = 32;
    ExportColorbar bar;
    bar.label = figure.colorLabel;
    if (domainEncoded(*found)) {
        for (int k = 0; k < slices; ++k) bar.colors.push_back(domainHex(-kPi + 2 * kPi * (k + 0.5) / slices, 1.0));
        bar.ticks = {{0.0, "-pi"}, {0.5, "0"}, {1.0, "pi"}};
        return bar;
    }
    for (int k = 0; k < slices; ++k) bar.colors.push_back(viridis((k + 0.5) / slices));
    const auto color = colorScale(figure, *found);
    for (const double fraction : {0.0, 0.5, 1.0}) {
        char text[32];
        std::snprintf(text, sizeof text, "%.3g", color.scale.inverse(color.low + fraction * (color.high - color.low)));
        bar.ticks.emplace_back(fraction, text);
    }
    return bar;
}

}  // namespace dsl
