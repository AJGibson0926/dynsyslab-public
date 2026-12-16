// Vector export of a Viewer payload page (PlotSvg.hpp). Draws the same traces, value scales and
// focus ranges as the canvas, as plain SVG 1.1 (W3C, Scalable Vector Graphics 1.1, 2nd ed., 2011)
// that browsers, Inkscape and LaTeX toolchains read. Three-state views use an orthographic projection
// at the figure's camera.
#include "PlotSvg.hpp"
#include "PlotExportData.hpp"

#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>

namespace dsl {
namespace {

constexpr double kPi = 3.14159265358979323846;

std::string escaped(const std::string& text) {
    std::string out;
    for (const char c : text) {
        if (c == '&') out += "&amp;"; else if (c == '<') out += "&lt;"; else if (c == '>') out += "&gt;";
        else if (c == '"') out += "&quot;"; else if (c != '$') out += c;
    }
    return out;
}

// A plot label (the Viewer's TeX-like math text: _{sub}, ^{sup}, \frac{a}{b}, \psi, ...) as SVG
// text content with sub- and superscript tspans; fractions are written a/b.
std::string mathSpans(const std::vector<MathTextSpan>& spans) {
    std::string out;
    for (const auto& span : spans) {
        if (span.role == MathTextRole::fraction) {
            out += "(" + mathSpans(span.numerator) + ")/(" + mathSpans(span.denominator) + ")";
            continue;
        }
        auto text = escaped(narrow(span.text));
        if (!span.numerator.empty()) text += mathSpans(span.numerator);
        if (span.role == MathTextRole::subscript) out += "<tspan baseline-shift=\"sub\" font-size=\"75%\">" + text + "</tspan>";
        else if (span.role == MathTextRole::superscript) out += "<tspan baseline-shift=\"super\" font-size=\"75%\">" + text + "</tspan>";
        else out += text;
    }
    return out;
}

std::string label(const std::string& text) { return mathSpans(parseMathText(wide(text))); }

std::string plainSpans(const std::vector<MathTextSpan>& spans) {
    std::string out;
    for (const auto& span : spans) {
        if (span.role == MathTextRole::fraction) { out += "(" + plainSpans(span.numerator) + ")/(" + plainSpans(span.denominator) + ")"; continue; }
        out += (span.role == MathTextRole::subscript ? "_" : span.role == MathTextRole::superscript ? "^" : "") + narrow(span.text)
             + plainSpans(span.numerator);
    }
    return out;
}

std::string number(double value) {
    char text[32];
    std::snprintf(text, sizeof(text), "%.6g", value);
    return text;
}

std::vector<double> niceTicks(double low, double high) {
    if (!(high > low)) return {low};
    const double span = high - low, raw = span / 5.0;
    const double magnitude = std::pow(10.0, std::floor(std::log10(raw)));
    const double step = magnitude * (raw / magnitude < 1.5 ? 1 : raw / magnitude < 3.5 ? 2 : raw / magnitude < 7.5 ? 5 : 10);
    std::vector<double> ticks;
    for (double tick = std::ceil(low / step) * step; tick <= high + 1e-9 * span; tick += step)
        ticks.push_back(std::abs(tick) < 1e-12 * span ? 0.0 : tick);
    return ticks;
}

std::string dashes(const std::string& style) {
    if (style == "dash" || style == "time-dash") return " stroke-dasharray=\"7 4\"";
    if (style == "sparse-dash") return " stroke-dasharray=\"4 8\"";
    if (style == "dot") return " stroke-dasharray=\"1.5 3\"";
    if (style == "dash-dot") return " stroke-dasharray=\"7 3 1.5 3\"";
    return {};
}

}  // namespace

// The plane the figure is drawn in: (x, y), or (x, y, z) projected at the figure's camera.
Projected projectedTrace(const Figure& figure, const Trace& trace) {
    if (figure.kind != "three_d" || trace.z.size() != trace.x.size()) return {trace.x, trace.y};
    const double azimuth = figure.cameraAzimuthDegrees.value_or(42.0) * kPi / 180.0;
    const double elevation = figure.cameraElevationDegrees.value_or(24.0) * kPi / 180.0;
    Projected out;
    for (std::size_t i = 0; i < trace.x.size(); ++i) {
        const double u = trace.x[i] * std::cos(azimuth) - trace.y[i] * std::sin(azimuth);
        const double depth = trace.x[i] * std::sin(azimuth) + trace.y[i] * std::cos(azimuth);
        out.x.push_back(u);
        out.y.push_back(trace.z[i] * std::cos(elevation) - depth * std::sin(elevation));
    }
    return out;
}


std::string plainLabel(const std::string& text) { return plainSpans(parseMathText(wide(text))); }

std::vector<std::size_t> pageFigures(const Payload& payload, int page) {
    const bool paged = std::any_of(payload.figures.begin(), payload.figures.end(),
                                   [](const Figure& f) { return f.dashboardPage >= 0; });
    std::vector<std::size_t> indices;
    for (std::size_t i = 0; i < payload.figures.size(); ++i)
        if (!paged || payload.figures[i].dashboardPage == page || payload.figures[i].kind == "krom_spectrum") indices.push_back(i);
    return indices;
}

int pageCount(const Payload& payload) {
    int pages = 1;
    for (const auto& figure : payload.figures) pages = std::max(pages, figure.dashboardPage + 1);
    return pages;
}

namespace {
// Legend entries: at most eight, in trace order, each in its curve's colour.
struct SvgLegendEntry { std::string label, plain, color, style; };
std::vector<SvgLegendEntry> svgLegendEntries(const Figure& figure) {
    std::vector<SvgLegendEntry> entries;
    for (const auto t : legendTraces(figure, false)) {
        if (entries.size() == 8) break;
        const auto& trace = figure.traces[t];
        entries.push_back({trace.label, plainLabel(trace.label), exportColor(trace, t),
                           trace.marker ? "markers" : trace.lineStyle});
    }
    return entries;
}
double svgTextWidth(const std::string& plain, double size) {  // average advance of the sans-serif face
    std::size_t characters = 0;
    for (const unsigned char c : plain) characters += (c & 0xC0) != 0x80;  // UTF-8 code points
    return 0.56 * size * static_cast<double>(characters);
}
std::string svgLegendSample(const SvgLegendEntry& entry, double x, double y, double k) {
    if (entry.style == "markers" || entry.style == "open-markers")
        return "<circle cx=\"" + number(x + 9 * k) + "\" cy=\"" + number(y) + "\" r=\"3\" fill=\"" + entry.color + "\"/>";
    return "<line x1=\"" + number(x) + "\" x2=\"" + number(x + 18 * k) + "\" y1=\"" + number(y) + "\" y2=\"" + number(y)
        + "\" stroke=\"" + entry.color + "\" stroke-width=\"2\"" + dashes(entry.style) + "/>";
}
}  // namespace

std::string figureSvgBody(const Figure& figure, double left, double top, double width, double height,
                          double k, const PlotExportOptions& options) {
    std::ostringstream out;
    const auto scale = ordinateScale(figure);
    const auto font = [k](double size) { return number(size * k); };
    out << "<g class=\"figure\"><rect x=\"" << number(left) << "\" y=\"" << number(top) << "\" width=\""
        << number(width) << "\" height=\"" << number(height) << "\" fill=\"#FFFFFF\"/>";
    if (!figure.title.empty())
        out << "<text x=\"" << number(left + width / 2) << "\" y=\"" << number(top + 20 * k)
            << "\" text-anchor=\"middle\" font-size=\"" << font(14) << "\" font-weight=\"600\">" << label(figure.title) << "</text>";
    if (!figure.table.empty()) {
        for (std::size_t row = 0; row < figure.table.size(); ++row) {
            const double y = top + (46 + 18.0 * static_cast<double>(row)) * k;
            if (y > top + height - 6) break;
            out << "<text x=\"" << number(left + 16) << "\" y=\"" << number(y) << "\" font-size=\"" << font(12) << "\">"
                << escaped(figure.table[row].first) << "</text><text x=\"" << number(left + width - 16) << "\" y=\"" << number(y)
                << "\" text-anchor=\"end\" font-size=\"" << font(12) << "\">" << escaped(figure.table[row].second) << "</text>";
        }
        out << "</g>";
        return out.str();
    }
    const auto [x0, x1, y0, y1] = exportLimits(figure, options);  // the ordinate on the value scale
    const double xLow = x0, xHigh = x1, yLow = y0, yHigh = y1;
    const auto plotted = [&](double y) { return figure.kind == "three_d" ? y : scale.forward(y); };
    const auto bar = exportColorbar(figure);
    // A right ordinate (fitted or given) takes a margin on the right; it applies to linear plots.
    const auto* right = figure.rightAxis && scale.kind == ValueScaleKind::linear && figure.kind != "three_d"
        ? &*figure.rightAxis : nullptr;
    const bool banded = right && right->leftBand && right->rightBand;
    double plotLeft = left + 70 * k, plotWidth = width - 20 - (70 + (right ? 60 : 0) + (bar ? 64 : 0)) * k;
    const double head = (figure.title.empty() ? 12 : 34) * k;
    double plotTop = top + head, plotHeight = height - head - 48 * k;
    // Legend: inside, in the first corner with no data under it; a time or spectrum plot with data
    // in every corner, or legendPlacement "top", gets one row under the title (as PlotLegend.cpp).
    const auto& placement = figure.legendPlacement;   // PlotLegend.hpp: auto, top, bottom, right, left, a corner, none
    const auto entries = placement == "none" ? std::vector<SvgLegendEntry>{} : svgLegendEntries(figure);
    double boxWidth = 0;
    for (const auto& entry : entries) boxWidth = std::max(boxWidth, 26 * k + svgTextWidth(entry.plain, 11 * k));
    const double boxHeight = (16.0 * static_cast<double>(entries.size()) + 4) * k;
    std::optional<std::pair<double, double>> corner;  // top-left of the legend box
    const auto sxAt = [&](double x, double l, double w) { return l + (x - xLow) / (xHigh - xLow) * w; };
    const auto syAt = [&](double y, double t, double h) { return t + h - (y - yLow) / (yHigh - yLow) * h; };
    bool row = !entries.empty() && placement == "top", below = !entries.empty() && placement == "bottom";
    const bool named = placement == "top-right" || placement == "top-left" || placement == "bottom-right" || placement == "bottom-left";
    if (!entries.empty() && (placement == "right" || placement == "left")) {   // a column beside the plot, which narrows for it
        const double room = boxWidth + 16 * k;
        if (placement == "right") { plotWidth -= room; corner = std::make_pair(plotLeft + plotWidth + 12 * k + (bar ? 64 * k : 0), plotTop); }
        else { corner = std::make_pair(left + 6, plotTop); plotLeft += room; plotWidth -= room; }
    } else if (!entries.empty() && named) {
        const bool r = placement.find("right") != std::string::npos, t = placement.rfind("top", 0) == 0;
        corner = std::make_pair(r ? plotLeft + plotWidth - boxWidth - 6 : plotLeft + 6, t ? plotTop + 6 : plotTop + plotHeight - boxHeight - 6);
    } else if (!entries.empty() && !row && !below) {
        const std::array<std::pair<double, double>, 4> corners{{{plotLeft + plotWidth - boxWidth - 6, plotTop + 6},
            {plotLeft + 6, plotTop + 6}, {plotLeft + plotWidth - boxWidth - 6, plotTop + plotHeight - boxHeight - 6},
            {plotLeft + 6, plotTop + plotHeight - boxHeight - 6}}};
        const bool searched = figure.kind == "time" || figure.kind == "fourier";
        for (const auto& candidate : corners) {
            bool clear = true;
            for (const auto& trace : figure.traces) {
                if (!searched || trace.heatmap) continue;
                const auto p = projectedTrace(figure, trace);
                for (std::size_t i = 0; i < p.x.size() && i < p.y.size() && clear; ++i) {
                    const double px = sxAt(p.x[i], plotLeft, plotWidth), py = syAt(plotted(p.y[i]), plotTop, plotHeight);
                    clear = !(px >= candidate.first - 4 && px <= candidate.first + boxWidth + 4
                              && py >= candidate.second - 4 && py <= candidate.second + boxHeight + 4);
                }
                if (!clear) break;
            }
            if (clear || !searched) { corner = candidate; break; }
        }
        row = !corner && placement.empty();
    }
    if (row) { plotTop += 20 * k; plotHeight -= 20 * k; }
    if (below) plotHeight -= 20 * k;
    const auto sx = [&](double x) { return sxAt(x, plotLeft, plotWidth); };
    const auto sy = [&](double y) { return syAt(y, plotTop, plotHeight); };
    out << "<rect x=\"" << number(plotLeft) << "\" y=\"" << number(plotTop) << "\" width=\"" << number(plotWidth)
        << "\" height=\"" << number(plotHeight) << "\" fill=\"none\" stroke=\"#555555\"/>";
    for (const double tick : niceTicks(x0, x1))
        out << "<line x1=\"" << number(sx(tick)) << "\" x2=\"" << number(sx(tick)) << "\" y1=\"" << number(plotTop)
            << "\" y2=\"" << number(plotTop + plotHeight) << "\" stroke=\"#E5E5E5\"/><text x=\"" << number(sx(tick))
            << "\" y=\"" << number(plotTop + plotHeight + 16 * k) << "\" text-anchor=\"middle\" font-size=\"" << font(11) << "\">"
            << number(tick) << "</text>";
    const auto ink = [&](bool onRight) { return onRight ? right ? right->color : std::string{} : figure.yColor; };
    const auto fill = [&](bool onRight) { const auto color = ink(onRight); return color.empty() ? std::string{} : "\" fill=\"" + color; };
    const auto yTick = [&](double at, const std::string& text, bool onRight) {
        out << "<line x1=\"" << number(plotLeft) << "\" x2=\"" << number(plotLeft + plotWidth) << "\" y1=\""
            << number(sy(at)) << "\" y2=\"" << number(sy(at)) << "\" stroke=\"#E5E5E5\"/><text x=\""
            << number(onRight ? plotLeft + plotWidth + 6 : plotLeft - 6) << "\" y=\"" << number(sy(at) + 4 * k)
            << "\" text-anchor=\"" << (onRight ? "start" : "end") << "\" font-size=\"" << font(11) << fill(onRight) << "\">" << text << "</text>";
    };
    const auto yTitle = [&](const std::string& text, double low, double high, bool onRight) {
        if (text.empty()) return;
        out << "<text transform=\"translate(" << number(onRight ? plotLeft + plotWidth + 52 * k : left + 16 * k) << ' '
            << number((sy(low) + sy(high)) / 2) << ") rotate(-90)\" text-anchor=\"middle\" font-size=\"" << font(12) << fill(onRight) << "\">"
            << label(text) << "</text>";
    };
    if (banded) {  // stacked axes: each band its own ticks, in its own units
        for (const double tick : niceTicks(right->leftBand->first, right->leftBand->second)) yTick(tick, number(tick), false);
        for (const double value : niceTicks((right->rightBand->first - right->offset) / right->scale,
                                            (right->rightBand->second - right->offset) / right->scale))
            yTick(right->offset + right->scale * value, number(value), true);
        yTitle(figure.yLabel, right->leftBand->first, right->leftBand->second, false);
        yTitle(right->label, right->rightBand->first, right->rightBand->second, true);
    } else {
        for (const double tick : niceTicks(y0, y1)) {
            const double value = figure.kind == "three_d" ? tick : scale.inverse(tick);
            yTick(tick, number(value), false);
        }
        if (right) for (const double value : niceTicks((y0 - right->offset) / right->scale, (y1 - right->offset) / right->scale)) {   // round in its own units
            const double at = right->offset + right->scale * value;
            out << "<line x1=\"" << number(plotLeft + plotWidth - 5) << "\" x2=\"" << number(plotLeft + plotWidth) << "\" y1=\"" << number(sy(at))
                << "\" y2=\"" << number(sy(at)) << "\" stroke=\"" << (ink(true).empty() ? "#555555" : ink(true)) << "\"/><text x=\""
                << number(plotLeft + plotWidth + 6) << "\" y=\"" << number(sy(at) + 4 * k) << "\" font-size=\"" << font(11) << fill(true) << "\">"
                << number(value) << "</text>";
        }
        yTitle(figure.yLabel, y0, y1, false);
        if (right) yTitle(right->label, y0, y1, true);
    }
    out << "<text x=\"" << number(plotLeft + plotWidth / 2) << "\" y=\"" << number(top + height - (below ? 26 * k : 10))
        << "\" text-anchor=\"middle\" font-size=\"" << font(12) << "\">" << label(figure.xLabel) << "</text>";
    if (bar) {  // colours from low (bottom) to high, right of the plot
        const double x = plotLeft + plotWidth + (10 + (right ? 60 : 0)) * k, y = plotTop + 16 * k;
        const double slice = (plotHeight - 16 * k) / static_cast<double>(bar->colors.size());
        out << "<g class=\"colorbar\">";
        for (std::size_t s = 0; s < bar->colors.size(); ++s)
            out << "<rect x=\"" << number(x) << "\" y=\"" << number(y + slice * static_cast<double>(bar->colors.size() - 1 - s))
                << "\" width=\"" << font(12) << "\" height=\"" << number(slice + 0.3) << "\" fill=\"" << bar->colors[s] << "\"/>";
        for (const auto& [fraction, tick] : bar->ticks)
            out << "<text x=\"" << number(x + 16 * k) << "\" y=\"" << number(y + (1 - fraction) * (plotHeight - 16 * k) + 4 * k)
                << "\" font-size=\"" << font(11) << "\">" << tick << "</text>";
        if (!bar->label.empty())
            out << "<text x=\"" << number(left + width - 6) << "\" y=\"" << number(plotTop + 8 * k)
                << "\" text-anchor=\"end\" font-size=\"" << font(11) << "\">" << label(bar->label) << "</text>";
        out << "</g>";
    }
    out << "<svg x=\"" << number(plotLeft) << "\" y=\"" << number(plotTop) << "\" width=\"" << number(plotWidth)
        << "\" height=\"" << number(plotHeight) << "\" viewBox=\"" << number(plotLeft) << ' ' << number(plotTop) << ' '
        << number(plotWidth) << ' ' << number(plotHeight) << "\" overflow=\"hidden\">";
    for (const auto& span : figure.spans) {  // shaded intervals under the curves
        const double low = std::clamp(span.start, xLow, xHigh), high = std::clamp(span.stop, xLow, xHigh);
        if (!(high > low)) continue;
        out << "<rect x=\"" << number(sx(low)) << "\" y=\"" << number(plotTop) << "\" width=\"" << number(sx(high) - sx(low))
            << "\" height=\"" << number(plotHeight) << "\" fill=\"" << span.color << "\" fill-opacity=\"0.14\"/>";
        if (!span.label.empty())
            out << "<text x=\"" << number((sx(low) + sx(high)) / 2) << "\" y=\"" << number(plotTop + 14 * k)
                << "\" text-anchor=\"middle\" font-size=\"" << font(11) << "\" fill=\"" << span.color << "\">" << label(span.label) << "</text>";
    }
    for (std::size_t t = 0; t < figure.traces.size(); ++t) {
        const auto& trace = figure.traces[t];
        const std::string color = exportColor(trace, t);
        if (trace.heatmap) {
            const auto cells = exportHeatmap(figure, trace);
            const auto columns = cells ? cells->xEdges.size() - 1 : 0;
            for (std::size_t cell = 0; cells && cell < cells->colors.size(); ++cell) {
                if (cells->colors[cell].empty()) continue;
                const auto r = cell / columns, c = cell % columns;
                const double xa = sx(cells->xEdges[c]), xb = sx(cells->xEdges[c + 1]);
                const double ya = sy(cells->yEdges[r]), yb = sy(cells->yEdges[r + 1]);
                out << "<rect x=\"" << number(std::min(xa, xb)) << "\" y=\"" << number(std::min(ya, yb)) << "\" width=\""
                    << number(std::abs(xb - xa) + 0.3) << "\" height=\"" << number(std::abs(yb - ya) + 0.3) << "\" fill=\""
                    << cells->colors[cell] << "\"/>";
            }
            continue;
        }
        const auto p = projectedTrace(figure, trace);
        if (trace.marker || trace.lineStyle == "markers" || trace.lineStyle == "open-markers") {
            const bool open = trace.markerShape == "open-circle" || trace.lineStyle == "open-markers";
            for (std::size_t i = 0; i < p.x.size() && i < p.y.size(); ++i) {
                const double y = plotted(p.y[i]);
                if (!std::isfinite(p.x[i]) || !std::isfinite(y)) continue;
                out << "<circle cx=\"" << number(sx(p.x[i])) << "\" cy=\"" << number(sy(y)) << "\" r=\"2.6\" "
                    << (open ? "fill=\"none\" stroke=\"" + color + "\"" : "fill=\"" + color + "\"") << "/>";
            }
        } else {
            out << "<path fill=\"none\" stroke=\"" << color << "\" stroke-width=\""
                << number(trace.lineWidthPoints > 0 ? trace.lineWidthPoints : 1.4) << "\" stroke-opacity=\""
                << number(trace.opacity) << '"' << dashes(trace.lineStyle) << " d=\"";
            bool pen = false;
            for (std::size_t i = 0; i < p.x.size() && i < p.y.size(); ++i) {
                const double y = plotted(p.y[i]);
                if (!std::isfinite(p.x[i]) || !std::isfinite(y)) { pen = false; continue; }
                out << (pen ? 'L' : 'M') << number(sx(p.x[i])) << ',' << number(sy(y)) << ' ';
                pen = true;
            }
            out << "\"/>";
        }
    }
    out << "</svg>";
    if (row || below) {  // one centred row between the title and the plot, or under the abscissa's title
        double total = 0;
        for (const auto& entry : entries) total += 44 * k + svgTextWidth(entry.plain, 11 * k);
        double x = left + std::max(8.0, (width - total + 18 * k) / 2);
        const double y = row ? plotTop - 14 * k : top + height - 8 * k;
        for (const auto& entry : entries) {
            out << svgLegendSample(entry, x, y, k) << "<text x=\"" << number(x + 24 * k) << "\" y=\""
                << number(y + 4 * k) << "\" font-size=\"" << font(11) << "\">" << label(entry.label) << "</text>";
            x += 44 * k + svgTextWidth(entry.plain, 11 * k);
        }
    } else if (corner) {
        for (std::size_t n = 0; n < entries.size(); ++n) {
            const double y = corner->second + (10 + 16.0 * static_cast<double>(n)) * k;
            out << svgLegendSample(entries[n], corner->first + 2, y, k) << "<text x=\"" << number(corner->first + 26 * k)
                << "\" y=\"" << number(y + 4 * k) << "\" font-size=\"" << font(11) << "\">" << label(entries[n].label) << "</text>";
        }
    }
    out << "</g>";
    return out.str();
}

std::string payloadSvg(const Payload& source, int page, int width, int height, const PlotExportOptions& options) {
    const auto payload = exportSelection(source, options, width, height);
    if (page < 0 || page >= pageCount(payload)) throw std::invalid_argument("Page index is out of range");
    const auto indices = pageFigures(payload, page);
    const int columns = std::max(1, std::min<int>(payload.columns, static_cast<int>(indices.size())));
    const int rows = std::max(1, static_cast<int>((indices.size() + columns - 1) / columns));
    const double cellWidth = static_cast<double>(width) / columns, cellHeight = static_cast<double>(height) / rows;
    std::ostringstream out;
    out << "<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\" width=\"" << width << "\" height=\"" << height
        << "\" viewBox=\"0 0 " << width << ' ' << height << "\" font-family=\"Segoe UI, Helvetica, Arial, sans-serif\">"
        << "<rect width=\"100%\" height=\"100%\" fill=\"#FFFFFF\"/>";
    for (std::size_t k = 0; k < indices.size(); ++k)
        out << figureSvgBody(payload.figures[indices[k]], (k % columns) * cellWidth, (k / columns) * cellHeight,
                             cellWidth, cellHeight, payload.exportTextScale(), options);
    out << "</svg>";
    return out.str();
}

}  // namespace dsl
