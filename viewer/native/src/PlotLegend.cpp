#include "PlotLegend.hpp"

#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "PlotSeries.hpp"

#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <cmath>
#include <memory>

namespace dsl {
// An entry's sample: a dot (or ring) for points, its line otherwise.
void drawLegendSample(Gdiplus::Graphics& graphics, const Trace& entry, std::size_t index, float x, float y, float width) {
    if (entry.fillArea) {   // a filled region: a swatch
        Gdiplus::SolidBrush fill(plotSeriesColor(entry, index));
        graphics.FillRectangle(&fill, x, y - 5.0f, width, 10.0f);
        if (entry.hatched) {
            const auto ink = theme::plotColor(entry.color, index);
            const Gdiplus::Pen hatch(Gdiplus::Color(150, ink.GetR(), ink.GetG(), ink.GetB()), 0.8f);
            for (float s = 0; s + 10.0f <= width; s += 7.0f) graphics.DrawLine(&hatch, x + s, y + 5.0f, x + s + 10.0f, y - 5.0f);
        }
        return;
    }
    if (entry.marker && entry.lineStyle == "none") {
        const float r = 4.0f;
        const auto color = plotSeriesColor(entry, index);
        if (entry.markerShape == "star") {
            Gdiplus::PointF star[10]; const float cx = x + width * 0.5f;
            for (int k = 0; k < 10; ++k) {
                const double angle = -1.5707963267948966 + k * 3.141592653589793 / 5, radius = k % 2 ? 2.6 : 6.2;
                star[k] = {cx + float(radius * std::cos(angle)), y + float(radius * std::sin(angle))};
            }
            Gdiplus::SolidBrush fill(color); graphics.FillPolygon(&fill, star, 10);
        } else if (entry.markerShape == "diamond") {
            const float cx = x + width * 0.5f, s = 5.5f;
            const Gdiplus::PointF d[4] = {{cx, y - s}, {cx + s, y}, {cx, y + s}, {cx - s, y}};
            Gdiplus::SolidBrush fill(color); graphics.FillPolygon(&fill, d, 4);
        } else if (entry.markerShape == "large-cross") {
            Gdiplus::Pen stroke(color, 3.0f); const float cx = x + width * 0.5f, s = 5.0f;
            graphics.DrawLine(&stroke, cx - s, y - s, cx + s, y + s); graphics.DrawLine(&stroke, cx - s, y + s, cx + s, y - s);
        } else if (entry.markerShape == "cross") {
            Gdiplus::Pen stroke(color, 1.6f); const float cx = x + width * 0.5f;
            graphics.DrawLine(&stroke, cx - r, y - r, cx + r, y + r); graphics.DrawLine(&stroke, cx - r, y + r, cx + r, y - r);
        } else if (entry.markerShape == "open-circle") { Gdiplus::Pen ring(color, 1.6f); graphics.DrawEllipse(&ring, x + width * 0.5f - r, y - r, 2 * r, 2 * r); }
        else { Gdiplus::SolidBrush dot(color); graphics.FillEllipse(&dot, x + width * 0.5f - r, y - r, 2 * r, 2 * r); }
        return;
    }
    Gdiplus::Pen pen(plotSeriesColor(entry, index));  // the curve's own colour
    stylePlotSeriesPen(pen, entry);
    graphics.DrawLine(&pen, x, y, x + width, y);
}
namespace {
struct LegendGeometry { std::vector<std::size_t> entries;  // trace indices
    std::size_t count = 0; float rowHeight = 0, sampleWidth = 0, sampleGap = 6.0f, width = 0; };
LegendGeometry legendGeometry(Gdiplus::Graphics& graphics, const Figure& figure,
                              const Gdiplus::RectF& plot, const theme::Fonts& fonts) {
    LegendGeometry g;
    g.entries = legendTraces(figure);
    // An automatic legend inside the plot keeps to seven entries; one placed on purpose lists them all.
    g.count = legendSpot(figure) == LegendSpot::automatic ? std::min<std::size_t>(g.entries.size(), 7) : g.entries.size();
    if (!g.count) return g;
    float textWidth = 0.0f, textHeight = 0.0f;
    for (std::size_t index = 0; index < g.count; ++index) {
        const auto size = measureMathText(graphics, wide(scientificMathLabel(figure.traces[g.entries[index]].label)), fonts.caption);
        textWidth = std::max(textWidth, size.Width);
        textHeight = std::max(textHeight, size.Height);
    }
    g.rowHeight = std::max(24.0f, std::ceil(textHeight) + 8.0f);
    const bool hasTarget = std::any_of(g.entries.begin(),g.entries.begin()+g.count, [&](std::size_t i) {
        return figure.traces[i].role == "control_target" && figure.traces[i].lineStyle == "dash"; });
    g.sampleWidth = std::max(hasTarget ? 50.0f : 20.0f, g.rowHeight * 0.88f);
    g.width = std::min(plot.Width * 0.62f, g.sampleWidth + g.sampleGap + textWidth + 3.0f);
    return g;
}
}  // namespace

Gdiplus::SizeF plotLegendSize(Gdiplus::Graphics& graphics, const Figure& figure,
                              const Gdiplus::RectF& plot, const theme::Fonts& fonts) {
    const auto g = legendGeometry(graphics, figure, plot, fonts);
    return {g.width, g.rowHeight * static_cast<float>(g.count)};
}

namespace {
// One legend entry: its line sample, then its label; entries flow left to right and wrap.
struct TopLegendLayout {
    std::vector<std::size_t> entries;        // trace indices
    std::vector<float> widths;               // sample + gap + label
    std::vector<std::size_t> rowStarts;      // first entry of each row
    std::vector<float> rowWidths;
    float rowHeight = 0, sampleWidth = 0, sampleGap = 6.0f, entryGap = 26.0f;
};
TopLegendLayout topLegendLayout(Gdiplus::Graphics& graphics, const Figure& figure, float width,
                                const theme::Fonts& fonts) {
    TopLegendLayout g;
    g.entries = legendTraces(figure);
    if (g.entries.empty()) return g;
    float textHeight = 0.0f;
    std::vector<float> text;
    for (const auto entry : g.entries) {
        const auto size = measureMathText(graphics, wide(scientificMathLabel(figure.traces[entry].label)), fonts.caption);
        text.push_back(size.Width); textHeight = std::max(textHeight, size.Height);
    }
    g.rowHeight = std::max(24.0f, std::ceil(textHeight) + 8.0f);
    const bool hasTarget = std::any_of(g.entries.begin(), g.entries.end(),
        [&](std::size_t i) { return figure.traces[i].lineStyle == "dash"; });
    g.sampleWidth = std::max(!hasTarget ? 20.0f : figure.legendColumns > 0 ? 34.0f : 50.0f, g.rowHeight * 0.88f);
    for (std::size_t k = 0; k < g.entries.size(); ++k) g.widths.push_back(g.sampleWidth + g.sampleGap + text[k] + 3.0f);
    if (figure.legendColumns > 0) {   // a grid: every entry of a column as wide as the column's widest, fewer columns when they do not fit
        g.entryGap = 18.0f;
        auto columns = static_cast<std::size_t>(figure.legendColumns);
        std::vector<float> column;
        for (;; --columns) {
            column.assign(columns, 0.0f);
            for (std::size_t k = 0; k < g.entries.size(); ++k) column[k % columns] = std::max(column[k % columns], g.widths[k]);
            float total = g.entryGap * static_cast<float>(columns - 1);
            for (const float w : column) total += w;
            if (columns == 1 || total <= width) break;
        }
        for (std::size_t k = 0; k < g.entries.size(); ++k) g.widths[k] = column[k % columns];
        for (std::size_t k = 0; k < g.entries.size(); k += columns) {
            g.rowStarts.push_back(k);
            float row = 0.0f;
            for (std::size_t c = 0; c < columns && k + c < g.entries.size(); ++c) row += (c ? g.entryGap : 0.0f) + column[c];
            g.rowWidths.push_back(row);
        }
        return g;
    }
    float row = 0.0f;
    for (std::size_t k = 0; k < g.entries.size(); ++k) {
        const float next = row == 0.0f ? g.widths[k] : row + g.entryGap + g.widths[k];
        if (row == 0.0f || next > width) {
            if (row != 0.0f) g.rowWidths.push_back(row);
            g.rowStarts.push_back(k); row = g.widths[k];
        } else row = next;
    }
    g.rowWidths.push_back(row);
    return g;
}
}  // namespace

float plotTopLegendHeight(Gdiplus::Graphics& graphics, const Figure& figure, float width,
                          const theme::Fonts& fonts) {
    const auto g = topLegendLayout(graphics, figure, width, fonts);
    return g.rowHeight * static_cast<float>(g.rowStarts.size());
}

bool redundantPlotTitle(const Figure& figure) {
    return figure.title.empty() || figure.title == "Phase space" || figure.title == "Control history"
        || (figure.kind == "time" && figure.title.find(" versus time") != std::string::npos);
}

std::optional<Gdiplus::RectF> clearLegendCorner(const Figure& figure, const Gdiplus::RectF& plot,
                                                const theme::Fonts& fonts) {
    Gdiplus::Bitmap probe(1, 1);  // text measurement only
    Gdiplus::Graphics graphics(&probe);
    const auto size = plotLegendSize(graphics, figure, plot, fonts);
    if (!(size.Width > 0 && size.Height > 0)) return std::nullopt;
    const auto limits = automaticAxisLimits(figure);
    const auto valueScale = ordinateScale(figure);
    const double top = valueScale.forward(limits.yMax), span = top - valueScale.forward(limits.yMin);
    const double xSpan = limits.xMax - limits.xMin;
    const float gap = 6.0f, pad = 4.0f;  // the legend's offset from the frame, and a margin around it
    const std::array<Gdiplus::RectF, 4> corners{{
        {plot.GetRight() - size.Width - gap, plot.Y + gap, size.Width, size.Height},                       // top right
        {plot.X + gap, plot.Y + gap, size.Width, size.Height},                                             // top left
        {plot.GetRight() - size.Width - gap, plot.GetBottom() - size.Height - gap, size.Width, size.Height},  // bottom right
        {plot.X + gap, plot.GetBottom() - size.Height - gap, size.Width, size.Height}}};                   // bottom left
    for (auto corner : corners) {
        corner.Inflate(pad, pad);
        bool clear = true;
        for (const auto& trace : figure.traces) {
            if (trace.heatmap || !(xSpan > 0) || !(span != 0)) continue;
            const std::size_t count = std::min(trace.x.size(), trace.y.size());
            for (std::size_t i = 0; i < count && clear; ++i) {
                if (!std::isfinite(trace.x[i]) || !std::isfinite(trace.y[i])) continue;
                const float x = plot.X + static_cast<float>((trace.x[i] - limits.xMin) / xSpan) * plot.Width;
                const float y = plot.Y + static_cast<float>((top - valueScale.forward(trace.y[i])) / span) * plot.Height;
                clear = !corner.Contains(x, y);
            }
            if (!clear) break;
        }
        if (clear) { corner.Inflate(-pad, -pad); return corner; }
    }
    return std::nullopt;
}

// The band between the title (or the card's top edge) and the plot that holds the horizontal
// legend: always for "top"; for the automatic placement of a time or spectrum plot, only when the
// legend inside the plot (`plot`, laid out without a band) would cover data in every corner.
std::optional<Gdiplus::RectF> topLegendBand(const Figure& figure, const Gdiplus::RectF& card,
                                            const Gdiplus::RectF& plot, const theme::Fonts& fonts) {
    const auto spot = legendSpot(figure);
    const bool automatic = spot == LegendSpot::automatic;
    if (!automatic && spot != LegendSpot::top) return std::nullopt;
    // An automatic legend goes inside, in a corner with no data under it; when every corner has data, above the plot.
    if (automatic && clearLegendCorner(figure, plot, fonts)) return std::nullopt;
    const float scale = scientificTextScale(fonts.body);
    const bool redundantTitle = redundantPlotTitle(figure);
    const float width = card.Width - 28.0f;
    Gdiplus::Bitmap probe(1, 1);
    Gdiplus::Graphics graphics(&probe);
    const float height = plotTopLegendHeight(graphics, figure, width, fonts);
    if (height <= 0.0f) return std::nullopt;
    const bool caption = std::any_of(figure.traces.begin(), figure.traces.end(), [](const Trace& t) { return t.encoding == "domain-color"; });
    return Gdiplus::RectF(card.X + 14.0f, card.Y + (redundantTitle ? 8.0f : caption ? 58.0f : 40.0f) * scale, width, height);
}

LegendSpot legendSpot(const Figure& figure) {
    const auto& p = figure.legendPlacement;
    return p == "top" ? LegendSpot::top : p == "bottom" ? LegendSpot::bottom : p == "right" ? LegendSpot::right
         : p == "left" ? LegendSpot::left : p == "top-right" ? LegendSpot::topRight : p == "top-left" ? LegendSpot::topLeft
         : p == "bottom-right" ? LegendSpot::bottomRight : p == "bottom-left" ? LegendSpot::bottomLeft
         : p == "none" ? LegendSpot::none : LegendSpot::automatic;
}

bool figureShowsLegend(const Figure& figure) {
    if (legendSpot(figure) == LegendSpot::none || figure.kind == "stem" || figure.kind == "three_d") return false;
    if (figure.kind == "krom_time" && figure.traces.size() == 1) return false;
    return !legendTraces(figure).empty();
}

namespace {
struct SideLegendLayout { std::vector<std::size_t> entries; std::vector<float> textWidths, columnWidths; std::size_t rows = 0;
    float rowHeight = 0, sampleWidth = 0, sampleGap = 6.0f, columnGap = 18.0f, width = 0; };
SideLegendLayout sideLegendLayout(Gdiplus::Graphics& graphics, const Figure& figure, float height, const theme::Fonts& fonts) {
    SideLegendLayout g;
    if (!figureShowsLegend(figure)) return g;
    g.entries = legendTraces(figure);
    float textHeight = 0.0f;
    for (const auto entry : g.entries) {
        const auto size = measureMathText(graphics, wide(scientificMathLabel(figure.traces[entry].label)), fonts.caption);
        g.textWidths.push_back(size.Width); textHeight = std::max(textHeight, size.Height);
    }
    g.rowHeight = std::max(22.0f, std::ceil(textHeight) + 4.0f);
    g.sampleWidth = 30.0f;
    const auto n = g.entries.size();
    std::size_t columns = figure.legendColumns > 0 ? static_cast<std::size_t>(figure.legendColumns)
                        : std::max<std::size_t>(1, (n + std::max<std::size_t>(1, static_cast<std::size_t>(height / g.rowHeight)) - 1)
                                                   / std::max<std::size_t>(1, static_cast<std::size_t>(height / g.rowHeight)));
    columns = std::min(columns, n);
    g.rows = (n + columns - 1) / columns;
    g.columnWidths.assign(columns, 0.0f);
    for (std::size_t k = 0; k < n; ++k)
        g.columnWidths[k / g.rows] = std::max(g.columnWidths[k / g.rows], g.sampleWidth + g.sampleGap + g.textWidths[k] + 4.0f);
    for (std::size_t c = 0; c < columns; ++c) g.width += (c ? g.columnGap : 0.0f) + g.columnWidths[c];
    return g;
}
}  // namespace

float plotSideLegendWidth(Gdiplus::Graphics& graphics, const Figure& figure, float height, const theme::Fonts& fonts) {
    return sideLegendLayout(graphics, figure, height, fonts).width;
}

void drawPlotSideLegend(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& area, const theme::Fonts& fonts) {
    const auto g = sideLegendLayout(graphics, figure, area.Height, fonts);
    float x = area.X;
    for (std::size_t c = 0; c < g.columnWidths.size(); ++c) {
        for (std::size_t r = 0; r < g.rows; ++r) {
            const auto k = c * g.rows + r;
            if (k >= g.entries.size()) break;
            const float rowY = area.Y + static_cast<float>(r) * g.rowHeight, y = rowY + g.rowHeight * 0.5f;
            drawLegendSample(graphics, figure.traces[g.entries[k]], g.entries[k], x, y, g.sampleWidth);
            drawMathText(graphics, wide(scientificMathLabel(figure.traces[g.entries[k]].label)),
                {x + g.sampleWidth + g.sampleGap, rowY, g.columnWidths[c] - g.sampleWidth - g.sampleGap + 2.0f, g.rowHeight},
                fonts.caption, theme::plotText);
        }
        x += g.columnWidths[c] + g.columnGap;
    }
}

void drawPlotTopLegend(Gdiplus::Graphics& graphics, const Figure& figure,
                       const Gdiplus::RectF& band, const theme::Fonts& fonts) {
    const auto g = topLegendLayout(graphics, figure, band.Width, fonts);
    for (std::size_t row = 0; row < g.rowStarts.size(); ++row) {
        const std::size_t first = g.rowStarts[row];
        const std::size_t last = row + 1 < g.rowStarts.size() ? g.rowStarts[row + 1] : g.entries.size();
        float x = band.X + std::max(0.0f, (band.Width - g.rowWidths[row]) * 0.5f);
        const float rowY = band.Y + static_cast<float>(row) * g.rowHeight, y = rowY + g.rowHeight * 0.5f;
        for (std::size_t k = first; k < last; ++k) {
            const auto& entry = figure.traces[g.entries[k]];
            drawLegendSample(graphics, entry, g.entries[k], x, y, g.sampleWidth);
            drawMathText(graphics, wide(scientificMathLabel(entry.label)),
                {x + g.sampleWidth + g.sampleGap, rowY, g.widths[k] - g.sampleWidth - g.sampleGap + 2.0f, g.rowHeight},
                fonts.caption, theme::plotText);
            x += g.widths[k] + g.entryGap;
        }
    }
}

void drawPlotLegend(Gdiplus::Graphics& graphics, const Figure& figure,
                    const Gdiplus::RectF& plot, const theme::Fonts& fonts,
                    const Gdiplus::PointF* origin) {
    const auto g = legendGeometry(graphics, figure, plot, fonts);
    if (!g.count) return;
    const Gdiplus::RectF area(origin ? origin->X : plot.GetRight() - g.width - 6.0f,
        origin ? origin->Y : plot.Y + 6.0f, g.width, g.rowHeight * static_cast<float>(g.count));
    {   // a light backing, so the entries read over data without hiding it
        Gdiplus::SolidBrush backing(Gdiplus::Color(215, 255, 255, 255));
        graphics.FillRectangle(&backing, area.X - 5.0f, area.Y - 2.0f, area.Width + 10.0f, area.Height + 4.0f);
    }
    for (std::size_t index = 0; index < g.count; ++index) {
        const auto& entry = figure.traces[g.entries[index]];
        Gdiplus::Pen pen(plotSeriesColor(entry, g.entries[index]));  // the curve's own colour
        stylePlotSeriesPen(pen,entry);
        const float rowY = area.Y + static_cast<float>(index) * g.rowHeight;
        const float y = rowY + g.rowHeight * 0.5f;
        if (entry.encoding == "time") {
            for (int step = 0; step < 16; ++step) {
                pen.SetColor(applyPlotSeriesOpacity(trajectoryTimeColor(step / 15.),entry));
                graphics.DrawLine(&pen, area.X + g.sampleWidth * step / 16, y,
                    area.X + g.sampleWidth * (step + 1) / 16, y);
            }
        } else drawLegendSample(graphics, entry, g.entries[index], area.X, y, g.sampleWidth);
        drawMathText(graphics, wide(scientificMathLabel(entry.label)),
            {area.X + g.sampleWidth + g.sampleGap, rowY,
             area.Width - g.sampleWidth - g.sampleGap, g.rowHeight},
            fonts.caption, theme::plotText);
    }
}

}  // namespace dsl
