#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"
#include "dynsyslab_viewer/PlotInteractionModel.hpp"
#include "PlotPanelChrome.hpp"
#include "PlotLegend.hpp"
#include "PlotLegendPlan.hpp"
#include "PlotAxisBands.hpp"
#include "PlotSeries.hpp"
#include "PlotHeatmap.hpp"
#include "PlotHeatmapBands.hpp"
#include "PlotNotes.hpp"
#include "PlotColorbar.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"
#include "PlotProbeOverlay.hpp"
#include "dynsyslab_viewer/PlotGrid.hpp"
#include "PlotStateDomain.hpp"
#include "Plot3DDrawing.hpp"

#include <gdiplus.h>

#include <algorithm>
#include <array>
#include <vector>
#include <optional>
#include <cmath>
#include <limits>

#include "PlotFigureDrawing.hpp"
#include "SweepPlot.hpp"
namespace dsl {
struct Range {
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    void include(double value) {
        if (std::isfinite(value)) { low = std::min(low, value); high = std::max(high, value); }
    }
    void normalize() {
        if (!std::isfinite(low) || !std::isfinite(high)) { low = -1; high = 1; }
        if (std::abs(high - low) < 1e-14) { low -= 0.5; high += 0.5; }
        const double margin = (high - low) * 0.045;
        low -= margin; high += margin;
    }
};
void drawText(Gdiplus::Graphics& graphics, const std::wstring& value,
              const Gdiplus::RectF& area, HFONT font, COLORREF color,
              Gdiplus::StringAlignment align, Gdiplus::StringAlignment vertical) {
    HDC dc = graphics.GetHDC();
    Gdiplus::Font display(dc, font);
    graphics.ReleaseHDC(dc);
    Gdiplus::SolidBrush brush(theme::color(color));
    Gdiplus::StringFormat format;
    format.SetAlignment(align);
    format.SetLineAlignment(vertical);
    format.SetTrimming(Gdiplus::StringTrimmingEllipsisCharacter);
    graphics.DrawString(value.c_str(), -1, &display, area, &format, &brush);
}
void drawVerticalText(Gdiplus::Graphics& graphics, const std::wstring& value,
                      const Gdiplus::RectF& area, HFONT font, COLORREF color) {
    const Gdiplus::GraphicsState state = graphics.Save();
    graphics.TranslateTransform(area.X, area.GetBottom());
    graphics.RotateTransform(-90.0f);
    drawMathText(graphics, value, {0.0f, 0.0f, area.Height, area.Width}, font, color,
             Gdiplus::StringAlignmentCenter);
    graphics.Restore(state);
}
void rounded(Gdiplus::Graphics& graphics, const Gdiplus::RectF& area,
             COLORREF fillColor, COLORREF outlineColor, float radius = 10.0f) {
    Gdiplus::GraphicsPath path;
    path.AddArc(area.X, area.Y, radius, radius, 180, 90);
    path.AddArc(area.GetRight() - radius, area.Y, radius, radius, 270, 90);
    path.AddArc(area.GetRight() - radius, area.GetBottom() - radius, radius, radius, 0, 90);
    path.AddArc(area.X, area.GetBottom() - radius, radius, radius, 90, 90);
    path.CloseFigure();
    Gdiplus::SolidBrush fillBrush(theme::color(fillColor));
    Gdiplus::Pen outline(theme::color(outlineColor), 1.0f);
    graphics.FillPath(&fillBrush, &path);
    graphics.DrawPath(&outline, &path);
}
COLORREF colorRef(const std::string& encoded, std::size_t fallback) {
    const auto value = theme::plotColor(encoded, fallback);
    return RGB(value.GetR(), value.GetG(), value.GetB());
}
Gdiplus::RectF squareInside(const Gdiplus::RectF& value) {
    const float side = std::min(value.Width, value.Height);
    return {value.X + (value.Width - side) / 2.0f,
            value.Y + (value.Height - side) / 2.0f, side, side};
}

int axisExponent(double low, double high) {
    const auto magnitude = std::max(std::abs(low), std::abs(high));
    return magnitude > 0 && (magnitude >= 10000 || magnitude < .001) ? static_cast<int>(std::floor(std::log10(magnitude))) : 0;
}

// A tick's label: three digits, or as many as tell neighbouring ticks apart (89.35, 89.40 rather than 89.4 twice).
std::wstring tickText(double value, double step) {
    if (const int end = piEnd(value)) return end < 0 ? L"-\\pi" : L"\\pi";
    const double size = std::abs(value);
    const int digits = step > 0 && size > 0 ? std::clamp(int(std::floor(std::log10(size) + 1e-9) - std::floor(std::log10(step) + 1e-9)) + 1, 3, 9) : 3;
    wchar_t label[40]{};
    swprintf_s(label, L"%.*g", digits, value);
    return label;
}
double tickStep(const std::vector<double>& ticks) { return ticks.size() > 1 ? ticks[ticks.size() / 2] - ticks[ticks.size() / 2 - 1] : 0; }   // in the middle: an end may be pi

// The text around the plot, measured: what the margins hold and nothing more (pixels).
struct AxisMetrics {
    float yTicks = 0, yTitle = 0, xTicks = 0, xTitle = 0, title = 0, caption = 0, rightTicks = 0, rightTitle = 0;
    float right() const { return rightTicks > 0 ? 8.0f + rightTicks + (rightTitle > 0 ? 8.0f + rightTitle : 0.0f) : 0.0f; }
    float below() const { return 4.0f + xTicks + (xTitle > 0 ? xTitle + 6.0f : 0.0f) + 8.0f + (caption > 0 ? caption + 2.0f : 0.0f); }
};
// The right ordinate's round values across the plotted range, about as many as the left has.
std::vector<double> rightTickValues(const Figure::RightAxis& axis, double low, double high, double target) {
    const double a = (low - axis.offset) / axis.scale, b = (high - axis.offset) / axis.scale;
    return roundTicks(std::min(a, b), std::max(a, b), target);
}
AxisMetrics axisMetrics(const Figure& figure, const theme::Fonts& fonts) {
    Gdiplus::Bitmap probe(1, 1);
    Gdiplus::Graphics graphics(&probe);
    AxisMetrics m;
    const auto limits = automaticAxisLimits(figure);
    const auto scale = ordinateScale(figure);
    const int exponent = scale.kind == ValueScaleKind::linear ? axisExponent(limits.yMin, limits.yMax) : 0;
    std::vector<double> values = scale.kind == ValueScaleKind::linear ? roundTicks(limits.yMin, limits.yMax, 7.0)
                                                                      : std::vector<double>{limits.yMin, limits.yMax};
    if (values.empty()) values = {limits.yMin, limits.yMax};
    for (const double v : values) {
        const auto label = tickText(v / std::pow(10., exponent), tickStep(values) / std::pow(10., exponent));
        m.yTicks = std::max(m.yTicks, measureMathText(graphics, label, fonts.body).Width);
    }
    m.xTicks = measureMathText(graphics, L"0.5", fonts.body).Height;
    if (!figure.yLabel.empty()) m.yTitle = measureMathText(graphics, wide(scientificMathLabel(figure.yLabel)), fonts.body).Height;
    if (!figure.xLabel.empty()) m.xTitle = measureMathText(graphics, wide(scientificMathLabel(figure.xLabel)), fonts.body).Height;
    if (figure.rightAxis && figure.rightAxis->leftBand) m.rightTicks = 144 * scientificTextScale(fonts.body);   // stacked bands (PlotAxisBands.cpp)
    else if (figure.rightAxis) {
        const auto right = rightTickValues(*figure.rightAxis, limits.yMin, limits.yMax, 7.0);
        for (const double v : right) m.rightTicks = std::max(m.rightTicks, measureMathText(graphics, tickText(v, tickStep(right)), fonts.body).Width);
        if (!figure.rightAxis->label.empty()) m.rightTitle = measureMathText(graphics, wide(scientificMathLabel(figure.rightAxis->label)), fonts.body).Height;
    }
    if (!figure.caption.empty()) m.caption = measureMathText(graphics, wide(scientificMathLabel(figure.caption)), fonts.caption).Height;
    if (!redundantPlotTitle(figure)) m.title = measureMathText(graphics, wide(scientificMathLabel(figure.title)), fonts.heading).Height;
    return m;
}

// The plot's top edge below the title and a top legend, in pixels from the card's top.
float plotTopPixels(const Figure& figure, const Gdiplus::RectF& card, const theme::Fonts& fonts, const std::optional<Gdiplus::RectF>& band) {
    if (band) return band->GetBottom() - card.Y + 8.0f;
    const auto m = axisMetrics(figure, fonts);
    return m.title > 0 ? m.title + 14.0f : 10.0f;
}
// A side or bottom legend that would leave the plot less than this share of the card goes inside the plot instead.
constexpr float kLegendShare = 0.38f;
// The legend's share of the card outside the plot, in pixels: a column on the right or left, a band at the bottom.
struct LegendRoom { float right = 0, left = 0, bottom = 0; bool inside = false; };
LegendRoom legendRoom(const Figure& figure, const Gdiplus::RectF& card, float height, const theme::Fonts& fonts) {
    LegendRoom room;
    const auto spot = legendSpot(figure);
    if (!figureShowsLegend(figure) || (spot != LegendSpot::right && spot != LegendSpot::left && spot != LegendSpot::bottom)) return room;
    Gdiplus::Bitmap probe(1, 1);
    Gdiplus::Graphics graphics(&probe);
    if (spot == LegendSpot::bottom) {
        const float band = plotTopLegendHeight(graphics, figure, card.Width - 28.0f, fonts) + 8.0f;
        if (band > kLegendShare * card.Height) room.inside = true; else room.bottom = band;
        return room;
    }
    const float width = plotSideLegendWidth(graphics, figure, height, fonts) + 18.0f;
    if (width > kLegendShare * card.Width) room.inside = true;
    else (spot == LegendSpot::right ? room.right : room.left) = width;
    return room;
}
// The height a side legend may fill: from the plot's top to the card's bottom.
float sideLegendHeight(const Gdiplus::RectF& card, float top) { return card.Height - top - 8.0f; }

// The plot with margins only: no legend outside it and no square constraint.
Gdiplus::RectF bareFrame(const Figure& figure, const Gdiplus::RectF& card, const theme::Fonts& fonts) {
    const float scale = scientificTextScale(fonts.body);
    const auto m = axisMetrics(figure, fonts);
    const float top = m.title > 0 ? m.title + 14.0f : 10.0f;
    const bool banded = figure.rightAxis && figure.rightAxis->leftBand;
    const float left = banded ? 90 * scale : 10.0f + (m.yTitle > 0 ? m.yTitle + 8.0f : 0.0f) + m.yTicks + 8.0f;
    const float right = 12.0f + m.right() + plotColorbarReserve(figure) * scale;
    const float below = m.below() + plotColorbarReserveBelow(figure) * scale;
    return {card.X + left, card.Y + top, std::max(1.0f, card.Width - left - right), std::max(1.0f, card.Height - top - below)};
}
// Planned legends: explicit ones, or automatic ones when no corner of the plot is clear of data.
std::optional<LegendPlan> legendPlanFor(const Figure& figure, const Gdiplus::RectF& card, const theme::Fonts& fonts) {
    if (!figureShowsLegend(figure) || figure.kind == "krom_spectrum") return std::nullopt;
    const auto frame = bareFrame(figure, card, fonts);
    const auto spot = legendSpot(figure);
    if (figure.legends.empty() && spot == LegendSpot::automatic) {
        if (!figure.traces.empty() && figure.traces.front().heatmap && figure.kind != "spectrum") return std::nullopt;   // named by the colour bar
        const auto inside = figure.square && figure.kind != "phase" ? squareInside(frame) : frame;
        if (clearLegendCorner(figure, inside, fonts)) return std::nullopt;   // a clear corner inside
    }
    const float reserve = plotColorbarReserve(figure) * scientificTextScale(fonts.body);
    return planLegends(figure, card, frame, reserve, fonts);
}

// Margins from the measured text; the plot takes everything else.
Gdiplus::RectF plotArea(const Figure& figure, const Gdiplus::RectF& card, const theme::Fonts& fonts, bool withBand = true) {
    const float scale = scientificTextScale(fonts.body);
    if (figure.trajectoryTorus) {
        return {card.X + 1, card.Y + 1, std::max(1.0f, card.Width - 2), std::max(1.0f, card.Height - 2)};   // the frame's line
    }
    const auto band = withBand ? topLegendBand(figure, card, plotArea(figure, card, fonts, false), fonts) : std::nullopt;
    const auto m = axisMetrics(figure, fonts);
    const float top = plotTopPixels(figure, card, fonts, band);
    const bool banded = figure.rightAxis && figure.rightAxis->leftBand;
    const float left = banded ? 90 * scale : 10.0f + (m.yTitle > 0 ? m.yTitle + 8.0f : 0.0f) + m.yTicks + 8.0f;
    const float right = 12.0f + m.right() + plotColorbarReserve(figure) * scale;
    const float below = m.below() + plotColorbarReserveBelow(figure) * scale;
    // Legends outside the plot, planned for the largest plot (PlotLegendPlan.hpp).
    if (const auto plan = legendPlanFor(figure, card, fonts)) return plan->plot;
    const auto room = legendRoom(figure, card, sideLegendHeight(card, top), fonts);
    Gdiplus::RectF plot(card.X + left + room.left, card.Y + top,
        std::max(1.0f, card.Width - left - right - room.left - room.right),
        std::max(1.0f, card.Height - top - below - room.bottom));
    if (!figure.square || figure.kind == "phase") return plot;
    // A square plot in a wide card: an automatic legend beside it when it fits there, the two centred together.
    if (legendSpot(figure) == LegendSpot::automatic && figureShowsLegend(figure) && plot.Width > plot.Height) {
        Gdiplus::Bitmap probe(1, 1);
        Gdiplus::Graphics graphics(&probe);
        const float legend = plotSideLegendWidth(graphics, figure, plot.Height, fonts) + 18.0f;
        const float spare = plot.Width - plot.Height;
        if (legend <= spare) return {plot.X + (spare - legend) / 2.0f, plot.Y, plot.Height, plot.Height};
        // Otherwise a somewhat smaller square (to three quarters of the height) rather than a legend over the data.
        const float side = plot.Width - legend;
        if (side >= 0.75f * plot.Height) return {plot.X, plot.Y + (plot.Height - side) / 2.0f, side, side};
    }
    return squareInside(plot);
}


void ranges(const Figure& figure, Range& xr, Range& yr) {
    const auto limits = automaticAxisLimits(figure);
    xr = {limits.xMin, limits.xMax}; yr = {limits.yMin, limits.yMax};
}

PlotTransform renderTransform(const Figure& figure, const Gdiplus::RectF& card,
                              const std::optional<AxisLimits>& limits, const theme::Fonts& fonts) {
    const auto plot = plotArea(figure, card, fonts);
    Range xr, yr; ranges(figure, xr, yr);
    if (limits) {
        xr = {limits->xMin, limits->xMax};
        yr = {limits->yMin, limits->yMax};
    }
    return {plot.X, plot.Y, plot.Width, plot.Height,
            xr.low, xr.high, yr.low, yr.high, ordinateScale(figure)};
}

void grid(Gdiplus::Graphics& graphics, const Gdiplus::RectF& area,
          const Range& xr, const Range& yr, const Figure& figure,
          const theme::Fonts& fonts) {
    const float scale = scientificTextScale(fonts.body);
    const auto metrics = axisMetrics(figure, fonts);
    auto exponent = [](const Range& range) { return axisExponent(range.low, range.high); };
    const auto valueScale = ordinateScale(figure);
    const int xExponent = exponent(xr), yExponent = valueScale.kind == ValueScaleKind::linear ? exponent(yr) : 0;
    auto axisLabel = [](const std::string& name, int power) {
        return wide(scientificMathLabel(name) + (power
            ? "\\; \\times 10^{" + std::to_string(power) + "}" : ""));
    };
    Gdiplus::Pen gridPen(theme::color(theme::plotGrid, figure.showGrid ? 255 : 0), 1.0f);
    const COLORREF leftInk = figure.yColor.empty() ? theme::plotMuted : colorRef(figure.yColor, 0);
    const COLORREF rightInk = !figure.rightAxis || figure.rightAxis->color.empty() ? theme::plotMuted : colorRef(figure.rightAxis->color, 1);
    Gdiplus::Pen leftTick(theme::color(leftInk), 1.6f * scale), rightTick(theme::color(rightInk), 1.6f * scale);
    const auto xTick = [&](double fraction, double x, double step) {
        graphics.DrawLine(&gridPen, area.X + static_cast<float>(fraction) * area.Width, area.Y,
                          area.X + static_cast<float>(fraction) * area.Width, area.GetBottom());
        const auto label = tickText(x / std::pow(10., xExponent), step / std::pow(10., xExponent));
        // A label at the right end moves left rather than off the panel.
        const float half = measureMathText(graphics, label, fonts.body).Width / 2, at = area.X + static_cast<float>(fraction) * area.Width;
        const float centre = figure.rightAxis || plotColorbarReserve(figure) > 0 ? at : std::min(at, std::max(area.X, area.GetRight() + 10 - half));
        drawMathText(graphics, label, {centre - 38*scale,
            area.GetBottom() + 3, 76*scale, metrics.xTicks + 2}, fonts.body, theme::plotMuted,
            Gdiplus::StringAlignmentCenter);
    };
    const double first = std::ceil(xr.low), last = std::floor(xr.high);
    const bool integers = figure.integerXTicks && xr.high > xr.low && last >= first && last - first <= 1e4;
    if (integers) {  // one tick per integer, thinned to at most 12 labels that fit
        const double step = std::max(1.0, std::ceil((last - first + 1) / std::clamp(area.Width / (40.0 * scale), 1.0, 12.0)));
        for (double x = first; x <= last; x += step) xTick((x - xr.low) / (xr.high - xr.low), x, step);
    }
    const bool banded = figure.rightAxis && figure.rightAxis->leftBand;  // stacked axes: PlotAxisBands
    // Round values, as many as fit: a label needs about 80 pixels across and 44 up.
    const auto across = roundTicks(xr.low, xr.high, std::clamp(area.Width / (80.0 * scale), 2.0, 6.0));
    if (!integers) for (const double x : across) xTick((x - xr.low) / (xr.high - xr.low), x, tickStep(across));
    if (!banded && valueScale.kind == ValueScaleKind::linear) {
        const auto up = roundTicks(yr.low, yr.high, std::clamp(area.Height / (44.0 * scale), 2.0, 7.0));
        for (const double y : up) {
            const float gy = area.Y + static_cast<float>((yr.high - y) / (yr.high - yr.low)) * area.Height;
            graphics.DrawLine(&gridPen, area.X, gy, area.GetRight(), gy);
            const auto label = tickText(y / std::pow(10., yExponent), tickStep(up) / std::pow(10., yExponent));
            drawMathText(graphics, label, {area.X - metrics.yTicks - 8.0f, gy - 10*scale, metrics.yTicks + 4.0f, 20*scale}, fonts.body,
                         leftInk, Gdiplus::StringAlignmentFar);
            if (!figure.yColor.empty()) graphics.DrawLine(&leftTick, area.X, gy, area.X + 6 * scale, gy);
        }
    }
    if (!banded && figure.rightAxis) {   // round in its own units; the grid is the left ordinate's
        const auto up = rightTickValues(*figure.rightAxis, yr.low, yr.high, std::clamp(area.Height / (44.0 * scale), 2.0, 7.0));
        const double lowest = valueScale.forward(yr.low), highest = valueScale.forward(yr.high);
        for (const double v : up) {
            const double y = valueScale.forward(figure.rightAxis->offset + figure.rightAxis->scale * v);
            const float gy = area.Y + static_cast<float>((highest - y) / (highest - lowest)) * area.Height;
            graphics.DrawLine(&rightTick, area.GetRight() - 6 * scale, gy, area.GetRight(), gy);
            drawMathText(graphics, tickText(v, tickStep(up)), {area.GetRight() + 6, gy - 10*scale, metrics.rightTicks + 6, 20*scale},
                fonts.body, rightInk, Gdiplus::StringAlignmentNear);
        }
    }
    for (int index = 0; index <= 4; ++index) {
        const float fraction = static_cast<float>(index) / 4.0f;
        if (banded || valueScale.kind == ValueScaleKind::linear) continue;
        graphics.DrawLine(&gridPen, area.X, area.Y + fraction * area.Height,
                          area.GetRight(), area.Y + fraction * area.Height);
        const double y = valueScale.inverse(valueScale.forward(yr.high) - fraction *
            (valueScale.forward(yr.high) - valueScale.forward(yr.low)));
        wchar_t label[40]{};
        swprintf_s(label, L"%.3g", y / std::pow(10., yExponent));
        drawMathText(graphics, label, {area.X - metrics.yTicks - 8.0f, area.Y + fraction * area.Height - 10*scale,
            metrics.yTicks + 4.0f, 20*scale}, fonts.body, theme::plotMuted, Gdiplus::StringAlignmentFar);
    }
    const auto yTitle = axisLabel(figure.yLabel + (valueScale.kind == ValueScaleKind::linear ? "" : " [" + valueScale.name() + "]"), yExponent);
    if (!drawAxisBands(graphics, area, yr.low, yr.high, figure, fonts, valueScale, yExponent, yTitle) && figure.rightAxis)
        drawVerticalText(graphics, wide(scientificMathLabel(figure.rightAxis->label)),
            {area.GetRight() + 12 + metrics.rightTicks, area.Y, metrics.rightTitle + 4, area.Height}, fonts.body, rightInk);
    drawMathText(graphics, axisLabel(figure.xLabel, xExponent), {area.X, area.GetBottom() + metrics.xTicks + 8.0f,
        area.Width, metrics.xTitle + 6.0f}, fonts.body, theme::plotMuted, Gdiplus::StringAlignmentCenter);
    if (metrics.caption > 0) drawMathText(graphics, wide(scientificMathLabel(figure.caption)), {area.X - metrics.yTicks, area.GetBottom() + metrics.below() - metrics.caption - 4.0f,
        area.Width + 2 * metrics.yTicks, metrics.caption + 4.0f}, fonts.caption, theme::plotMuted, Gdiplus::StringAlignmentCenter);
    if (!banded) drawVerticalText(graphics, yTitle, {area.X - metrics.yTicks - 16.0f - metrics.yTitle, area.Y, metrics.yTitle + 4.0f, area.Height},
                                  fonts.body, leftInk);
}

// Overlay placement. The legend sits top right and the detail inset bottom right, and
// either moves only for a real reason: it would hide something that matters in the main
// panel, namely each trace's visible extremes or the episode the inset magnifies.
// Ordinary repetitive data under an overlay is not a reason to move it.
struct OverlayLayout { std::optional<Gdiplus::RectF> legend, inset; double cost = 0; };
OverlayLayout overlayLayout(const Figure& figure, const Gdiplus::RectF& plot, const PlotTransform& view,
                            std::optional<Gdiplus::SizeF> legendSize, std::optional<Gdiplus::SizeF> insetSize,
                            const std::optional<DetailInset>& detail) {
    auto corners = [&](float width, float height, float gap) {
        return std::array<Gdiplus::RectF, 4>{{
            {plot.GetRight() - width - gap, plot.Y + gap, width, height},                     // top right
            {plot.GetRight() - width - gap, plot.GetBottom() - height - gap, width, height},  // bottom right
            {plot.X + gap, plot.Y + gap, width, height},                                      // top left
            {plot.X + gap, plot.GetBottom() - height - gap, width, height}}};                 // bottom left
    };
    std::array<Gdiplus::RectF, 4> legendCorners{}, insetCorners{};
    if (legendSize) legendCorners = corners(legendSize->Width, legendSize->Height, 6.0f);
    if (insetSize) insetCorners = corners(insetSize->Width, insetSize->Height, 8.0f);
    // Important points, in pixels.
    std::vector<Gdiplus::PointF> important;
    const double xSpan = view.xMax - view.xMin;
    const double yLow = std::min(view.yMin, view.yMax), yHigh = std::max(view.yMin, view.yMax);
    auto pixel = [&](double x, double y) {
        return Gdiplus::PointF(static_cast<float>(view.left + view.width * (x - view.xMin) / xSpan),
                               static_cast<float>(plotPixelY(view, y)));
    };
    // The figure's highest and lowest points matter only when they are prominent: clear of
    // the extremes reached elsewhere (repetitive peaks and troughs are not a reason to move).
    constexpr int bins = 24;
    struct Extreme { double y; double x; bool set = false; };
    std::array<Extreme, bins> binMax{}, binMin{};
    for (const Trace& trace : figure.traces) {
        if (trace.heatmap || !(xSpan > 0)) continue;
        const std::size_t count = std::min(trace.x.size(), trace.y.size());
        for (std::size_t index = 0; index < count; ++index) {
            const double x = trace.x[index], y = trace.y[index];
            if (!std::isfinite(x) || !std::isfinite(y) || x < view.xMin || x > view.xMax || y < yLow || y > yHigh) continue;
            const int bin = std::clamp(static_cast<int>((x - view.xMin) / xSpan * bins), 0, bins - 1);
            if (!binMax[bin].set || y > binMax[bin].y) binMax[bin] = {y, x, true};
            if (!binMin[bin].set || y < binMin[bin].y) binMin[bin] = {y, x, true};
            if (detail && detail->transientWindow && x >= detail->xMin && x <= detail->xMax)
                important.push_back(pixel(x, y));
        }
    }
    auto prominent = [&](const std::array<Extreme, bins>& extremes, bool highest) {
        int best = -1;
        for (int bin = 0; bin < bins; ++bin)
            if (extremes[bin].set && (best < 0 || (highest ? extremes[bin].y > extremes[best].y : extremes[bin].y < extremes[best].y)))
                best = bin;
        if (best < 0) return;
        double runnerUp = std::numeric_limits<double>::quiet_NaN();
        for (int bin = 0; bin < bins; ++bin) {
            if (!extremes[bin].set || std::abs(bin - best) <= 1) continue;
            if (std::isnan(runnerUp) || (highest ? extremes[bin].y > runnerUp : extremes[bin].y < runnerUp)) runnerUp = extremes[bin].y;
        }
        if (std::isnan(runnerUp) || std::abs(extremes[best].y - runnerUp) > 0.05 * (yHigh - yLow))
            important.push_back(pixel(extremes[best].x, extremes[best].y));
    };
    prominent(binMax, true); prominent(binMin, false);
    auto hidden = [&](const Gdiplus::RectF& area) {
        double n = 0;
        for (const auto& point : important) if (area.Contains(point)) n += 1;
        return n;
    };
    OverlayLayout result;
    double best = std::numeric_limits<double>::infinity();
    for (int l = 0; l < (legendSize ? 4 : 1); ++l)
        for (int i = 0; i < (insetSize ? 4 : 1); ++i) {
            if (legendSize && insetSize && l == i) continue;
            double hides = 0, moves = 0;
            if (legendSize) { hides += hidden(legendCorners[l]); moves += l != 0; }
            if (insetSize) { hides += hidden(insetCorners[i]); moves += i != 1; }
            const double cost = hides * 1000.0 + moves;
            if (cost < best) {
                best = cost; result.cost = cost;
                result.legend.reset(); result.inset.reset();
                if (legendSize) result.legend = legendCorners[l];
                if (insetSize) result.inset = insetCorners[i];
            }
        }
    return result;
}

void inset(Gdiplus::Graphics& graphics, const Figure& figure, const std::optional<DetailInset>& resolved,
           const Gdiplus::RectF& area, const theme::Fonts& fonts) {
    if (!resolved) return;
    // Opaque: main-panel curves must not show through and read as inset data.
    Gdiplus::SolidBrush background(theme::color(theme::plotBackground));
    Gdiplus::Pen outline(theme::color(theme::accent, 190), 1.0f);
    graphics.FillRectangle(&background, area);
    graphics.DrawRectangle(&outline, area);
    // The inset is a small plot in its own right: title, gridded axes with tick labels
    // and axis titles, so its window and scale are unambiguous.
    const float s = scientificTextScale(fonts.body);
    const float left = 80 * s, bottom = 36 * s, top = 20 * s, right = 10 * s;
    const Gdiplus::RectF inner(area.X + left, area.Y + top,
        std::max(1.0f, area.Width - left - right), std::max(1.0f, area.Height - top - bottom));
    Range xr{resolved->xMin, resolved->xMax};
    Range yr{resolved->yMin, resolved->yMax};
    std::wstring heading = resolved->transientWindow ? L"detail: start-up transient"
        : resolved->automatic ? L"automatic detail" : L"detail";
    if (resolved->symmetricLog) {
        wchar_t core[64]{};
        swprintf_s(core, L"; symmetric log scale, linear within \u00b1%.3g", resolved->linearThreshold);
        heading += core;
    }
    drawText(graphics, heading, {area.X + 7, area.Y, area.Width - 14, top},
             fonts.caption, theme::accentStrong);
    auto exponent = [](const Range& range) {
        const auto magnitude = std::max(std::abs(range.low), std::abs(range.high));
        return magnitude > 0 && (magnitude >= 10000 || magnitude < .001)
            ? static_cast<int>(std::floor(std::log10(magnitude))) : 0;
    };
    ValueScale yScale = ordinateScale(figure);
    if (resolved->symmetricLog)
        yScale = ValueScale{ValueScaleKind::symmetric_log, resolved->linearThreshold, "inset", resolved->decadeWeight};
    const bool linearY = yScale.kind == ValueScaleKind::linear;
    const int xExponent = exponent(xr), yExponent = linearY ? exponent(yr) : 0;
    Gdiplus::Pen gridPen(theme::color(theme::plotGrid), 1.0f);
    Gdiplus::Pen axisPen(theme::color(theme::plotMuted, 200), 1.0f);
    wchar_t label[48]{};
    const PlotTransform insetView{inner.X, inner.Y, inner.Width, inner.Height, xr.low, xr.high, yr.low, yr.high, yScale};
    constexpr int divisions = 3;
    for (int index = 0; index <= divisions; ++index) {
        const float fraction = static_cast<float>(index) / divisions;
        const float gx = inner.X + fraction * inner.Width;
        graphics.DrawLine(&gridPen, gx, inner.Y, gx, inner.GetBottom());
        graphics.DrawLine(&axisPen, gx, inner.GetBottom(), gx, inner.GetBottom() + 3 * s);
        swprintf_s(label, L"%.3g", (xr.low + fraction * (xr.high - xr.low)) / std::pow(10., xExponent));
        drawMathText(graphics, label, {gx - 30 * s, inner.GetBottom() + 3 * s, 60 * s, 15 * s},
            fonts.caption, theme::plotMuted, Gdiplus::StringAlignmentCenter);
    }
    // Ordinate ticks: evenly spaced on a linear scale; 0 and signed decades on symmetric log.
    std::vector<std::pair<double, std::wstring>> yTicks;
    if (linearY) {
        for (int index = 0; index <= divisions; ++index) {
            const double value = yr.high - (yr.high - yr.low) * index / divisions;
            swprintf_s(label, L"%.3g", value / std::pow(10., yExponent));
            yTicks.emplace_back(value, label);
        }
    } else {
        // 0, the edges of the linear core (plain values), then decades clear of the core.
        const double reach = std::max(std::abs(yr.low), std::abs(yr.high));
        const double core = yScale.linearThreshold;
        if (yr.low <= 0 && yr.high >= 0) yTicks.emplace_back(0.0, L"0");
        swprintf_s(label, L"%.3g", core);
        if (core <= yr.high) yTicks.emplace_back(core, label);
        swprintf_s(label, L"-%.3g", core);
        if (-core >= yr.low) yTicks.emplace_back(-core, label);
        const int first = static_cast<int>(std::ceil(std::log10(std::max(5.0 * core, 1e-300))));
        const int last = static_cast<int>(std::floor(std::log10(std::max(reach, 1e-300))));
        std::vector<int> decades;
        for (int k = first; k <= last; ++k) decades.push_back(k);
        const std::size_t stride = decades.size() > 2 ? (decades.size() + 1) / 2 : 1;
        for (std::size_t n = decades.size(); n-- > 0;) {
            if ((decades.size() - 1 - n) % stride) continue;
            const int k = decades[n];
            const double magnitude = std::pow(10., k);
            const std::wstring power = L"10^{" + std::to_wstring(k) + L"}";
            if (magnitude <= yr.high) yTicks.emplace_back(magnitude, power);
            if (-magnitude >= yr.low) yTicks.emplace_back(-magnitude, L"-" + power);
        }
    }
    std::vector<float> placed;  // ticks in priority order; skip any that would crowd a placed one
    for (const auto& [value, text] : yTicks) {
        const float gy = static_cast<float>(plotPixelY(insetView, value));
        if (gy < inner.Y - 1 || gy > inner.GetBottom() + 1) continue;
        if (std::any_of(placed.begin(), placed.end(), [&](float other) { return std::abs(other - gy) < 14 * s; })) continue;
        placed.push_back(gy);
        graphics.DrawLine(&gridPen, inner.X, gy, inner.GetRight(), gy);
        graphics.DrawLine(&axisPen, inner.X - 3 * s, gy, inner.X, gy);
        drawMathText(graphics, text, {inner.X - 62 * s, gy - 8 * s, 58 * s, 16 * s},
            fonts.caption, theme::plotMuted, Gdiplus::StringAlignmentFar);
    }
    graphics.DrawRectangle(&axisPen, inner);
    auto axisTitle = [](const std::string& name, int power) {
        return wide(scientificMathLabel(name) + (power
            ? "\\; \\times 10^{" + std::to_string(power) + "}" : ""));
    };
    drawMathText(graphics, axisTitle(figure.xLabel, xExponent),
        {inner.X, inner.GetBottom() + 17 * s, inner.Width, 17 * s},
        fonts.caption, theme::plotMuted, Gdiplus::StringAlignmentCenter);
    drawVerticalText(graphics, axisTitle(figure.yLabel, yExponent),
        {area.X + 2 * s, inner.Y, 15 * s, inner.Height}, fonts.caption, theme::plotMuted);
    const Gdiplus::GraphicsState state = graphics.Save();
    graphics.SetClip(inner, Gdiplus::CombineModeIntersect);
    for (std::size_t index = 0; index < figure.traces.size(); ++index) {
        if (!resolved->traceIndices.empty() && std::find(resolved->traceIndices.begin(),
                resolved->traceIndices.end(), index) == resolved->traceIndices.end()) continue;
        drawPlotSeries(graphics, figure.traces[index], index,
            insetView);
    }
    graphics.Restore(state);
}

void figureCard(Gdiplus::Graphics& graphics, const Figure& figure,
                const Gdiplus::RectF& card, const theme::Fonts& fonts,
                const PlotTransform& transform, const Plot3DCamera* camera3D,
                Plot3DControl hovered3DControl) {
    if (figure.kind == "sweep_bifurcation") {   // the explorer-style sweep plot (SweepPlot.hpp)
        const auto automatic = automaticAxisLimits(figure);
        const bool zoomed = transform.xMin != automatic.xMin || transform.xMax != automatic.xMax
            || transform.yMin != automatic.yMin || transform.yMax != automatic.yMax;
        drawSweepFigure(graphics, figure, card, zoomed ? std::optional<AxisLimits>(AxisLimits{transform.xMin,
            transform.xMax, transform.yMin, transform.yMax}) : std::nullopt);
        return;
    }
    if (figure.subplots) {   // on the card it shares
        Gdiplus::SolidBrush paper(theme::color(theme::plotBackground));
        graphics.FillRectangle(&paper, card);
    } else if (!figure.trajectoryTorus) rounded(graphics, card, theme::plotBackground, theme::plotBorder, 13);
    // The title centred over the card, its caption (how a complex field is coloured) centred under it.
    const float textScale = scientificTextScale(fonts.body);
    (void)textScale;
    if (!redundantPlotTitle(figure))
        drawMathText(graphics, wide(scientificMathLabel(figure.title)), {card.X + 14, card.Y + 6,
            card.Width - 28, axisMetrics(figure, fonts).title + 4}, fonts.heading,
            figure.titleColor.empty() ? theme::plotText : colorRef(figure.titleColor,0), Gdiplus::StringAlignmentCenter);
    if (!figure.prose.empty()) {
        drawPlotProse(graphics, figure, card, fonts);
        return;
    }
    if (!figure.table.empty()) {
        drawPlotTable(graphics, figure, card, fonts);
        return;
    }
    const Gdiplus::RectF plot(static_cast<float>(transform.left),
        static_cast<float>(transform.top), static_cast<float>(transform.width),
        static_cast<float>(transform.height));
    if (figure.kind == "three_d") {
        const Plot3DCamera fallback;
        drawPlot3D(graphics, figure,
            {transform.left, transform.top, transform.width, transform.height},
            camera3D ? *camera3D : fallback, hovered3DControl, fonts);
        drawPlotColorbar(graphics, figure, plot, fonts);
        // Non-trajectory 3-D plots (stem plots) with several labelled series get a
        // legend. The camera controls occupy the top right and the interaction hint the
        // bottom edge, so it sits bottom right, just above the hint.
        if (figure.boxAxes3D) {
            std::size_t labelled = 0;
            for (const auto& trace : figure.traces) if (!trace.label.empty()) ++labelled;
            if (labelled >= 2) {
                const auto size = plotLegendSize(graphics, figure, plot, fonts);
                const Gdiplus::PointF origin(plot.X + plot.Width - size.Width - 8.0f,
                                             plot.Y + plot.Height - size.Height - 34.0f);
                drawPlotLegend(graphics, figure, plot, fonts, &origin);
            }
        }
        return;
    }
    Range xr{transform.xMin, transform.xMax};
    Range yr{transform.yMin, transform.yMax};
    grid(graphics, plot, xr, yr, figure, fonts); drawPlotSpans(graphics, figure, transform, fonts);
    drawStateDomains(graphics, figure, transform);
    // On phase portraits the time-colored solution stays visible over a closely tracking target.
    for (int pass = 0; pass < 3; ++pass)
        for (std::size_t index = 0; index < figure.traces.size(); ++index) {
            const Trace& trace = figure.traces[index];
            const bool coloredPhase = figure.kind == "phase" && trace.encoding == "time";
            const int layer = trace.role.rfind("phase_",0)==0 ? 0 : coloredPhase ? 2 : 1;
            if (layer != pass) continue;
            if (trace.heatmap && trace.colorBands > 0) drawBandedHeatmap(graphics, trace, transform);
            else if (trace.heatmap && scalesColorValues(figure)) drawScalarHeatmap(graphics,trace,transform,resolveValueScale(figure));
            else if (trace.heatmap) drawHeatmapCells(graphics, trace, transform);
            else drawPlotSeries(graphics, trace, index, transform, trajectoryTimeRange(figure));
            if (trace.heatmap) drawHeatmapContours(graphics, trace, transform);
        }
    drawPlotReferences(graphics, figure, transform, fonts);
    // Annotations: each label just right of and above its point, kept inside the plot. Labels that would
    // cover one another take another side of their point; an eigenvalue with no free side goes without (its panel names it).
    std::vector<Gdiplus::RectF> placed;
    if (figure.showPointLabels) for (const auto& note : figure.annotations) {
        if (!(transform.xMax > transform.xMin)) break;
        const float px = static_cast<float>(transform.left + transform.width * (note.x - transform.xMin) / (transform.xMax - transform.xMin));
        const float py = static_cast<float>(plotPixelY(transform, note.y));
        if (px < plot.X || px > plot.GetRight() || py < plot.Y || py > plot.GetBottom()) continue;
        const auto text = wide(scientificMathLabel(note.label));
        const auto size = measureMathText(graphics, text, fonts.caption);
        float x = px + 6.0f, y = py - size.Height - 1.0f;
        if (x + size.Width > plot.GetRight()) x = px - 6.0f - size.Width;
        if (y < plot.Y) y = py + 2.0f;
        const auto taken = [&](float left, float top) {
            const Gdiplus::RectF box(left, top + 0.2f * size.Height, size.Width, 0.7f * size.Height);
            return std::any_of(placed.begin(), placed.end(), [&](const auto& other) { return other.IntersectsWith(box); });
        };
        if (taken(x, y)) {
            const float left = px - 6.0f - size.Width, below = py + 2.0f;
            bool free = false;
            for (const auto& [cx, cy] : {std::pair{left, y}, std::pair{x, below}, std::pair{left, below}})
                if (cx >= plot.X && cy + size.Height <= plot.GetBottom() && !taken(cx, cy)) { x = cx; y = cy; free = true; break; }
            if (!free && (figure.kind == "krom_spectrum" || figure.kind == "spectrum")) continue;
        }
        placed.push_back({x, y + 0.2f * size.Height, size.Width, 0.7f * size.Height});
        drawMathText(graphics, text, {x, y, size.Width + 2.0f, size.Height + 2.0f}, fonts.caption, theme::plotText);
    }
    drawPlotNotes(graphics, figure, plot, fonts);
    drawPlotColorbar(graphics, figure, plot, fonts);
    const auto spot = legendSpot(figure);
    // A figure whose first curve is a heat map names it by its colour bar; an explicit placement still draws the rest, and a
    // spectrum (a pseudospectrum beneath the eigenvalues and regions) always lists them.
    const bool ordinaryLegend = figure.kind != "krom_spectrum" && figureShowsLegend(figure)
        && (figure.kind != "spectrum" || legendPlanFor(figure, card, fonts))   // never over the eigenvalues
        && (spot != LegendSpot::automatic || figure.kind == "spectrum" || (!figure.traces.empty() && !figure.traces.front().heatmap));
    const float scaleText = scientificTextScale(fonts.body);
    if (const auto plan = legendPlanFor(figure, card, fonts)) {   // planned legends outside the plot
        for (const auto& block : plan->blocks) drawLegendBlock(graphics, figure, block, fonts);
        if (const auto detail = plotDetailInset(figure)) {
            const auto layout = overlayLayout(figure, plot, transform, std::nullopt, Gdiplus::SizeF(plot.Width * 0.40f, plot.Height * 0.42f), detail);
            if (layout.inset) inset(graphics, figure, detail, *layout.inset, fonts);
        }
        return;
    }
    const bool outside = ordinaryLegend && (spot == LegendSpot::right || spot == LegendSpot::left || spot == LegendSpot::bottom)
        && !legendRoom(figure, card, sideLegendHeight(card, plotTopPixels(figure, card, fonts, std::nullopt)), fonts).inside;
    if (outside) {
        if (spot == LegendSpot::bottom) {
            const auto m = axisMetrics(figure, fonts);
            const float y = plot.GetBottom() + m.below() + plotColorbarReserveBelow(figure) * scaleText;
            drawPlotTopLegend(graphics, figure, {card.X + 14.0f, y, card.Width - 28.0f, card.GetBottom() - y}, fonts);
        } else {
            // The same height plotArea gave the legend, from the top of the space the plot was laid out in.
            const float top = plotTopPixels(figure, card, fonts, std::nullopt), height = sideLegendHeight(card, top);
            const float width = plotSideLegendWidth(graphics, figure, height, fonts);
            const float x = spot == LegendSpot::right
                ? plot.GetRight() + axisMetrics(figure, fonts).right() + plotColorbarReserve(figure) * scaleText + 14.0f
                : card.X + 10.0f;
            drawPlotSideLegend(graphics, figure, {x, card.Y + top, width, height}, fonts);
        }
        if (const auto detail = plotDetailInset(figure)) {
            const auto layout = overlayLayout(figure, plot, transform, std::nullopt, Gdiplus::SizeF(plot.Width * 0.40f, plot.Height * 0.42f), detail);
            if (layout.inset) inset(graphics, figure, detail, *layout.inset, fonts);
        }
        return;
    }
    if (ordinaryLegend && spot == LegendSpot::automatic && figure.square) {
        const float left = plot.GetRight() + plotColorbarReserve(figure) * scaleText + 16.0f, room = card.GetRight() - 10.0f - left;
        const float width = plotSideLegendWidth(graphics, figure, plot.Height, fonts);
        if (width > 0 && width <= room) {
            drawPlotSideLegend(graphics, figure, {left, plot.Y, width, plot.Height}, fonts);
            return;
        }
    }
    const auto band = ordinaryLegend ? topLegendBand(figure, card, plotArea(figure, card, fonts, false), fonts) : std::nullopt;
    if (band) drawPlotTopLegend(graphics, figure, *band, fonts);
    const Figure* legendFigure = band ? nullptr : ordinaryLegend || (figure.kind == "krom_spectrum" && spot != LegendSpot::none) ? &figure : nullptr;
    std::optional<Gdiplus::SizeF> legendSize;
    if (legendFigure) {
        const auto size = plotLegendSize(graphics, *legendFigure, plot, fonts);
        if (size.Width > 0 && size.Height > 0) legendSize = size;
    }
    const auto detail = plotDetailInset(figure);
    // Full-size inset unless only a smaller one avoids hiding something that matters.
    OverlayLayout layout = overlayLayout(figure, plot, transform, legendSize, std::nullopt, detail);
    if (detail) {
        double best = std::numeric_limits<double>::infinity();
        for (const float factor : {1.0f, 0.82f, 0.68f}) {
            const auto candidate = overlayLayout(figure, plot, transform, legendSize,
                Gdiplus::SizeF(plot.Width * 0.40f * factor, plot.Height * 0.42f * factor), detail);
            const double cost = candidate.cost + 10.0 * (1.0 - factor);
            if (cost < best) { best = cost; layout = candidate; }
        }
    }
    if (const auto clear = figure.legendPlacement.empty() && legendFigure && !detail ? clearLegendCorner(figure, plot, fonts) : std::nullopt)
        layout.legend = clear;  // automatic placement: a corner with no data under it
    if (legendFigure && legendSize && spot >= LegendSpot::topRight && spot <= LegendSpot::bottomLeft) {   // the corner asked for
        const float gap = 6.0f;
        const bool rightSide = spot == LegendSpot::topRight || spot == LegendSpot::bottomRight;
        const bool topSide = spot == LegendSpot::topRight || spot == LegendSpot::topLeft;
        layout.legend = Gdiplus::RectF(rightSide ? plot.GetRight() - legendSize->Width - gap : plot.X + gap,
                                       topSide ? plot.Y + gap : plot.GetBottom() - legendSize->Height - gap, legendSize->Width, legendSize->Height);
    }
    if (legendFigure && layout.legend) {
        const Gdiplus::PointF origin(layout.legend->X, layout.legend->Y);
        drawPlotLegend(graphics, *legendFigure, plot, fonts, &origin);
    }
    if (layout.inset) inset(graphics, figure, detail, *layout.inset, fonts);
}

}
