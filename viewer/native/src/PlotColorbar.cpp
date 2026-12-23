#include "PlotColorbar.hpp"

#include "DomainColor.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "PlotHeatmap.hpp"
#include "PlotHeatmapBands.hpp"
#include "PlotSeries.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotScale.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace dsl {
namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr float kReserve = 74.0f;  // bar, gap and tick labels
constexpr float kBeside = 24.0f;   // a banded bar's label, set along it

bool domainEncoded(const Trace& trace) {
    return trace.encoding == "domain-color" || trace.encoding == "slice-domain-color" || trace.encoding == "phase";
}
bool banded(const Figure& figure) {   // a contoured range: its label runs along the bar, whose ends are pointed
    return std::any_of(figure.traces.begin(), figure.traces.end(),
                       [](const auto& t) { return t.heatmap && t.colorBands > 1 && !t.categorical; });
}
// Room for the class names of a categorical map beside its bar (about 6.5 pixels a character at the caption size).
float categoryRoom(const Figure& figure) {
    std::size_t longest = 0;
    for (const auto& t : figure.traces)
        if (t.heatmap && t.categorical) for (const auto& l : t.categoryLabels) longest = std::max(longest, l.size());
    return std::max(0.0f, 6.5f * float(longest) - (kReserve - 20.0f));
}
// The colour of an argument in the map of the figure's phase trace.
Gdiplus::Color phaseColor(const Figure& figure, double phase) {
    for (const auto& trace : figure.traces) if (trace.encoding == "phase") return heatmapColor(trace, (phase + kPi) / (2 * kPi));
    return domainColor(phase);
}
std::wstring number(double value) {
    wchar_t text[32]{};
    swprintf_s(text, L"%.3g", value);
    return text;
}
}  // namespace

std::optional<PlotColorbar> plotColorbar(const Figure& figure) {
    if (!figure.colorKey) return std::nullopt;
    for (const auto& trace : figure.traces)
        if (domainEncoded(trace))
            return PlotColorbar{PlotColorbar::Kind::phase, -kPi, kPi,
                                figure.colorLabel.empty() ? std::string("\\arg") : figure.colorLabel};
    for (const auto& trace : figure.traces)
        if (trace.encoding == "time" && !trace.colorValues.empty()) {
            const auto [low, high] = trajectoryTimeRange(figure);
            return PlotColorbar{PlotColorbar::Kind::time, low, high, figure.colorLabel};
        }
    for (const auto& trace : figure.traces)
        if (trace.encoding == "surface-scalar" && trace.colorLimits && !figure.colorLabel.empty())
            return PlotColorbar{PlotColorbar::Kind::scalar, trace.colorLimits->first, trace.colorLimits->second,
                                figure.colorLabel};
    for (const auto& trace : figure.traces)
        if (trace.heatmap) {
            const auto [low, high] = heatmapColorRange(trace, scalesColorValues(figure) ? resolveValueScale(figure) : ValueScale{});
            return PlotColorbar{PlotColorbar::Kind::scalar, low, high, figure.colorLabel};
        }
    return std::nullopt;
}

float plotColorbarReserve(const Figure& figure) {
    // A spectrum keeps the room of its pseudospectrum's banded bar when that is off: the square is the same size either way.
    if (figure.kind == "spectrum") return kReserve + kBeside;
    return figure.kind != "krom_spectrum" && plotColorbar(figure) ? kReserve + (banded(figure) ? kBeside : 0.0f) + categoryRoom(figure) : 0.0f;
}
float plotColorbarReserveBelow(const Figure& figure) {
    return figure.kind == "krom_spectrum" && plotColorbar(figure) ? 62.0f : 0.0f;
}

namespace {
void drawColorbarBelow(Gdiplus::Graphics& graphics, const PlotColorbar& bar, const Gdiplus::RectF& plot,
                       const theme::Fonts& fonts) {
    const float scale = scientificTextScale(fonts.body);
    const float y = plot.GetBottom() + 62 * scale, height = 10 * scale, side = 60 * scale;
    constexpr int slices = 128;
    for (int i = 0; i < slices; ++i) {
        Gdiplus::SolidBrush brush(theme::heatColor((i + 0.5) / slices));
        graphics.FillRectangle(&brush, plot.X + plot.Width * float(i) / slices, y, plot.Width / slices + 0.5f, height);
    }
    Gdiplus::Pen outline(theme::color(theme::plotBorder), 1.0f);
    graphics.DrawRectangle(&outline, plot.X, y, plot.Width, height);
    for (const double fraction : {0.0, 1.0})
        drawMathText(graphics, number(bar.low + fraction * (bar.high - bar.low)),
                     {plot.X + plot.Width * float(fraction) - side / 2, y + height + 2 * scale, side, 18 * scale},
                     fonts.caption, theme::plotMuted, Gdiplus::StringAlignmentCenter);
    if (!bar.label.empty())
        drawMathText(graphics, wide(scientificMathLabel(bar.label)),
                     {plot.X - side, y + height + 20 * scale, plot.Width + 2 * side, 18 * scale}, fonts.caption,
                     theme::plotMuted, Gdiplus::StringAlignmentCenter);
}
}  // namespace

void drawPhaseKey(Gdiplus::Graphics& graphics, const Figure& of, const Gdiplus::RectF& area, const theme::Fonts& fonts) {
    const auto text = [&](const char* label, float x, float width, Gdiplus::StringAlignment align) {
        drawMathText(graphics, wide(scientificMathLabel(label)), {x, area.Y, width, area.Height}, fonts.caption, theme::plotMuted, align);
    };
    const float unit = area.Width / 10, left = area.X + 4 * unit, width = 3.5f * unit;
    text("\\arg\\,\\psi:", area.X, 3 * unit, Gdiplus::StringAlignmentFar);
    text("-\\pi", area.X + 3 * unit, 0.9f * unit, Gdiplus::StringAlignmentFar);
    text("\\pi", left + width + 0.1f * unit, unit, Gdiplus::StringAlignmentNear);
    constexpr int slices = 128;
    for (int i = 0; i < slices; ++i) {
        Gdiplus::SolidBrush brush(phaseColor(of, -kPi + 2 * kPi * (i + 0.5) / slices));
        graphics.FillRectangle(&brush, left + width * float(i) / slices, area.Y + 0.4f * area.Height, width / slices + 0.5f, 0.4f * area.Height);
    }
}

void drawPlotColorbar(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& plot,
                      const theme::Fonts& fonts) {
    const auto bar = plotColorbar(figure);
    if (!bar) return;
    if (figure.kind == "krom_spectrum") { drawColorbarBelow(graphics, *bar, plot, fonts); return; }
    const float scale = scientificTextScale(fonts.body);
    const float x = plot.GetRight() + 12 * scale, width = 12 * scale;
    const bool pointed = bar->kind == PlotColorbar::Kind::scalar && banded(figure);
    const float tip = pointed ? 11 * scale : 0;
    const float top = plot.Y + (pointed ? tip : 18 * scale), height = std::max(1.0f, plot.Height - (pointed ? 2 * tip : 18 * scale));
    const auto valueScale = scalesColorValues(figure) ? resolveValueScale(figure) : ValueScale{};
    const bool logScale = bar->kind == PlotColorbar::Kind::scalar && valueScale.kind != ValueScaleKind::linear;
    const double lower = logScale ? valueScale.forward(bar->low) : bar->low;
    const double upper = logScale ? valueScale.forward(bar->high) : bar->high;
    const Trace* heat = nullptr;   // the first heat map: its colour map and bands
    for (const auto& trace : figure.traces)
        if (trace.heatmap || (trace.encoding == "surface-scalar" && trace.colorLimits)) { heat = &trace; break; }
    constexpr int slices = 128;
    for (int i = 0; i < slices; ++i) {  // bottom = low, top = high
        const double fraction = (i + 0.5) / slices;
        const auto color = bar->kind == PlotColorbar::Kind::phase ? phaseColor(figure, lower + (upper - lower) * fraction)
                         : bar->kind == PlotColorbar::Kind::time ? trajectoryTimeColor(fraction)
                         : heat ? heatmapColor(*heat, fraction) : theme::heatColor(fraction);
        Gdiplus::SolidBrush brush(color);
        graphics.FillRectangle(&brush, x, top + height * (1.0f - float(i + 1) / slices), width, height / slices + 0.5f);
    }
    Gdiplus::Pen outline(theme::color(theme::plotBorder), 1.0f);
    graphics.DrawRectangle(&outline, x, top, width, height);
    if (pointed && heat) {   // values beyond the range take the end colours
        for (const bool upper : {false, true}) {
            const float edge = upper ? top : top + height, point = upper ? edge - tip : edge + tip;
            const Gdiplus::PointF end[3] = {{x, edge}, {x + width, edge}, {x + width / 2, point}};
            Gdiplus::SolidBrush brush(heatmapColor(*heat, upper ? 1.0 : 0.0));
            graphics.FillPolygon(&brush, end, 3);
            graphics.DrawLine(&outline, end[0], end[2]); graphics.DrawLine(&outline, end[1], end[2]);
        }
        const auto state = graphics.Save();
        graphics.TranslateTransform(x + (kReserve - 8) * scale, plot.GetBottom());
        graphics.RotateTransform(-90.0f);
        drawMathText(graphics, wide(scientificMathLabel(bar->label)), {0, 0, plot.Height, 22 * scale}, fonts.caption, theme::plotText, Gdiplus::StringAlignmentCenter);
        graphics.Restore(state);
    }
    const auto tick = [&](double fraction, const std::wstring& text) {
        const float y = top + height * float(1.0 - fraction);
        graphics.DrawLine(&outline, x + width, y, x + width + 3 * scale, y);
        drawMathText(graphics, text, {x + width + 5 * scale, y - 10 * scale, (kReserve + categoryRoom(figure)) * scale, 20 * scale},
                     fonts.caption, theme::plotMuted);
    };
    if (bar->kind == PlotColorbar::Kind::phase) {
        tick(0.0, wide(scientificMathLabel("-\\pi"))); tick(0.5, L"0"); tick(1.0, wide(scientificMathLabel("\\pi")));
    } else {
        const auto valueAt = [&](double fraction) {
            const double v = lower + (upper - lower) * fraction;
            return logScale ? valueScale.inverse(v) : v;
        };
        if (heat && heat->categorical && heat->colorBands > 0 && upper > lower) {   // class indices: one tick per band centre
            const int n = heat->colorBands;
            const int step = !heat->categoryLabels.empty() ? 1 : n > 24 ? 4 : n > 12 ? 2 : 1;
            for (int b = 0; b < n; b += step) {
                if (std::size_t(b) < heat->categoryLabels.size() && !heat->categoryLabels[std::size_t(b)].empty()) {
                    tick((b + 0.5) / n, wide(heat->categoryLabels[std::size_t(b)]));   // plain text: class names are not math
                    continue;
                }
                wchar_t text[16]{};
                swprintf_s(text, L"%d", int(std::lround(lower + (upper - lower) * b / std::max(1, n - 1))));
                tick((b + 0.5) / n, text);
            }
        } else if (heat && heat->colorBands > 1) {   // a banded map: a tick on every second band edge, with digits enough to tell them apart
            const double step = std::abs(upper - lower) * 2 / heat->colorBands;
            const int decimals = step > 0 ? std::clamp(int(std::ceil(-std::log10(step))) + 1, 0, 6) : 3;
            for (int k = 0; k <= heat->colorBands; k += 2) {
                wchar_t text[32]{};
                swprintf_s(text, L"%.*f", decimals, valueAt(double(k) / heat->colorBands));
                tick(double(k) / heat->colorBands, text);
            }
        }
        else for (const double fraction : {0.0, 0.5, 1.0}) tick(fraction, number(valueAt(fraction)));
    }
    if (!bar->label.empty() && !pointed)  // what the colours mean, above the bar
        drawMathText(graphics, wide(scientificMathLabel(bar->label)),
                     {x - 4 * scale, plot.Y - 4 * scale, (kReserve + 8) * scale, 20 * scale}, fonts.caption,
                     theme::plotMuted);
}

}  // namespace dsl
