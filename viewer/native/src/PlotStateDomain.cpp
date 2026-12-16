#include "PlotStateDomain.hpp"

#include "dynsyslab_viewer/StateDomain.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace dsl {

double lowestPlotted(const Figure& figure, bool yAxis) {
    double low = std::numeric_limits<double>::infinity();
    for (const auto& trace : figure.traces) {
        if (trace.heatmap) continue;
        for (const double value : yAxis ? trace.y : trace.x) if (std::isfinite(value)) low = std::min(low, value);
    }
    return low;
}

void keepPhysical(const Figure& figure, AxisLimits& limits) {
    if (figure.kind == "three_d") return;
    keepPhysical(axisKind(figure.xLabel), limits.xMin, limits.xMax, lowestPlotted(figure, false), false);
    keepPhysical(axisKind(figure.yLabel), limits.yMin, limits.yMax, lowestPlotted(figure, true), false);
}

void drawStateDomains(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& t) {
    if (figure.kind == "three_d" || !(t.xMax > t.xMin) || !(t.yMax > t.yMin)) return;
    const auto x = [&](double value) { return float(t.left + (value - t.xMin) / (t.xMax - t.xMin) * t.width); };
    const auto y = [&](double value) { return float(plotPixelY(t, value)); };
    const float left = float(t.left), top = float(t.top), right = float(t.left + t.width), bottom = float(t.top + t.height);
    const auto state = graphics.Save();
    graphics.SetClip(Gdiplus::RectF(left, top, right - left, bottom - top), Gdiplus::CombineModeIntersect);
    Gdiplus::HatchBrush hatch(Gdiplus::HatchStyleWideDownwardDiagonal, theme::color(theme::danger, 150), Gdiplus::Color(28, 198, 40, 40));
    Gdiplus::Pen edge(theme::color(theme::danger, 210), 1.4f);
    Gdiplus::Pen cut(theme::color(theme::plotMuted, 210), 1.2f);
    cut.SetDashStyle(Gdiplus::DashStyleDash);
    const auto xKind = axisKind(figure.xLabel), yKind = axisKind(figure.yLabel);
    if (xKind == AxisKind::positive && t.xMin < 0) {   // r < 0 is not physical
        const float zero = std::min(right, x(0));
        graphics.FillRectangle(&hatch, left, top, zero - left, bottom - top);
        if (zero < right) graphics.DrawLine(&edge, zero, top, zero, bottom);
    }
    if (yKind == AxisKind::positive && t.yMin < 0 && t.yScale.kind == ValueScaleKind::linear) {
        const float zero = std::max(top, y(0));
        graphics.FillRectangle(&hatch, left, zero, right - left, bottom - zero);
        if (zero > top) graphics.DrawLine(&edge, left, zero, right, zero);
    }
    if (xKind == AxisKind::angle) for (const double at : branchCuts(t.xMin, t.xMax)) graphics.DrawLine(&cut, x(at), top, x(at), bottom);
    if (yKind == AxisKind::angle && t.yScale.kind == ValueScaleKind::linear)
        for (const double at : branchCuts(t.yMin, t.yMax)) graphics.DrawLine(&cut, left, y(at), right, y(at));
    graphics.Restore(state);
}

}  // namespace dsl
