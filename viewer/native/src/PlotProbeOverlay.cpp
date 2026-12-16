#include "PlotProbeOverlay.hpp"
#include "PlotSeries.hpp"

#include <algorithm>
#include <iomanip>
#include <sstream>

namespace dsl {
namespace {

// A right-axis trace stores plotted = offset + scale * value; the readout shows the value.
std::wstring coordinates(const Figure& figure, const CurveProbe& probe) {
    const bool right = figure.rightAxis && probe.traceIndex < figure.traces.size() && figure.traces[probe.traceIndex].rightAxis;
    const double y = right ? (probe.y - figure.rightAxis->offset) / figure.rightAxis->scale : probe.y;
    std::wostringstream text;
    text << std::setprecision(6) << L"(" << probe.x << L", " << y;
    if (probe.z) text << L", " << *probe.z;
    text << L")";
    return text.str();
}

// The coordinates as plain text beside the dot, on no backing: they cover as little of the data as text can.
void tooltip(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& transform,
             const CurveProbe& probe, const theme::Fonts& fonts) {
    HDC dc = graphics.GetHDC(); Gdiplus::Font font(dc, fonts.caption);
    graphics.ReleaseHDC(dc);
    const auto label = coordinates(figure, probe);
    Gdiplus::RectF size;
    graphics.MeasureString(label.c_str(), -1, &font, Gdiplus::PointF(0, 0), &size);
    constexpr float gap = 6.0f;
    float left = static_cast<float>(probe.pixelX) + gap;
    float top = static_cast<float>(probe.pixelY) - size.Height - 2.0f;
    const float right = static_cast<float>(transform.left + transform.width);
    const float bottom = static_cast<float>(transform.top + transform.height);
    if (left + size.Width > right) left = static_cast<float>(probe.pixelX) - size.Width - gap;
    if (top < transform.top) top = static_cast<float>(probe.pixelY) + 2.0f;
    left = std::clamp(left, static_cast<float>(transform.left), std::max(static_cast<float>(transform.left), right - size.Width));
    top = std::clamp(top, static_cast<float>(transform.top), std::max(static_cast<float>(transform.top), bottom - size.Height));
    Gdiplus::SolidBrush textBrush(theme::color(theme::plotText));
    graphics.DrawString(label.c_str(), -1, &font, Gdiplus::PointF(left, top), &textBrush);
}

}  // namespace

std::wstring probeCoordinates(const Figure& figure, const CurveProbe& probe) { return coordinates(figure, probe); }

void drawCurveProbe(Gdiplus::Graphics& graphics, const Figure& figure,
                    const PlotTransform& transform, const CurveProbe& probe,
                    bool pinned, const theme::Fonts& fonts, bool selected) {
    const auto color = probe.traceIndex < figure.traces.size()
        ? plotSeriesColor(figure.traces[probe.traceIndex], probe.traceIndex)
        : theme::color(theme::accent);
    const float x = static_cast<float>(probe.pixelX);
    const float y = static_cast<float>(probe.pixelY);
    if (pinned) {
        Gdiplus::SolidBrush halo(theme::color(theme::plotBackground, 235));
        graphics.FillEllipse(&halo, x - 6.0f, y - 6.0f, 12.0f, 12.0f);
    }
    Gdiplus::SolidBrush fill(color);
    Gdiplus::Pen ring(theme::color(pinned ? theme::plotText : theme::plotBackground), 1.4f);
    const float radius = pinned ? 4.2f : 3.5f;
    graphics.FillEllipse(&fill, x - radius, y - radius, radius * 2, radius * 2);
    graphics.DrawEllipse(&ring, x - radius, y - radius, radius * 2, radius * 2);
    if (selected) {   // Delete, or the point's own menu, removes it
        Gdiplus::Pen mark(theme::color(theme::accent), 1.6f);
        graphics.DrawEllipse(&mark, x - 7.5f, y - 7.5f, 15.0f, 15.0f);
    }
    if (pinned) tooltip(graphics, figure, transform, probe, fonts);
}

}  // namespace dsl
