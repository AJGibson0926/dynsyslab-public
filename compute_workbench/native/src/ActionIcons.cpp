#include "ActionIcons.hpp"

#include "dynsyslab_viewer/Theme.hpp"

#include <gdiplus.h>

#include <algorithm>

namespace dsl::compute {

void drawActionIcon(HDC dc, const RECT& area, ActionIcon icon, COLORREF color) {
    using namespace Gdiplus;
    Graphics graphics(dc);
    graphics.SetSmoothingMode(SmoothingModeAntiAlias);
    graphics.SetPixelOffsetMode(PixelOffsetModeHalf);
    // Drawn on a field of 24 by 24 in the middle of the button.
    const float side = static_cast<float>(std::min(area.right - area.left, area.bottom - area.top)) * 0.78f, unit = side / 24.f;
    const float left = (area.left + area.right - side) / 2.f, top = (area.top + area.bottom - side) / 2.f;
    const auto at = [&](float x, float y) { return PointF(left + x * unit, top + y * unit); };
    const Color ink = dsl::theme::color(color);
    Pen pen(ink, 1.6f * unit);
    pen.SetLineJoin(LineJoinRound);
    pen.SetStartCap(LineCapRound);
    pen.SetEndCap(LineCapRound);
    SolidBrush fill(ink);
    if (icon == ActionIcon::stop) {
        const auto corner = at(5, 5);
        graphics.FillRectangle(&fill, corner.X, corner.Y, 14 * unit, 14 * unit);
        return;
    }
    if (icon == ActionIcon::run) {
        const auto corner = at(1.5f, 3);
        graphics.DrawRectangle(&pen, corner.X, corner.Y, 21 * unit, 14.5f * unit);
        graphics.DrawLine(&pen, at(12, 17.5f), at(12, 21));
        graphics.DrawLine(&pen, at(7.5f, 21.2f), at(16.5f, 21.2f));
        const PointF curve[]{at(4.5f, 13.5f), at(8.2f, 6.6f), at(12, 11.6f), at(15.3f, 13.6f), at(19.5f, 7)};
        graphics.DrawCurve(&pen, curve, 5, 0.6f);
        return;
    }
    GraphicsPath bulb;
    const auto globe = at(4, 0.8f);
    bulb.AddArc(globe.X, globe.Y, 16 * unit, 16 * unit, 120, 300);   // open at the bottom
    bulb.AddLine(at(16, 15.7f), at(15.2f, 18));
    bulb.AddLine(at(8.8f, 18), at(8, 15.7f));
    bulb.CloseFigure();
    graphics.DrawPath(&pen, &bulb);
    graphics.DrawLine(&pen, at(9, 20.4f), at(15, 20.4f));
    graphics.DrawLine(&pen, at(10.5f, 22.8f), at(13.5f, 22.8f));
    GraphicsPath question;   // drawn, not typed: it keeps its place in the globe at every size
    question.AddBezier(at(9.6f, 7.2f), at(9.6f, 3.6f), at(14.6f, 3.6f), at(14.5f, 7));
    question.AddBezier(at(14.5f, 7), at(14.4f, 9), at(12, 8.8f), at(12, 11));
    graphics.DrawPath(&pen, &question);
    const auto dot = at(11, 12.8f);
    graphics.FillEllipse(&fill, dot.X, dot.Y, 2 * unit, 2 * unit);
}

}  // namespace dsl::compute
