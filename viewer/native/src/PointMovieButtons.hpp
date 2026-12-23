#pragma once
// The icons of the tray above the torus and the Poincare section: reset view (the bifurcation diagram's own icon), play, pause
// and a disk to save (WorkbenchPointPane.cpp).
#include <windows.h>
#include <gdiplus.h>

namespace dsl {

// An arrow turning back, in a square of 16 s at (x, y).
inline void drawResetIcon(Gdiplus::Graphics& g, const Gdiplus::Pen& pen, float x, float y, float s) {
    g.DrawArc(&pen, x + 2 * s, y + 2 * s, 12 * s, 12 * s, 210, 295);
    const Gdiplus::PointF corner[]{{x + 2 * s, y + 2 * s}, {x + 2 * s, y + 7 * s}, {x + 7 * s, y + 7 * s}};
    g.DrawLines(&pen, corner, 3);
}

enum class MovieIcon { play, pause, save, reset };

inline void drawMovieIcon(HDC target, const RECT& area, MovieIcon icon, COLORREF ink) {
    Gdiplus::Graphics g(target);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const float side = 0.5f * float(area.bottom - area.top), s = side / 16;
    g.TranslateTransform(float(area.left + area.right) / 2 - side / 2, float(area.top + area.bottom) / 2 - side / 2);
    g.ScaleTransform(s, s);
    const Gdiplus::Color color(255, GetRValue(ink), GetGValue(ink), GetBValue(ink));
    Gdiplus::SolidBrush fill(color);
    Gdiplus::Pen pen(color, 1.5f);
    pen.SetLineJoin(Gdiplus::LineJoinRound);
    if (icon == MovieIcon::reset) {
        drawResetIcon(g, pen, 0, 0, 1);
    } else if (icon == MovieIcon::play) {
        const Gdiplus::PointF triangle[]{{3, 1}, {15, 8}, {3, 15}};
        g.FillPolygon(&fill, triangle, 3);
    } else if (icon == MovieIcon::pause) {
        g.FillRectangle(&fill, 2.5f, 1.f, 4.f, 14.f);
        g.FillRectangle(&fill, 9.5f, 1.f, 4.f, 14.f);
    } else {
        const Gdiplus::PointF disk[]{{1, 1}, {12, 1}, {15, 4}, {15, 15}, {1, 15}};
        g.DrawPolygon(&pen, disk, 5);
        g.DrawRectangle(&pen, 4.f, 9.f, 8.f, 6.f);      // the label
        g.FillRectangle(&fill, 4.f, 1.f, 6.5f, 4.5f);   // the shutter
    }
}

}  // namespace dsl
