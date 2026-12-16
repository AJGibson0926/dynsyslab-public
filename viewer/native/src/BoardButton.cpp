#include "dynsyslab_viewer/BoardButton.hpp"

namespace dsl::boardbutton {

Gdiplus::Color ink(bool on, bool enabled) {
    return !enabled ? Gdiplus::Color(255, 0x66, 0x66, 0x66) : on ? Gdiplus::Color(255, 0x25, 0x7d, 0xe0) : Gdiplus::Color(255, 0x1a, 0x1a, 0x1a);
}

void drawFace(Gdiplus::Graphics& graphics, const Gdiplus::RectF& r, float scale, bool on) {
    const float d = 10 * scale;
    Gdiplus::GraphicsPath path;
    path.AddArc(r.X, r.Y, d, d, 180, 90);
    path.AddArc(r.GetRight() - d, r.Y, d, d, 270, 90);
    path.AddArc(r.GetRight() - d, r.GetBottom() - d, d, d, 0, 90);
    path.AddArc(r.X, r.GetBottom() - d, d, d, 90, 90);
    path.CloseFigure();
    Gdiplus::SolidBrush face(on ? Gdiplus::Color(255, 231, 243, 255) : Gdiplus::Color(255, 0xf4, 0xf4, 0xf4));
    graphics.FillPath(&face, &path);
    Gdiplus::Pen border(on ? ink(true) : Gdiplus::Color(255, 0xc2, 0xc2, 0xc2), scale);
    graphics.DrawPath(&border, &path);
}

}  // namespace dsl::boardbutton
