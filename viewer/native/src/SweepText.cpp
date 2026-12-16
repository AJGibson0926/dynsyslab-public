#include "SweepText.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "SweepBoard.hpp"
#include <cmath>

namespace dsl {
namespace {
enum Kind { plainKind, mathKind, upwardKind };
constexpr int pad = 2;   // italic letters and antialiasing reach past the measured box
}
const SweepText::Label& SweepText::label(Gdiplus::Graphics& g, const std::wstring& text, float pixels, COLORREF color, int kind) {
    auto key = std::to_wstring(kind) + L'|' + std::to_wstring(pixels) + L'|' + std::to_wstring(color) + L'|' + text;
    if (const auto found = labels_.find(key); found != labels_.end()) return found->second;
    if (labels_.size() >= 1024) labels_.clear();
    Label label;
    if (kind == plainKind) { label.width = sweepboard::measurePlain(g, text, pixels); label.height = std::ceil(1.5f * pixels); }
    else { const auto size = measureMathTextPixels(g, text, pixels); label.width = size.Width; label.height = size.Height; }
    const int width = int(std::ceil(label.width)) + 2 * pad, height = int(std::ceil(label.height)) + 2 * pad;
    label.image = std::make_unique<Gdiplus::Bitmap>(width, height, PixelFormat32bppPARGB);
    {
        Gdiplus::Graphics draw(label.image.get());
        draw.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAliasGridFit);
        if (kind == plainKind)
            sweepboard::plainText(draw, text, float(pad), height / 2.0f, pixels,
                Gdiplus::Color(255, GetRValue(color), GetGValue(color), GetBValue(color)), Gdiplus::StringAlignmentNear, Gdiplus::StringAlignmentCenter);
        else drawMathTextPixels(draw, text, {float(pad), float(pad), label.width, label.height}, pixels, color);
    }
    if (kind == upwardKind) label.image->RotateFlip(Gdiplus::Rotate270FlipNone);
    return labels_.emplace(std::move(key), std::move(label)).first->second;
}
float SweepText::width(Gdiplus::Graphics& g, const std::wstring& text, float pixels) { return label(g, text, pixels, 0, plainKind).width; }
void SweepText::plain(Gdiplus::Graphics& g, const std::wstring& text, float x, float y, float pixels, const Gdiplus::Color& color,
    Gdiplus::StringAlignment horizontal) {
    const auto& made = label(g, text, pixels, color.ToCOLORREF(), plainKind);
    const int width = int(made.image->GetWidth()), height = int(made.image->GetHeight());
    if (horizontal == Gdiplus::StringAlignmentCenter) x -= made.width / 2;
    else if (horizontal == Gdiplus::StringAlignmentFar) x -= made.width;
    g.DrawImage(made.image.get(), int(std::lround(x)) - pad, int(std::lround(y - height / 2.0f)), width, height);
}
void SweepText::math(Gdiplus::Graphics& g, const std::wstring& text, const Gdiplus::RectF& area, float pixels, COLORREF color,
    Gdiplus::StringAlignment alignment, bool upward) {
    const auto& made = label(g, text, pixels, color, upward ? upwardKind : mathKind);
    const int width = int(made.image->GetWidth()), height = int(made.image->GetHeight());
    const float x = upward || alignment == Gdiplus::StringAlignmentCenter ? area.X + (area.Width - width) / 2
        : alignment == Gdiplus::StringAlignmentFar ? area.GetRight() - width + pad : area.X - pad;
    g.DrawImage(made.image.get(), int(std::lround(x)), int(std::lround(area.Y + (area.Height - height) / 2)), width, height);
}
}  // namespace dsl
