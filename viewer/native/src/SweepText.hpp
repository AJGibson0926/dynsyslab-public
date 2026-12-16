#pragma once
// Text of the interactive sweep plot. A label is laid out and drawn by GDI+ once, into a small image that later frames
// copy: during a pan the same numbers move, and a frame that only adds samples changes no text at all.
#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>
#include <memory>
#include <string>
#include <unordered_map>

namespace dsl {
class SweepText {
public:
    // As sweepboard::plainText and drawMathTextPixels; `upward` turns the text by 90 degrees about the area's centre.
    void plain(Gdiplus::Graphics&, const std::wstring& text, float x, float y, float pixels, const Gdiplus::Color&,
        Gdiplus::StringAlignment horizontal);
    void math(Gdiplus::Graphics&, const std::wstring& text, const Gdiplus::RectF& area, float pixels, COLORREF,
        Gdiplus::StringAlignment = Gdiplus::StringAlignmentNear, bool upward = false);
    float width(Gdiplus::Graphics&, const std::wstring& text, float pixels);   // as sweepboard::measurePlain

private:
    struct Label { std::unique_ptr<Gdiplus::Bitmap> image; float width{}, height{}; };
    const Label& label(Gdiplus::Graphics&, const std::wstring& text, float pixels, COLORREF, int kind);
    std::unordered_map<std::wstring, Label> labels_;
};
}  // namespace dsl
