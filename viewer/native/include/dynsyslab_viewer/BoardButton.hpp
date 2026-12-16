#pragma once
// The small buttons that stand beside a plot: the bifurcation board's own, and the initial-condition board's tools. One look.
#include <windows.h>
#include <objidl.h>
#include <gdiplus.h>

namespace dsl::boardbutton {

inline constexpr float kWidth = 28, kHeight = 24, kCellWidth = 30, kCellHeight = 26;   // logical pixels; a cell has the gap
[[nodiscard]] Gdiplus::Color ink(bool on, bool enabled = true);
// The face and border of a button in `area`; `scale` is the DPI over 96.
void drawFace(Gdiplus::Graphics& graphics, const Gdiplus::RectF& area, float scale, bool on);

}  // namespace dsl::boardbutton
