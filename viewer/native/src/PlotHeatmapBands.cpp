#include "PlotHeatmapBands.hpp"
#include "PlotHeatmap.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
namespace dsl {
namespace {
// viridis (van der Walt & Smith, matplotlib 2.0): perceptually uniform and readable in grey; samples at 0, 0.1, ..., 1.
constexpr std::array<std::array<int, 3>, 11> viridis{{{68, 1, 84}, {72, 36, 117}, {65, 68, 135}, {53, 95, 141}, {42, 120, 142},
    {33, 145, 140}, {34, 168, 132}, {68, 191, 112}, {122, 209, 81}, {189, 223, 38}, {253, 231, 37}}};
Gdiplus::Color viridisColor(double f) {
    f = std::clamp(f, 0.0, 1.0) * 10.0;
    const int i = std::min(9, int(f));
    const double w = f - i;
    const auto mix = [&](int k) { return BYTE(std::lround(viridis[i][k] * (1 - w) + viridis[i + 1][k] * w)); };
    return {255, mix(0), mix(1), mix(2)};
}
// twilight (Bechtold, matplotlib 3.0): cyclic, dark at 0, blue below, red above, pale at -pi and pi; 33 equal steps.
constexpr std::array<std::array<int, 3>, 33> twilight{{{226, 217, 226}, {223, 212, 214}, {216, 199, 190}, {209, 182, 163}, {204, 163, 137},
    {200, 144, 115}, {194, 124, 99}, {187, 105, 88}, {178, 86, 82}, {166, 69, 80}, {152, 53, 80}, {135, 39, 80}, {116, 30, 79}, {95, 23, 74},
    {74, 19, 66}, {58, 17, 58}, {47, 20, 54}, {56, 17, 69}, {69, 19, 92}, {81, 27, 119}, {89, 42, 143}, {93, 61, 161}, {94, 81, 173},
    {95, 100, 181}, {98, 118, 186}, {104, 135, 190}, {114, 151, 193}, {129, 166, 195}, {149, 181, 199}, {172, 194, 204}, {196, 206, 212},
    {215, 215, 221}, {226, 217, 226}}};
Gdiplus::Color twilightColor(double f) {
    f = (1.0 - std::clamp(f, 0.0, 1.0)) * 32.0;   // the table runs from +pi down to -pi
    const int i = std::min(31, int(f));
    const auto mix = [&](int k) { return BYTE(std::lround(twilight[i][k] * (1 - (f - i)) + twilight[i + 1][k] * (f - i))); };
    return {255, mix(0), mix(1), mix(2)};
}
double band(const Trace& trace, double fraction) {
    if (trace.colorBands <= 0) return fraction;
    const int n = trace.colorBands;
    return (std::min(n - 1, std::max(0, int(std::floor(fraction * n)))) + 0.5) / n;
}
// Bilinear value at (x, y) on the trace's grid; NaN outside it or next to a missing value.
double sample(const Trace& trace, int rows, int columns, double x, double y) {
    const auto& xs = trace.x; const auto& ys = trace.y;
    if (x < xs.front() || x > xs.back() || y < ys.front() || y > ys.back()) return NAN;
    const int i = std::clamp(int(std::upper_bound(xs.begin(), xs.end(), x) - xs.begin()) - 1, 0, columns - 2);
    const int j = std::clamp(int(std::upper_bound(ys.begin(), ys.end(), y) - ys.begin()) - 1, 0, rows - 2);
    const double u = (x - xs[i]) / (xs[i + 1] - xs[i]), v = (y - ys[j]) / (ys[j + 1] - ys[j]);
    const auto z = [&](int a, int b) { return trace.z[std::size_t(b) * columns + a]; };
    if (trace.categorical) return z(u < 0.5 ? i : i + 1, v < 0.5 ? j : j + 1);   // nearest cell: labels do not interpolate
    return (1 - u) * (1 - v) * z(i, j) + u * (1 - v) * z(i + 1, j) + (1 - u) * v * z(i, j + 1) + u * v * z(i + 1, j + 1);
}
// The level set of `values` (row-major on the trace's grid), marching squares; a saddle cell joins its crossings in order.
void drawLevel(Gdiplus::Graphics& graphics, const Gdiplus::Pen& pen, const Trace& trace, const std::vector<double>& values,
               int rows, int columns, double level, const PlotTransform& t) {
    const auto px = [&](double x) { return t.left + (x - t.xMin) * t.width / (t.xMax - t.xMin); };
    const auto at = [&](int a, int b) { return values[std::size_t(b) * columns + a]; };
    for (int j = 0; j + 1 < rows; ++j)
        for (int i = 0; i + 1 < columns; ++i) {
            const double corner[4] = {at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)};
            const double cx[4] = {trace.x[i], trace.x[i + 1], trace.x[i + 1], trace.x[i]};
            const double cy[4] = {trace.y[j], trace.y[j], trace.y[j + 1], trace.y[j + 1]};
            if (!std::all_of(corner, corner + 4, [](double v) { return std::isfinite(v); })) continue;
            std::vector<Gdiplus::PointF> cross;
            for (int k = 0; k < 4; ++k) {
                const int m = (k + 1) % 4;
                if ((corner[k] - level) * (corner[m] - level) < 0) {
                    const double s = (level - corner[k]) / (corner[m] - corner[k]);
                    cross.emplace_back(float(px(cx[k] + s * (cx[m] - cx[k]))), float(plotPixelY(t, cy[k] + s * (cy[m] - cy[k]))));
                }
            }
            for (std::size_t k = 0; k + 1 < cross.size(); k += 2) graphics.DrawLine(&pen, cross[k], cross[k + 1]);
        }
}
}  // namespace

void drawHeatmapContours(Gdiplus::Graphics& graphics, const Trace& trace, const PlotTransform& t) {
    if (trace.contourLevels.empty() || trace.zShape.size() < 2 || !(t.xMax > t.xMin) || !(t.yMax > t.yMin)) return;
    const int rows = trace.zShape[trace.zShape.size() - 2], columns = trace.zShape.back();
    if (rows < 2 || columns < 2 || trace.x.size() != std::size_t(columns) || trace.y.size() != std::size_t(rows)
        || trace.contourValues.size() < std::size_t(rows) * columns) return;
    const auto state = graphics.Save();
    graphics.SetClip(Gdiplus::RectF(float(t.left), float(t.top), float(t.width), float(t.height)), Gdiplus::CombineModeIntersect);
    graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const auto color = trace.contourColor.empty() ? Gdiplus::Color(220, 0, 0, 0) : theme::plotColor(trace.contourColor, 0);
    const Gdiplus::Pen pen(color, 1.1f);
    for (const double level : trace.contourLevels) drawLevel(graphics, pen, trace, trace.contourValues, rows, columns, level, t);
    graphics.Restore(state);
}

Gdiplus::Color heatmapColor(const Trace& trace, double fraction) {
    if (!std::isfinite(fraction)) return {0, 0, 0, 0};
    fraction = band(trace, std::clamp(fraction, 0.0, 1.0));
    if (trace.categorical && trace.colorBands > 0) {   // a class's own colour, when the payload gives one
        const auto k = std::size_t(std::clamp(int(fraction * trace.colorBands), 0, trace.colorBands - 1));
        if (k < trace.categoryColors.size() && !trace.categoryColors[k].empty()) return theme::plotColor(trace.categoryColors[k], k);
    }
    if (trace.colorMap == "viridis") return viridisColor(fraction);
    if (trace.colorMap == "viridis-reversed") return viridisColor(1 - fraction);
    if (trace.colorMap == "twilight") return twilightColor(fraction);
    if (trace.colorMap == "signed") {   // blue below the middle, red above, near white at it
        const double f = 2 * fraction - 1, s = std::abs(f);
        const double end[3] = {f < 0 ? 33.0 : 178.0, f < 0 ? 102.0 : 24.0, f < 0 ? 172.0 : 43.0};
        const auto mix = [&](int k) { return static_cast<BYTE>(std::lround(247 + s * (end[k] - 247))); };
        return {255, mix(0), mix(1), mix(2)};
    }
    if (trace.colorMap == "gray") {
        const auto shade = static_cast<BYTE>(std::lround(255 * fraction));
        return {255, shade, shade, shade};
    }
    return theme::heatColor(fraction);
}

void drawBandedHeatmap(Gdiplus::Graphics& graphics, const Trace& trace, const PlotTransform& t) {
    if (trace.zShape.size() < 2 || trace.x.size() < 2 || trace.y.size() < 2) return;
    const int rows = trace.zShape[trace.zShape.size() - 2], columns = trace.zShape.back();
    if (rows < 2 || columns < 2 || trace.z.size() < std::size_t(rows) * columns) return;
    if (!(t.xMax > t.xMin) || !(t.yMax > t.yMin)) return;
    const auto [low, high] = heatmapColorRange(trace);
    const auto px = [&](double x) { return t.left + (x - t.xMin) * t.width / (t.xMax - t.xMin); };
    // The trace's extent on screen, clipped to the plot; one bitmap pixel per screen pixel (at most 1200 a side).
    const double left = std::max(t.left, std::min(px(trace.x.front()), px(trace.x.back())));
    const double right = std::min(t.left + t.width, std::max(px(trace.x.front()), px(trace.x.back())));
    const double top = std::max(t.top, std::min(plotPixelY(t, trace.y.front()), plotPixelY(t, trace.y.back())));
    const double bottom = std::min(t.top + t.height, std::max(plotPixelY(t, trace.y.front()), plotPixelY(t, trace.y.back())));
    if (!(right > left) || !(bottom > top)) return;
    const int w = std::clamp(int(std::ceil(right - left)), 2, 1200), h = std::clamp(int(std::ceil(bottom - top)), 2, 1200);
    Gdiplus::Bitmap bitmap(w, h, PixelFormat32bppARGB);
    for (int r = 0; r < h; ++r)
        for (int c = 0; c < w; ++c) {
            const double sx = left + (c + 0.5) * (right - left) / w, sy = top + (r + 0.5) * (bottom - top) / h;
            const double x = t.xMin + (sx - t.left) * (t.xMax - t.xMin) / t.width;
            const double y = plotDataY(t, sy);
            const double v = sample(trace, rows, columns, x, y);
            bitmap.SetPixel(c, r, std::isfinite(v) ? heatmapColor(trace, (v - low) / (high - low)) : Gdiplus::Color(0, 0, 0, 0));
        }
    const auto state = graphics.Save();
    graphics.SetClip(Gdiplus::RectF(float(t.left), float(t.top), float(t.width), float(t.height)), Gdiplus::CombineModeIntersect);
    graphics.SetInterpolationMode(Gdiplus::InterpolationModeNearestNeighbor);
    graphics.SetPixelOffsetMode(Gdiplus::PixelOffsetModeHalf);
    graphics.DrawImage(&bitmap, Gdiplus::RectF(float(left), float(top), float(right - left), float(bottom - top)),
                       0.f, 0.f, float(w), float(h), Gdiplus::UnitPixel);
    graphics.SetPixelOffsetMode(Gdiplus::PixelOffsetModeDefault);
    // Contour lines on every second band edge (marching squares; a saddle cell joins its crossings in order).
    if (trace.colorBands > 1 && trace.contourLevels.empty() && !trace.categorical) {
        graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        Gdiplus::Pen pen(Gdiplus::Color(150, 255, 255, 255), 0.7f);
        for (int edge = 2; edge < trace.colorBands; edge += 2)
            drawLevel(graphics, pen, trace, trace.z, rows, columns, low + (high - low) * edge / trace.colorBands, t);
    }
    graphics.Restore(state);
}
}  // namespace dsl
