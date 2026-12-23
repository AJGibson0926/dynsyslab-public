// The plots of a point board: their grid, their frames, and what is drawn in them.
#include "PointBoardState.hpp"

#include "dynsyslab_viewer/MathText.hpp"

#include <cmath>
#include <numeric>

namespace dsl::pointboard {
using theme::scalePixels;
constexpr COLORREF kPaper = RGB(255, 255, 255);

Grid geometry(HWND window, const State& state) {
    RECT area{};
    GetClientRect(window, &area);
    const int width = std::max(1L, area.right), height = std::max(1L, area.bottom);
    const auto axes = state.content.axes.size();
    const auto count = axes < 2 ? axes : axes * (axes - 1) / 2;
    const int legend = state.groups.size() > 1 && !state.content.starts ? scalePixels(window, 20) : 0;
    const auto strideWith = [&](int bar) {
        const int square = std::max(scalePixels(window, 150), height - legend - bar + scalePixels(window, 18));   // room for the y labels
        return std::min(width, std::max(square, count ? width / static_cast<int>(std::min(count, std::size_t(64))) : width));
    };
    const int stride = strideWith(0), bar = scalePixels(window, 10);
    if (count * static_cast<std::size_t>(stride) <= static_cast<std::size_t>(width)) return {width, height, stride, legend, count, 0};
    return {width, height, strideWith(bar), legend, count, bar};
}
RECT thumb(HWND window, const Grid& grid, int scroll) {
    const auto all = static_cast<double>(grid.count) * grid.stride;
    if (!grid.bar || all <= grid.width) return {};
    const int length = std::max(scalePixels(window, 28), static_cast<int>(grid.width * (grid.width / all)));
    const int left = static_cast<int>((grid.width - length) * (scroll / (all - grid.width)));
    return {left, grid.height - grid.bar + scalePixels(window, 3), left + length, grid.height - scalePixels(window, 2)};
}
Pair axesAt(std::size_t n, std::size_t index) {
    if (n == 1) return {0, 0};
    const auto firstOf = [n](std::size_t row) { return row * (2 * n - row - 1) / 2; };
    std::size_t low = 0, high = n - 1;
    while (high - low > 1) {
        const auto middle = low + (high - low) / 2;
        (firstOf(middle) <= index ? low : high) = middle;
    }
    return {low, low + 1 + index - firstOf(low)};
}
RECT tile(const Grid& grid, int scroll, std::size_t index) {
    const int x = static_cast<int>(static_cast<long long>(index) * grid.stride - scroll);
    return {x, 0, x + grid.stride, grid.height - grid.legend - grid.bar};
}
Gdiplus::RectF card(RECT cell) {
    return {cell.left + 2.f, cell.top + 2.f, std::max(1.f, cell.right - cell.left - 4.f), std::max(1.f, cell.bottom - cell.top - 4.f)};
}
std::size_t groupOf(const PointBoardContent& content, std::size_t point) {
    return point < content.groups.size() ? content.groups[point] : 0;
}
bool selected(const PointBoardContent& content, std::size_t point) {
    return content.selected.empty() || std::find(content.selected.begin(), content.selected.end(), point) != content.selected.end();
}
std::vector<std::size_t> selection(const PointBoardContent& content) {
    if (!content.selected.empty()) return content.selected;
    std::vector<std::size_t> all(content.points.size());
    std::iota(all.begin(), all.end(), std::size_t{0});
    return all;
}
static const char* groupColor(std::size_t group) {
    constexpr const char* colors[]{"#007180", "#653FAF", "#B34F18", "#2165C2", "#AA2E66", "#387323"};
    return colors[group % std::size(colors)];
}
AxisLimits limitsOf(const State& state, std::size_t index, Pair axes) {
    if (const auto found = state.views.find(index); found != state.views.end()) return found->second;
    const auto& x = state.range[axes.first];
    const auto y = axes.first == axes.second ? std::make_pair(0., 1.) : state.range[axes.second];
    return {x.first, x.second, y.first, y.second};
}
Figure frameOf(const State& state, Pair axes, const AxisLimits& limits) {
    Figure figure;
    figure.kind = "points";
    figure.xLabel = axisSymbol(state.content.axes[axes.first]);
    if (axes.first != axes.second) figure.yLabel = axisSymbol(state.content.axes[axes.second]);
    figure.legendPlacement = "none";
    figure.automaticInset = false;
    figure.square = true;
    figure.focusX = {limits.xMin, limits.xMax};
    figure.ordinateLimits = {limits.yMin, limits.yMax};
    return figure;
}
double ordinate(const std::vector<double>& point, Pair axes) { return axes.first == axes.second ? .5 : point[axes.second]; }
std::optional<std::pair<double, double>> project(const PlotTransform& plot, Pair axes, const std::vector<double>& point) {
    const double x = (point[axes.first] - plot.xMin) / (plot.xMax - plot.xMin);
    const double y = (ordinate(point, axes) - plot.yMin) / (plot.yMax - plot.yMin);
    if (!(x >= 0 && x <= 1 && y >= 0 && y <= 1)) return {};
    return std::make_pair(plot.left + x * plot.width, plot.top + (1 - y) * plot.height);
}

constexpr const char* kTargetColor = "#C62828";
// The curve as two traces: its path, and where it starts; a fixed point is a star.
static void addCurve(const State& state, Pair axes, Figure& figure) {
    const auto& curve = state.content.curve;
    if (curve.path.empty()) return;
    Trace path;
    path.color = kTargetColor;
    for (const auto& given : curve.path) {
        const auto state_ = state.motion ? state.motion->apply(given) : given;
        path.x.push_back(state_[axes.first]);
        path.y.push_back(ordinate(state_, axes));
    }
    if (curve.path.size() == 1) {
        path.marker = true; path.markerShape = "star"; path.lineStyle = "none"; path.markerScale = 1.8;
        figure.traces.push_back(std::move(path));
        return;
    }
    path.lineWidthPoints = 1.8;
    if (!curve.movable) path.lineStyle = "dash";
    Trace start;
    start.color = kTargetColor; start.marker = true; start.markerShape = "open-circle"; start.lineStyle = "none"; start.markerScale = 1.2;
    start.x = {path.x.front()}; start.y = {path.y.front()};
    figure.traces.push_back(std::move(path));
    if (curve.movable) figure.traces.push_back(std::move(start));
}

void paint(HWND window, State& state, HDC target, RECT region) {
    const auto grid = geometry(window, state);
    HDC dc = state.buffer.target(target, grid.width, grid.height);
    if (!dc) return;
    SetDCBrushColor(dc, kPaper);
    FillRect(dc, &region, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
    {
        Gdiplus::Graphics graphics(dc);
        graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        graphics.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
        graphics.SetClip(Gdiplus::Rect(region.left, region.top, region.right - region.left, region.bottom - region.top));
        const auto& content = state.content;
        if (!content.message.empty()) {
            const int inset = scalePixels(window, 15);
            drawText(graphics, content.message, {float(inset), float(inset), float(grid.width - 2 * inset), float(grid.height - 2 * inset)},
                state.fonts.body, theme::plotMuted);
        } else eachVisible(grid, state.scroll, [&](std::size_t index, RECT cell) {
            RECT damage{};
            if (!IntersectRect(&damage, &region, &cell)) return;
            const auto axes = axesAt(content.axes.size(), index);
            const auto limits = limitsOf(state, index, axes);
            auto figure = frameOf(state, axes, limits);
            const auto plot = renderTransform(figure, card(cell), limits, state.fonts);
            if (state.sketch && state.sketch->tilted() && state.sketch->tile() == index) {
                state.sketch->paint(graphics, card(cell), plot, figure, content.points, state.fonts);
                return;
            }
            if (axes.first != axes.second)   // under everything else
                state.layer.addTo(window, index, {axes.first, axes.second, limits.xMin, limits.xMax, limits.yMin, limits.yMax}, content.reference, plot, figure);
            addCurve(state, axes, figure);
            for (const auto group : state.groups) for (const bool chosen : {false, true}) {
                Trace points;
                points.marker = true;
                points.markerShape = content.starts ? "large-circle" : chosen ? "filled" : "circle";
                if (!chosen && !content.starts) points.selectionId = 0;   // drawn as a ring
                points.lineStyle = "none";
                points.color = content.starts ? "#000000" : groupColor(group);
                for (std::size_t p = 0; p < content.points.size(); ++p) {
                    if (groupOf(content, p) != group || selected(content, p) != chosen || !project(plot, axes, content.points[p])) continue;
                    points.x.push_back(content.points[p][axes.first]);
                    points.y.push_back(ordinate(content.points[p], axes));
                }
                if (!points.x.empty()) figure.traces.push_back(std::move(points));
            }
            if (state.sketch && state.sketch->tile() == index) state.sketch->addTo(figure);
            figureCard(graphics, figure, card(cell), state.fonts, plot);
        });
        if (grid.legend) {
            float x = float(scalePixels(window, 14));
            const float size = float(scalePixels(window, 8)), top = float(grid.height - grid.legend - grid.bar);
            for (const auto group : state.groups) {
                if (x + scalePixels(window, 79) > grid.width) break;
                Gdiplus::SolidBrush brush(theme::plotColor(groupColor(group), 0));
                graphics.FillEllipse(&brush, x, top + (grid.legend - size) / 2, size, size);
                drawText(graphics, L"Cluster " + std::to_wstring(group + 1),
                    {x + size + 4, top, float(scalePixels(window, 70)), float(grid.legend)}, state.fonts.caption, theme::plotText);
                x += scalePixels(window, 84);
            }
        }
        if (const auto bar = thumb(window, grid, state.scroll); !IsRectEmpty(&bar)) {
            graphics.SetSmoothingMode(Gdiplus::SmoothingModeNone);
            Gdiplus::SolidBrush track(theme::color(theme::controlBackground)), held(theme::color(state.barGrip ? theme::blue : theme::borderStrong));
            graphics.FillRectangle(&track, 0, int(bar.top), grid.width, int(bar.bottom - bar.top));
            graphics.FillRectangle(&held, int(bar.left), int(bar.top), int(bar.right - bar.left), int(bar.bottom - bar.top));
        }
    }
    state.buffer.present(target, region);
}

}  // namespace dsl::pointboard
