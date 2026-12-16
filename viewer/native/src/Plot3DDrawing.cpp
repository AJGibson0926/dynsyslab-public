#include "Plot3DDrawing.hpp"
#include "TrajectoryTorusSection.hpp"
#include "SweepBoard.hpp"

#include "DomainColor.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include "PlotFigureDrawing.hpp"
#include "PlotHeatmapBands.hpp"
#include "PlotSeries.hpp"
#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <complex>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

namespace dsl {
namespace {

struct Segment {
    Plot3DProjectedPoint first;
    Plot3DProjectedPoint second;
    std::size_t traceIndex{};
    std::size_t sampleIndex{};
    double depth{};
};

Gdiplus::PointF point(Plot3DProjectedPoint value) {
    return {static_cast<float>(value.x), static_cast<float>(value.y)};
}

std::pair<double, double> finiteRange(const std::vector<double>& values) {
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (const auto value : values) if (std::isfinite(value)) {
        low = std::min(low, value); high = std::max(high, value);
    }
    return std::isfinite(low) ? std::make_pair(low, high)
                              : std::make_pair(0.0, 1.0);
}

void drawTriad(Gdiplus::Graphics& graphics, const Plot3DCamera& camera,
               const Plot3DViewport& viewport, const theme::Fonts& fonts) {
    auto triadState = camera.state();
    triadState.panX = 0.0; triadState.panY = 0.0; triadState.zoom = 0.72;
    const Plot3DCamera triadCamera(triadState);
    const Plot3DBounds unit{{-1, -1, -1}, {1, 1, 1}};
    const Plot3DViewport area{viewport.left + 12.0,
        viewport.top + viewport.height - 88.0, 76.0, 76.0};
    const auto origin = triadCamera.project({0, 0, 0}, unit, area);
    const std::array<Plot3DPoint, 3> axes{{{0.75, 0, 0}, {0, 0.75, 0}, {0, 0, 0.75}}};
    const std::array<COLORREF, 3> colors{{theme::accentStrong, theme::blue, theme::danger}};
    const wchar_t* labels[3] = {L"x", L"y", L"z"};
    for (std::size_t index = 0; index < axes.size(); ++index) {
        const auto end = triadCamera.project(axes[index], unit, area);
        Gdiplus::Pen pen(theme::color(colors[index]), 2.2f);
        graphics.DrawLine(&pen, point(origin), point(end));
        drawMathText(graphics, labels[index],
            {static_cast<float>(end.x - 8), static_cast<float>(end.y - 10), 18, 18},
            fonts.caption, colors[index], Gdiplus::StringAlignmentCenter);
    }
}

std::wstring cameraText(const Plot3DCameraState& state) {
    std::wostringstream value;
    value << std::fixed << std::setprecision(0) << L"Az " << state.azimuthDegrees
          << L"\u00b0  El " << state.elevationDegrees << L"\u00b0  ";
    value << std::setprecision(2) << L"Zoom " << state.zoom << L"\u00d7  ";
    value << (state.projection == Plot3DProjection::perspective
        ? L"Perspective" : L"Orthographic");
    return value.str();
}

}  // namespace

// About `target` round-valued ticks (1, 2 or 5 times a power of ten) inside [low, high].
static std::vector<double> niceTicks(double low, double high, int target) {
    std::vector<double> ticks;
    if (!(high > low) || !std::isfinite(low) || !std::isfinite(high)) return ticks;
    const double raw = (high - low) / std::max(1, target);
    const double power = std::pow(10.0, std::floor(std::log10(raw)));
    double step = power;
    for (const double m : {1.0, 2.0, 5.0, 10.0}) { step = m * power; if (step >= raw) break; }
    for (double v = std::ceil(low / step) * step; v <= high + 1e-9 * step; v += step)
        ticks.push_back(std::abs(v) < 1e-12 * step ? 0.0 : v);
    return ticks;
}

static std::wstring tickText(double value) {
    wchar_t text[40]{};
    const double magnitude = std::abs(value);
    if (magnitude != 0 && (magnitude >= 1e4 || magnitude < 1e-3)) {
        const int k = static_cast<int>(std::floor(std::log10(magnitude)));
        const double mantissa = value / std::pow(10.0, k);
        if (std::abs(std::abs(mantissa) - 1.0) < 1e-9) return (value < 0 ? L"-10^{" : L"10^{") + std::to_wstring(k) + L"}";
        swprintf_s(text, L"%.2g\times10^{%d}", mantissa, k);
        return text;
    }
    swprintf_s(text, L"%.4g", value);
    return text;
}

// Centred text on a near-opaque plot-coloured backing, so labels stay readable where
// they cross stems or curves.
static void drawBackedText(Gdiplus::Graphics& graphics, const std::wstring& text, const Gdiplus::RectF& box,
                           HFONT font, COLORREF color) {
    const auto size = measureMathText(graphics, text, font);
    const COLORREF fill = theme::plotBackground;
    Gdiplus::SolidBrush backing(Gdiplus::Color(225, GetRValue(fill), GetGValue(fill), GetBValue(fill)));
    const float w = std::min(box.Width, size.Width + 6.0f), h = std::min(box.Height, size.Height + 2.0f);
    graphics.FillRectangle(&backing, box.X + (box.Width - w) / 2, box.Y + (box.Height - h) / 2, w, h);
    drawMathText(graphics, text, box, font, color, Gdiplus::StringAlignmentCenter);
}

static void drawSurfaceAnnotations(Gdiplus::Graphics& graphics, const Figure& figure,
                                   const Plot3DViewport& viewport, const Plot3DCamera& camera,
                                   const Plot3DBounds& bounds, const theme::Fonts& fonts,
                                   bool groundPass) {
    struct Mark {
        Gdiplus::PointF point;
        std::wstring label;
        COLORREF color;
    };
    std::vector<Mark> marks;
    for (const auto& source : figure.annotations) {
        if (!source.z) continue;
        const auto p = camera.project({source.x, source.y, *source.z}, bounds, viewport);
        const auto color = theme::parseColor(source.color);
        if (p.visible) marks.push_back({point(p), wide(source.label),
            source.color.empty() ? theme::danger : RGB(color.GetR(), color.GetG(), color.GetB())});
    }
    const bool dotsOnTop = !figure.traces.empty() && figure.traces.front().role == "resolvent_overview";
    if (groundPass != dotsOnTop) {
        const float radius = !dotsOnTop && std::abs(camera.state().elevationDegrees) >= 89.99
            ? 1.75f : 5.0f;
        for (const auto& mark : marks) {
            const Gdiplus::RectF dot(mark.point.X - radius, mark.point.Y - radius, 2 * radius, 2 * radius);
            Gdiplus::SolidBrush fill(theme::color(mark.color));
            Gdiplus::Pen outline(Gdiplus::Color(255, 255, 255, 255), 1.35f);
            graphics.FillEllipse(&fill, dot);
            graphics.DrawEllipse(&outline, dot);
        }
    }
    marks.erase(std::remove_if(marks.begin(), marks.end(), [](const auto& mark) {
        return mark.label.empty();
    }), marks.end());
    std::sort(marks.begin(), marks.end(), [](const auto& a, const auto& b) { return a.point.X < b.point.X; });
    const auto middle = marks.begin() + (marks.size() + 1) / 2;
    const auto drawBank = [&](auto first, auto last, bool left) {
        std::sort(first, last, [](const auto& a, const auto& b) { return a.point.Y < b.point.Y; });
        const auto count = std::distance(first, last);
        if (count == 0) return;
        const float viewportTop = static_cast<float>(viewport.top + 44);
        const float viewportBottom = static_cast<float>(viewport.top + viewport.height - 47);
        float labelHeight = 16.0f;
        for (auto mark = first; mark != last; ++mark)
            labelHeight = std::max(labelHeight, measureMathText(graphics, mark->label, fonts.caption).Height + 4.0f);
        const float step = std::clamp((viewportBottom - viewportTop) / static_cast<float>(count),
                                      8.0f, labelHeight + 4.0f);
        float y = viewportTop;
        for (auto mark = first; mark != last; ++mark) {
            const float limit = std::max(y, viewportBottom - step * static_cast<float>(std::distance(mark, last) - 1));
            y = std::clamp(mark->point.Y, y, limit);
            const float width = measureMathText(graphics, mark->label, fonts.caption).Width + 8.0f;
            const double inset = std::min(56.0, viewport.width * 0.13);
            const float x = left ? static_cast<float>(viewport.left + inset)
                : static_cast<float>(viewport.left + viewport.width - inset) - width;
            const Gdiplus::RectF label(x, y - labelHeight / 2, width, labelHeight);
            if (groundPass) {
                Gdiplus::Pen leader(theme::color(mark->color, 163), 0.9f);
                graphics.DrawLine(&leader, mark->point, Gdiplus::PointF{left ? label.GetRight() : label.X, y});
            } else {
                drawBackedText(graphics, mark->label, label, fonts.caption, mark->color);
            }
            y += step;
        }
    };
    drawBank(marks.begin(), middle, true);
    drawBank(middle, marks.end(), false);
}

static void drawGroundGuides(Gdiplus::Graphics& graphics, const Figure& figure,
                             const Plot3DCamera& camera, const Plot3DBounds& bounds,
                             const Plot3DViewport& viewport) {
    for (const auto& trace : figure.traces) {
        if (trace.role != "resolvent_ground") continue;
        Gdiplus::Pen pen(theme::parseColor(trace.color), 1.9f);
        pen.SetDashStyle(Gdiplus::DashStyleDash);
        std::vector<Gdiplus::PointF> arc;
        const auto flush = [&] {
            if (arc.size() > 1) graphics.DrawLines(&pen, arc.data(), static_cast<INT>(arc.size()));
            arc.clear();
        };
        for (std::size_t k = 0; k < trace.x.size(); ++k) {
            const auto projected = camera.project({trace.x[k], trace.y[k], trace.z[k]}, bounds, viewport);
            if (projected.visible) arc.push_back(point(projected));
            else flush();
        }
        flush();
    }
}

// Tick marks and labels along one box axis through `start` (data coordinates; the
// `axis` component varies). Labels sit on the side away from the box centre; height
// ticks point sideways. Ticks within 22 px of `skipNear` (a corner another axis
// already labels) are left out.
static void drawAxisTicks(Gdiplus::Graphics& graphics, const Plot3DCamera& camera, const Plot3DBounds& bounds,
                   const Plot3DViewport& viewport, Plot3DPoint start, int axis,
                   const std::vector<std::pair<double, std::wstring>>& ticks, COLORREF color,
                   const theme::Fonts& fonts, const Plot3DPoint* skipNear = nullptr) {
    const Plot3DPoint centre{(bounds.minimum.x + bounds.maximum.x) / 2, (bounds.minimum.y + bounds.maximum.y) / 2,
                             (bounds.minimum.z + bounds.maximum.z) / 2};
    const auto mid = camera.project(centre, bounds, viewport);
    Gdiplus::Pen pen(theme::color(color), 1.2f);
    const auto origin = camera.project(skipNear ? *skipNear : start, bounds, viewport);
    float lastX = -1e9f, lastY = -1e9f;
    for (const auto& [value, text] : ticks) {
        Plot3DPoint p = start;
        (axis == 0 ? p.x : axis == 1 ? p.y : p.z) = value;
        const auto at = camera.project(p, bounds, viewport);
        if (!at.visible) continue;
        if (skipNear && std::hypot(at.x - origin.x, at.y - origin.y) < 22) continue;
        double dx = at.x - mid.x, dy = at.y - mid.y;
        if (axis == 2) { dx = at.x <= mid.x ? -1 : 1; dy = 0; }   // height ticks point sideways
        const double length = std::max(1e-9, std::hypot(dx, dy));
        dx /= length; dy /= length;
        const float tx = static_cast<float>(at.x + 6 * dx), ty = static_cast<float>(at.y + 6 * dy);
        if (std::hypot(tx - lastX, ty - lastY) < 26) continue;   // keep labels apart
        lastX = tx; lastY = ty;
        graphics.DrawLine(&pen, static_cast<float>(at.x), static_cast<float>(at.y), tx, ty);
        const float lx = static_cast<float>(at.x + 26 * dx), ly = static_cast<float>(at.y + 16 * dy);
        drawBackedText(graphics, text, {lx - 40, ly - 10, 80, 20}, fonts.caption, theme::plotMuted);
    }
}

void drawPlot3DOrientation(Gdiplus::Graphics& g, const Plot3DViewport& viewport,
    const Plot3DCamera& camera, float scale, Plot3DControl highlighted) {
    const auto controls = plot3DOrientationControls(viewport, scale);
    if (controls.front().control == Plot3DControl::none) return;
    auto state = camera.state();
    state.panX = state.panY = 0.0;
    state.zoom = state.xScale = state.yScale = state.zScale = 1.0;
    state.projection = Plot3DProjection::orthographic;
    const Plot3DCamera direction(state);
    const Plot3DBounds cube{{-1,-1,-1},{1,1,1}};
    const Plot3DViewport icon{controls.front().left + 11*scale, viewport.top + 4*scale, 60*scale, 60*scale};
    const auto project = [&](Plot3DPoint value) { return point(direction.project(value, cube, icon)); };
    const auto origin = project({0,0,0});
    const std::array<Plot3DPoint, 3> axes{{{1,0,0},{0,1,0},{0,0,1}}};
    const std::array<Gdiplus::Color, 4> colors{Gdiplus::Color(255,171,57,66), Gdiplus::Color(255,34,115,77),
        Gdiplus::Color(255,51,100,164), Gdiplus::Color(255,63,80,103)};
    const std::array<const wchar_t*, 4> labels{L"X", L"Y", L"Z", L"\u2302"};
    const auto saved = g.Save();
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    Gdiplus::SolidBrush centre(Gdiplus::Color(255,83,94,108));
    g.FillEllipse(&centre, origin.X-2*scale, origin.Y-2*scale, 4*scale, 4*scale);
    for (int i = 0; i < 3; ++i) {
        const auto tip = project(axes[i]);
        Gdiplus::Pen arm(colors[i], 1.6f*scale);
        Gdiplus::SolidBrush end(colors[i]);
        g.DrawLine(&arm, origin, tip);
        g.FillEllipse(&end, tip.X-2.6f*scale, tip.Y-2.6f*scale, 5.2f*scale, 5.2f*scale);
    }
    for (std::size_t i = 0; i < controls.size(); ++i) {
        const auto& control = controls[i];
        const Gdiplus::RectF box(float(control.left), float(control.top), float(control.width), float(control.height));
        Gdiplus::SolidBrush fill(Gdiplus::Color(250,247,249,252));
        Gdiplus::Pen border(highlighted == control.control ? colors[i] : Gdiplus::Color(255,211,218,227), scale);
        g.FillEllipse(&fill, box);
        g.DrawEllipse(&border, box);
        sweepboard::plainText(g, labels[i], box.X+box.Width/2, box.Y+box.Height/2,
            12*scale, colors[i], Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
    g.Restore(saved);
}

namespace {
void drawTrajectoryTorus(Gdiplus::Graphics& g, const Figure& figure, const Plot3DViewport& viewport,
    const Plot3DCamera& camera, Plot3DControl hovered) {
    const auto& torus = *figure.trajectoryTorus;
    const auto bounds = plot3DBounds(figure);
    const auto projection = [&](Plot3DPoint value) { return camera.project(value, bounds, viewport); };
    const auto project = [&](Plot3DPoint value) { return point(projection(value)); };
    const Gdiplus::RectF clip(float(viewport.left), float(viewport.top), float(viewport.width), float(viewport.height));
    const auto saved = g.Save();
    g.SetClip(clip, Gdiplus::CombineModeIntersect);
    Gdiplus::SolidBrush backdrop(theme::color(theme::plotBackground));
    g.FillRectangle(&backdrop, clip);
    constexpr double tau = 6.283185307179586;
    constexpr int around = 72, cross = 36;
    const double major = torus.majorRadius, minor = torus.minorRadius;
    float lowestPixel = static_cast<float>(viewport.top);
    const auto position = [=](double u, double v) {
        const double radius = major + minor * std::cos(v);
        return Plot3DPoint{radius*std::cos(u), radius*std::sin(u), minor*std::sin(v)};
    };
    const auto baseDepth = projection({0,0,0}).depth;
    const auto dx = projection({1,0,0}).depth - baseDepth;
    const auto dy = projection({0,1,0}).depth - baseDepth;
    const auto dz = projection({0,0,1}).depth - baseDepth;
    const auto direction = [&](double u, double v) {
        return (dx*std::cos(u) + dy*std::sin(u))*std::cos(v) + dz*std::sin(v);
    };
    const auto normalScale = std::max(1e-12, std::sqrt(dx*dx + dy*dy + dz*dz));
    const auto mesh = [&](bool front) {
        Gdiplus::Pen grid(Gdiplus::Color(front ? 165 : 90, 105, 135, 165), .9f);
        for (int i = 0; i < around; ++i) {
            const double a = tau*i/around, b = tau*(i+1)/around;
            for (int j = 0; j < cross; ++j) {
                const double c = tau*j/cross, d = tau*(j+1)/cross;
                const double facing = direction((a+b)/2, (c+d)/2);
                if ((facing >= 0) != front) continue;
                const Gdiplus::PointF facet[]{project(position(a,c)), project(position(b,c)),
                    project(position(b,d)), project(position(a,d))};
                for (const auto& point : facet) lowestPixel = std::max(lowestPixel, point.Y);
                const auto opacity = static_cast<BYTE>((front ? 20 : 29)
                    + 34 * std::abs(facing / normalScale));
                Gdiplus::SolidBrush fill(Gdiplus::Color(opacity, 124, 154, 183));
                g.FillPolygon(&fill, facet, 4);
                if (i % 6 == 0) g.DrawLine(&grid, facet[0], facet[3]);
                if (j % 6 == 0) g.DrawLine(&grid, facet[0], facet[1]);
            }
        }
    };
    // Suppress antialias cracks between adjacent translucent mesh cells.
    g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
    mesh(false);
    if (const auto sectionGeometry = trajectoryTorusSection(torus)) {
        const auto section = [&](double u, double z) {
            return project(sectionGeometry->point(u, z));
        };
        const double half = sectionGeometry->halfSide;
        const Gdiplus::PointF edge[]{section(-half,-half), section(half,-half),
                                    section(half,half), section(-half,half)};
        g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        Gdiplus::SolidBrush fill(Gdiplus::Color(90, 165, 194, 219));
        Gdiplus::Pen grid(Gdiplus::Color(145, 89, 124, 153), .85f);
        Gdiplus::Pen rim(Gdiplus::Color(220, 64, 94, 125), 1.3f);
        g.FillPolygon(&fill, edge, 4);
        for (int i = -3; i <= 3; ++i) {
            const double offset = half*i/4;
            g.DrawLine(&grid, section(offset,-half), section(offset,half));
            g.DrawLine(&grid, section(-half,offset), section(half,offset));
        }
        g.DrawPolygon(&rim, edge, 4);
        for (const auto& point : edge) lowestPixel = std::max(lowestPixel, point.Y);
    }
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    for (const auto& trace : figure.traces) {
        Gdiplus::Pen curve(Gdiplus::Color(255, 0, 0, 0), 2.2f);
        const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
        std::vector<Gdiplus::PointF> projected;
        projected.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            projected.push_back(project({trace.x[i], trace.y[i], trace.z[i]}));
        if (projected.size() >= 2) g.DrawLines(&curve, projected.data(), static_cast<INT>(projected.size()));
    }
    g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
    mesh(true);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    Gdiplus::SolidBrush red(Gdiplus::Color(255,195,35,50));
    for (const auto& crossing : torus.intersections) {
        const auto p = project({crossing[0], crossing[1], crossing[2]});
        g.FillEllipse(&red, p.X-4.5f, p.Y-4.5f, 9.0f, 9.0f);
    }
    if (torus.sweepParameter) {
        std::wostringstream value;
        value << std::setprecision(10) << *torus.sweepParameter;
        const auto name = torus.sweepAxis.empty() ? L"Parameter" : sweepboard::utf16(sweepMathLabel(torus.sweepAxis));
        const float top = std::min(lowestPixel + 10.0f, clip.GetBottom() - 24.0f);
        drawMathTextPixels(g, name + L" = " + value.str(),
            {clip.X + 12, top, std::max(1.0f, clip.Width - 24), 22}, 15, RGB(45, 55, 69),
            Gdiplus::StringAlignmentCenter);
    }
    drawPlot3DOrientation(g, viewport, camera, 1.0f, hovered);
    g.Restore(saved);
}
}  // namespace

void drawPlot3D(Gdiplus::Graphics& graphics, const Figure& sourceFigure,
                const Plot3DViewport& viewport, const Plot3DCamera& camera,
                Plot3DControl hoveredControl, const theme::Fonts& fonts) {
    if (sourceFigure.trajectoryTorus) {
        drawTrajectoryTorus(graphics, sourceFigure, viewport, camera, hoveredControl);
        return;
    }
    // Box-axis plots (stems) honour the value-scale control on their height axis.
    const auto heightScale = plot3DHeightScale(sourceFigure);
    const Figure figure = plot3DDisplayFigure(sourceFigure);
    const auto bounds = plot3DBounds(figure);
    const auto saved = graphics.Save();
    const Gdiplus::RectF clip(static_cast<float>(viewport.left),
        static_cast<float>(viewport.top), static_cast<float>(viewport.width),
        static_cast<float>(viewport.height));
    graphics.SetClip(clip, Gdiplus::CombineModeIntersect);
    Gdiplus::SolidBrush plotFill(theme::color(theme::plotBackground));
    graphics.FillRectangle(&plotFill, clip);

    const std::array<Plot3DPoint, 8> corners{{
        {bounds.minimum.x, bounds.minimum.y, bounds.minimum.z},
        {bounds.maximum.x, bounds.minimum.y, bounds.minimum.z},
        {bounds.minimum.x, bounds.maximum.y, bounds.minimum.z},
        {bounds.maximum.x, bounds.maximum.y, bounds.minimum.z},
        {bounds.minimum.x, bounds.minimum.y, bounds.maximum.z},
        {bounds.maximum.x, bounds.minimum.y, bounds.maximum.z},
        {bounds.minimum.x, bounds.maximum.y, bounds.maximum.z},
        {bounds.maximum.x, bounds.maximum.y, bounds.maximum.z}}};
    std::array<Plot3DProjectedPoint, 8> projected{};
    for (std::size_t index = 0; index < corners.size(); ++index)
        projected[index] = camera.project(corners[index], bounds, viewport);
    constexpr int edges[12][2] = {{0,1},{0,2},{1,3},{2,3},{4,5},{4,6},
        {5,7},{6,7},{0,4},{1,5},{2,6},{3,7}};
    Gdiplus::Pen boxPen(theme::color(theme::plotGrid), 1.0f);
    if (!figure.fixedBounds3D) {
        for (const auto& edge : edges)
            graphics.DrawLine(&boxPen, point(projected[edge[0]]), point(projected[edge[1]]));
        drawGroundGuides(graphics, figure, camera, bounds, viewport);
    }
    drawSurfaceAnnotations(graphics, figure, viewport, camera, bounds, fonts, true);

    // Translucent function slices (DomainFieldPayload.hpp), farthest plane first; invalid nodes
    // stay transparent.
    std::vector<std::pair<double, std::size_t>> planes;
    for (std::size_t index = 0; index < figure.traces.size(); ++index) {
        const auto& trace = figure.traces[index];
        if ((trace.encoding != "slice" && trace.encoding != "slice-domain-color") || trace.zShape.size() != 2 || trace.x.size() < 4)
            continue;
        const Plot3DPoint centre{(trace.x[0] + trace.x[1]) / 2, (trace.y[0] + trace.y[2]) / 2, trace.z[0]};
        planes.push_back({camera.project(centre, bounds, viewport).depth, index});
    }
    std::sort(planes.begin(), planes.end());
    for (const auto& [depth, index] : planes) {
        const auto& trace = figure.traces[index];
        const auto rows = static_cast<std::size_t>(trace.zShape[0]), columns = static_cast<std::size_t>(trace.zShape[1]);
        if (rows < 2 || columns < 2 || trace.colorValues.size() != rows * columns) continue;
        const double x0 = trace.x[0], x1 = trace.x[1], y0 = trace.y[0], y1 = trace.y[2], z = trace.z[0];
        const auto alpha = static_cast<BYTE>(std::clamp(trace.opacity, 0.05, 1.0) * 255);
        for (std::size_t row = 0; row + 1 < rows; ++row)
            for (std::size_t column = 0; column + 1 < columns; ++column) {
                const auto k = row * columns + column;
                const double value = trace.colorValues[k];
                if (!std::isfinite(value)) continue;
                const auto base = trace.encoding == "slice" ? theme::heatColor(std::clamp(value, 0.0, 1.0))
                    : domainColor(value, k < trace.magnitudes.size() ? trace.magnitudes[k] : 1.0);
                const Gdiplus::Color colour(alpha, base.GetR(), base.GetG(), base.GetB());
                const double xa = x0 + (x1 - x0) * double(column) / double(columns - 1);
                const double xb = x0 + (x1 - x0) * double(column + 1) / double(columns - 1);
                const double ya = y0 + (y1 - y0) * double(row) / double(rows - 1);
                const double yb = y0 + (y1 - y0) * double(row + 1) / double(rows - 1);
                const std::array<Plot3DProjectedPoint, 4> corner{{camera.project({xa, ya, z}, bounds, viewport),
                    camera.project({xb, ya, z}, bounds, viewport), camera.project({xb, yb, z}, bounds, viewport),
                    camera.project({xa, yb, z}, bounds, viewport)}};
                if (!std::all_of(corner.begin(), corner.end(), [](const auto& c) { return c.visible; })) continue;
                const Gdiplus::PointF polygon[4]{point(corner[0]), point(corner[1]), point(corner[2]), point(corner[3])};
                Gdiplus::SolidBrush brush(colour);
                graphics.FillPolygon(&brush, polygon, 4);
            }
    }

    // Surfaces: sort quads farthest first. Project each vertex once per camera
    // frame and leave holes where the sampled surface is undefined.
    struct Quad { double depth; std::size_t trace, row, column; };
    std::vector<Quad> quads;
    std::vector<std::vector<Plot3DProjectedPoint>> surfacePoints(figure.traces.size());
    for (std::size_t index = 0; index < figure.traces.size(); ++index) {
        const auto& trace = figure.traces[index];
        if ((trace.encoding != "surface-domain-color" && trace.encoding != "surface-scalar")
            || trace.zShape.size() != 2) continue;
        const auto rows = static_cast<std::size_t>(trace.zShape[0]), columns = static_cast<std::size_t>(trace.zShape[1]);
        if (rows < 2 || columns < 2 || trace.z.size() != rows * columns
            || trace.x.size() != trace.z.size() || trace.y.size() != trace.z.size()) continue;
        auto& projectedSurface = surfacePoints[index];
        projectedSurface.reserve(trace.z.size());
        for (std::size_t k = 0; k < trace.z.size(); ++k)
            projectedSurface.push_back(camera.project({trace.x[k], trace.y[k], trace.z[k]}, bounds, viewport));
        for (std::size_t row = 0; row + 1 < rows; ++row)
            for (std::size_t column = 0; column + 1 < columns; ++column) {
                double depth = 0;
                bool ok = true;
                for (const auto k : {row * columns + column, row * columns + column + 1, (row + 1) * columns + column + 1, (row + 1) * columns + column}) {
                    ok = ok && projectedSurface[k].visible;
                    if (ok) depth += projectedSurface[k].depth;
                }
                if (ok) quads.push_back({depth, index, row, column});
            }
    }
    std::sort(quads.begin(), quads.end(), [](const Quad& a, const Quad& b) { return a.depth < b.depth; });
    Gdiplus::SolidBrush surfaceBrush(Gdiplus::Color(255, 0, 0, 0));
    for (const auto& q : quads) {
        const auto& trace = figure.traces[q.trace];
        const auto columns = static_cast<std::size_t>(trace.zShape[1]), rows = static_cast<std::size_t>(trace.zShape[0]);
        const std::size_t vertices[4]{q.row * columns + q.column, q.row * columns + q.column + 1,
                                     (q.row + 1) * columns + q.column + 1, (q.row + 1) * columns + q.column};
        Gdiplus::PointF polygon[4];
        std::complex<double> phase = 0;
        double scalar = 0;
        double opacity = 0;
        const bool scalarSurface = trace.encoding == "surface-scalar";
        for (int c = 0; c < 4; ++c) {
            const auto k = vertices[c];
            polygon[c] = point(surfacePoints[q.trace][k]);
            if (k < trace.colorValues.size() && std::isfinite(trace.colorValues[k])) {
                if (scalarSurface) scalar += trace.colorValues[k] / 4;
                else phase += std::polar(1.0, trace.colorValues[k]);
            }
            opacity += (scalarSurface && k < trace.magnitudes.size() ? trace.magnitudes[k] : trace.opacity) / 4;
        }
        const auto opaqueColour = scalarSurface ? heatmapColor(trace, scalar) : domainColor(std::arg(phase), 1.0);
        const auto alpha = static_cast<BYTE>(255 * std::clamp(opacity, 0.0, 1.0));
        const Gdiplus::Color colour(alpha, opaqueColour.GetR(), opaqueColour.GetG(), opaqueColour.GetB());
        surfaceBrush.SetColor(colour);
        graphics.FillPolygon(&surfaceBrush, polygon, 4);
        if (scalarSurface && alpha != 255) continue;
        Gdiplus::Pen hairline(scalarSurface ? colour : domainColor(std::arg(phase), 0.8), 1.0f);
        graphics.DrawPolygon(&hairline, polygon, 4);
        if (scalarSurface) continue;
        const auto every = std::max<std::size_t>(1, std::max(rows, columns) / 20);
        Gdiplus::Pen mesh(Gdiplus::Color(150, 20, 20, 20), 1.0f);
        if (q.row % every == 0) graphics.DrawLine(&mesh, polygon[0], polygon[1]);
        if (q.column % every == 0) graphics.DrawLine(&mesh, polygon[0], polygon[3]);
    }

    if (figure.fixedBounds3D) {
        drawPlot3DOrientation(graphics, viewport, camera, 1.0f, hoveredControl);
        graphics.Restore(saved);
        return;
    }

    std::vector<Segment> segments;
    for (std::size_t traceIndex = 0; traceIndex < figure.traces.size(); ++traceIndex) {
        const auto& trace = figure.traces[traceIndex];
        if (trace.encoding == "surface-domain-color" || trace.encoding == "surface-scalar"
            || trace.role == "resolvent_ground") continue;
        const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
        for (std::size_t index = 1; index < count; ++index) {
            const Plot3DPoint firstValue{trace.x[index - 1], trace.y[index - 1], trace.z[index - 1]};
            const Plot3DPoint secondValue{trace.x[index], trace.y[index], trace.z[index]};
            const auto first = camera.project(firstValue, bounds, viewport);
            const auto second = camera.project(secondValue, bounds, viewport);
            if (first.visible && second.visible)
                segments.push_back({first, second, traceIndex, index,
                                    (first.depth + second.depth) * 0.5});
        }
    }
    std::stable_sort(segments.begin(), segments.end(),
        [](const auto& first, const auto& second) { return first.depth < second.depth; });
    for (const auto& segment : segments) {
        const auto& trace = figure.traces[segment.traceIndex];
        Gdiplus::Color color = plotSeriesColor(trace, segment.traceIndex);
        if (trace.encoding == "time" && !trace.colorValues.empty()) {
            const auto range = finiteRange(trace.colorValues);
            const auto sample = std::min(segment.sampleIndex - 1, trace.colorValues.size() - 1);
            const double value = trace.colorValues[sample];
            color = applyPlotSeriesOpacity(trajectoryTimeColor(range.second > range.first
                ? (value - range.first) / (range.second - range.first) : 0.0), trace);
        }
        const double normalizedDepth = std::clamp((segment.depth + 1.75) / 3.5, 0.0, 1.0);
        color = Gdiplus::Color(static_cast<BYTE>(color.GetA() *
            (150.0 + normalizedDepth * 105.0) / 255.0),
            color.GetR(), color.GetG(), color.GetB());
        Gdiplus::Pen pen(color);
        stylePlotSeriesPen(pen, trace);
        graphics.DrawLine(&pen, point(segment.first), point(segment.second));
    }

    const std::array<COLORREF, 3> axisColors{{theme::accentStrong, theme::blue, theme::danger}};
    const unsigned visibleAxes = camera.state().projection == Plot3DProjection::orthographic
        && std::abs(camera.state().elevationDegrees) >= 89.99 ? 2u : 3u;
    const std::array<std::string, 3> axisLabels{{figure.xLabel, figure.yLabel,
        (figure.zLabel.empty() ? std::string("z") : figure.zLabel)
            + (heightScale.logarithmic ? std::string(" (log)") : std::string())}};
    // Axis lines (start, end). Trajectory plots keep one shared corner. Box plots (stems)
    // put each base axis on the floor edge nearest the viewer, so stems never hide it,
    // and the height axis on the floor corner furthest left on screen.
    std::array<Plot3DPoint, 3> axisStarts{}, axisEnds{};
    const double x0 = bounds.minimum.x, x1 = bounds.maximum.x, y0 = bounds.minimum.y, y1 = bounds.maximum.y;
    const double z0 = bounds.minimum.z, z1 = bounds.maximum.z;
    Plot3DPoint baseCorner{x0, y0, z0};
    if (figure.boxAxes3D) {
        const auto depth = [&](Plot3DPoint p) { return camera.project(p, bounds, viewport).depth; };
        const double yFront = depth({(x0 + x1) / 2, y0, z0}) >= depth({(x0 + x1) / 2, y1, z0}) ? y0 : y1;
        const double xFront = depth({x0, (y0 + y1) / 2, z0}) >= depth({x1, (y0 + y1) / 2, z0}) ? x0 : x1;
        axisStarts[0] = {x0, yFront, z0}; axisEnds[0] = {x1, yFront, z0};
        axisStarts[1] = {xFront, y0, z0}; axisEnds[1] = {xFront, y1, z0};
        baseCorner = {xFront, yFront, z0};
        Plot3DPoint left{x0, y0, z0}; double leftX = std::numeric_limits<double>::infinity();
        for (const Plot3DPoint c : {Plot3DPoint{x0, y0, z0}, Plot3DPoint{x1, y0, z0}, Plot3DPoint{x0, y1, z0}, Plot3DPoint{x1, y1, z0}}) {
            const double sx = camera.project(c, bounds, viewport).x;
            if (sx < leftX) { leftX = sx; left = c; }
        }
        axisStarts[2] = left; axisEnds[2] = {left.x, left.y, z1};
    } else {
        axisStarts = {Plot3DPoint{x0, y0, z0}, Plot3DPoint{x0, y0, z0}, Plot3DPoint{x0, y0, z0}};
        axisEnds = {Plot3DPoint{x1, y0, z0}, Plot3DPoint{x0, y1, z0}, Plot3DPoint{x0, y0, z1}};
    }
    for (std::size_t index = 0; index < visibleAxes; ++index) {
        const auto start = camera.project(axisStarts[index], bounds, viewport);
        const auto end = camera.project(axisEnds[index], bounds, viewport);
        Gdiplus::Pen pen(theme::color(axisColors[index]), 2.0f);
        graphics.DrawLine(&pen, point(start), point(end));
        const Gdiplus::RectF titleBox{static_cast<float>(end.x - 60), static_cast<float>(end.y - 25), 120, 22};
        if (figure.boxAxes3D) drawBackedText(graphics, wide(scientificMathLabel(axisLabels[index])), titleBox, fonts.body, axisColors[index]);
        else drawMathText(graphics, wide(scientificMathLabel(axisLabels[index])), titleBox,
            fonts.body, axisColors[index], Gdiplus::StringAlignmentCenter);
    }
    if (figure.boxAxes3D) {   // tick marks with physical values on all three axes
        const double lows[3] = {bounds.minimum.x, bounds.minimum.y, bounds.minimum.z};
        const double highs[3] = {bounds.maximum.x, bounds.maximum.y, bounds.maximum.z};
        for (int axis = 0; axis < static_cast<int>(visibleAxes); ++axis) {
            std::vector<std::pair<double, std::wstring>> ticks;
            if (axis == 2 && heightScale.logarithmic) {
                const int first = static_cast<int>(std::ceil(lows[2] - 1e-9));
                const int last = static_cast<int>(std::floor(highs[2] + 1e-9));
                const int stride = std::max(1, (last - first + 5) / 6);
                for (int k = last; k >= first; k -= stride)
                    ticks.emplace_back(double(k), L"10^{" + std::to_wstring(k) + L"}");
            } else {
                for (const double v : niceTicks(lows[axis], highs[axis], 4)) ticks.emplace_back(v, tickText(v));
            }
            // The x axis labels the corner it shares with the y axis; the height axis
            // leaves out its floor tick (a base axis may label that corner).
            const Plot3DPoint* skip = axis == 1 ? &baseCorner : axis == 2 ? &axisStarts[2] : nullptr;
            drawAxisTicks(graphics, camera, bounds, viewport, axisStarts[axis], axis, ticks, axisColors[axis], fonts, skip);
        }
    }

    drawSurfaceAnnotations(graphics, figure, viewport, camera, bounds, fonts, false);
    if (!figure.traces.empty() && !figure.boxAxes3D) {  // IC marker: trajectories only
        const auto& trace = figure.traces.front();
        if (!trace.x.empty() && !trace.y.empty() && !trace.z.empty()) {
            const auto initial = camera.project({trace.x.front(), trace.y.front(), trace.z.front()},
                                                bounds, viewport);
            Gdiplus::SolidBrush white(theme::color(theme::plotBackground));
            Gdiplus::Pen marker(theme::color(theme::danger), 1.6f);
            graphics.FillEllipse(&white, static_cast<float>(initial.x - 5),
                                 static_cast<float>(initial.y - 5), 10.0f, 10.0f);
            graphics.DrawEllipse(&marker, static_cast<float>(initial.x - 5),
                                 static_cast<float>(initial.y - 5), 10.0f, 10.0f);
            drawText(graphics, L"IC", {static_cast<float>(initial.x + 7),
                static_cast<float>(initial.y - 10), 28, 20}, fonts.caption,
                theme::plotMuted);
        }
    }

    if (figure.plain3D) { graphics.Restore(saved); return; }
    drawTriad(graphics, camera, viewport, fonts);
    // In the bottom-left margin beside the triad, where the scene does not reach.
    drawText(graphics, cameraText(camera.state()),
        {static_cast<float>(viewport.left + 92), static_cast<float>(viewport.top + viewport.height - 22),
         static_cast<float>(std::max(1.0, viewport.width - 100)), 20},
        fonts.caption, theme::plotMuted);
    graphics.Restore(saved);
}

}  // namespace dsl
