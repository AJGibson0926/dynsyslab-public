// The torus of a sweep point: the surface, the drive axis with its frequency arrow, the section plane (turned by dragging
// it), the attractors, and the periodic orbits with their markers on the plane (docs/architecture/TORUS_SECTIONS.md).
#include "Plot3DDrawing.hpp"
#include "SweepBoard.hpp"
#include "TorusSectionData.hpp"
#include "TrajectoryTorusSection.hpp"
#include "TorusOrbitStyle.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <vector>

namespace dsl {
namespace {

constexpr double kTau = 6.283185307179586;

Gdiplus::PointF pixel(Plot3DProjectedPoint value) {
    return {static_cast<float>(value.x), static_cast<float>(value.y)};
}

// The section plane's corners as pixels.
std::array<Gdiplus::PointF, 4> planeCorners(const Figure::TrajectoryTorus& torus, const Plot3DCamera& camera,
                                            const Plot3DBounds& bounds, const Plot3DViewport& viewport) {
    const auto plane = *trajectoryTorusSection(torus);
    const double half = plane.halfSide;
    const auto at = [&](double u, double z) { return pixel(camera.project(plane.point(u, z), bounds, viewport)); };
    return {at(-half, -half), at(half, -half), at(half, half), at(-half, half)};
}

}  // namespace

bool torusPlaneHit(const Figure& figure, const Plot3DCamera& camera, const Plot3DViewport& viewport, double x, double y) {
    if (!figure.trajectoryTorus || !figure.trajectoryTorus->sectionPhase) return false;
    const auto corners = planeCorners(*figure.trajectoryTorus, camera, plot3DBounds(figure), viewport);
    int sign = 0;
    for (std::size_t i = 0; i < 4; ++i) {
        const auto a = corners[i], b = corners[(i + 1) % 4];
        const double cross = (b.X - a.X) * (y - a.Y) - (b.Y - a.Y) * (x - a.X);
        const int s = cross > 0 ? 1 : cross < 0 ? -1 : 0;
        if (s && sign && s != sign) return false;
        if (s) sign = s;
    }
    return true;
}

double torusAngleAt(const Figure& figure, const Plot3DCamera& camera, const Plot3DViewport& viewport, double x, double y) {
    const auto bounds = plot3DBounds(figure);
    const double radius = figure.trajectoryTorus->majorRadius;
    const auto distance = [&](double angle) {
        const auto p = camera.project({radius * std::cos(angle), radius * std::sin(angle), 0.0}, bounds, viewport);
        return std::hypot(p.x - x, p.y - y);
    };
    double best = 0, bestDistance = 1e300;
    for (int i = 0; i < 720; ++i) {
        const double angle = kTau * i / 720.0;
        if (const double d = distance(angle); d < bestDistance) { bestDistance = d; best = angle; }
    }
    for (double step = kTau / 720.0; step > 1e-6; step /= 2)   // refine by bisection of the step
        for (const double candidate : {best - step, best + step})
            if (const double d = distance(candidate); d < bestDistance) { bestDistance = d; best = candidate; }
    return best;
}

void drawTrajectoryTorus(Gdiplus::Graphics& g, const Figure& figure, const Plot3DViewport& viewport,
    const Plot3DCamera& camera, Plot3DControl hovered) {
    const auto& torus = *figure.trajectoryTorus;
    const auto bounds = plot3DBounds(figure);
    const auto projection = [&](Plot3DPoint value) { return camera.project(value, bounds, viewport); };
    const auto project = [&](Plot3DPoint value) { return pixel(projection(value)); };
    const Gdiplus::RectF clip(float(viewport.left), float(viewport.top), float(viewport.width), float(viewport.height));
    const auto saved = g.Save();
    g.SetClip(clip, Gdiplus::CombineModeIntersect);
    Gdiplus::SolidBrush backdrop(theme::color(theme::plotBackground));
    g.FillRectangle(&backdrop, clip);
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
            const double a = kTau*i/around, b = kTau*(i+1)/around;
            for (int j = 0; j < cross; ++j) {
                const double c = kTau*j/cross, d = kTau*(j+1)/cross;
                const double facing = direction((a+b)/2, (c+d)/2);
                if ((facing >= 0) != front) continue;
                const Gdiplus::PointF facet[]{project(position(a,c)), project(position(b,c)),
                    project(position(b,d)), project(position(a,d))};
                for (const auto& p : facet) lowestPixel = std::max(lowestPixel, p.Y);
                const auto opacity = static_cast<BYTE>((front ? 20 : 29) + 34 * std::abs(facing / normalScale));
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
    if (const auto plane = trajectoryTorusSection(torus)) {
        const auto corners = planeCorners(torus, camera, bounds, viewport);
        const auto at = [&](double u, double z) { return project(plane->point(u, z)); };
        const double half = plane->halfSide;
        g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        Gdiplus::SolidBrush fill(Gdiplus::Color(90, 165, 194, 219));
        Gdiplus::Pen grid(Gdiplus::Color(145, 89, 124, 153), .85f);
        Gdiplus::Pen rim(Gdiplus::Color(torus.sections ? 255 : 220, 64, 94, 125), torus.sections ? 2.0f : 1.3f);
        g.FillPolygon(&fill, corners.data(), 4);
        for (int i = -3; i <= 3; ++i) {
            const double offset = half*i/4;
            g.DrawLine(&grid, at(offset,-half), at(offset,half));
            g.DrawLine(&grid, at(-half,offset), at(half,offset));
        }
        g.DrawPolygon(&rim, corners.data(), 4);
        for (const auto& p : corners) lowestPixel = std::max(lowestPixel, p.Y);
    }
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const auto line = [&](const std::vector<Plot3DPoint>& curve, Gdiplus::Pen& pen) {
        std::vector<Gdiplus::PointF> projected;
        projected.reserve(curve.size());
        for (const auto& p : curve) projected.push_back(project(p));
        if (projected.size() >= 2) g.DrawLines(&pen, projected.data(), static_cast<INT>(projected.size()));
    };
    const auto& data = torus.sections;
    const auto colours = data ? data->colours() : nullptr;
    // Each forcing period of a curve has the colour of the section point it starts from; runs of one colour are one line.
    const auto periods = [&](const std::vector<Plot3DPoint>& curve, const SectionGrid& grid, float width, bool dashed, auto&& colorOf) {
        const std::size_t samples = data->curveSamplesPerPeriod(grid);
        if (curve.size() < 2 || !samples) return;
        const std::size_t shown = (curve.size() - 1) / samples, first = grid.periods() - std::min(grid.periods(), shown);
        for (std::size_t k = 0, end; k < shown; k = end) {
            const auto color = colorOf(first + k);
            for (end = k + 1; end < shown && colorOf(first + end).GetValue() == color.GetValue(); ++end) {}
            Gdiplus::Pen pen(color, width);
            pen.SetLineJoin(Gdiplus::LineJoinRound);
            if (dashed) pen.SetDashStyle(Gdiplus::DashStyleDash);
            line({curve.begin() + std::ptrdiff_t(k * samples), curve.begin() + std::ptrdiff_t(end * samples + 1)}, pen);
        }
    };
    if (data) {
        for (std::size_t i = 0; i < data->attractors.size(); ++i)
            if (const auto& attractor = data->attractors[i]; data->drawn(attractor))
                periods(attractor.curve, attractor.grid, attractor.selected ? 2.2f : 1.6f, false,
                        [&](std::size_t k) { return attractorColor(*data, colours.get(), i, k); });
        for (std::size_t i = 0; i < data->orbits.size(); ++i)
            if (const auto& orbit = data->orbits[i]; data->drawn(orbit))
                periods(orbit.curve, orbit.loop, orbit.attractor ? 1.5f : 1.3f, !orbit.attractor,
                        [&](std::size_t k) { return orbitColor(*data, colours.get(), i, k); });
    } else {
        for (const auto& trace : figure.traces) {
            Gdiplus::Pen curve(Gdiplus::Color(255, 0, 0, 0), 2.2f);
            const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
            std::vector<Plot3DPoint> points;
            for (std::size_t i = 0; i < count; ++i) points.push_back({trace.x[i], trace.y[i], trace.z[i]});
            line(points, curve);
        }
    }
    g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
    mesh(true);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);

    // The drive axis through the centre of the torus, and omega winding around it in the drive's direction.
    {
        const double height = std::max(minor, trajectoryTorusSectionHalfSide(torus));
        Gdiplus::Pen axis(Gdiplus::Color(255, 71, 85, 105), 1.6f);
        axis.SetEndCap(Gdiplus::LineCapArrowAnchor);
        g.DrawLine(&axis, project({0, 0, -height}), project({0, 0, trajectoryTorusAxisTop(torus)}));
        Gdiplus::Pen arc(Gdiplus::Color(255, 11, 111, 191), 2.0f);
        arc.SetEndCap(Gdiplus::LineCapArrowAnchor);
        std::vector<Gdiplus::PointF> sweep;
        const double radius = 0.3 * major, level = trajectoryTorusWindingLevel(torus);
        for (int i = 0; i <= 56; ++i) {
            const double angle = kTau * (0.06 + 0.80 * i / 56.0);
            sweep.push_back(project({radius * std::cos(angle), radius * std::sin(angle), level}));
        }
        g.DrawLines(&arc, sweep.data(), static_cast<INT>(sweep.size()));
        const auto right = *std::max_element(sweep.begin(), sweep.end(), [](const auto& a, const auto& b) { return a.X < b.X; });
        drawMathTextPixels(g, L"\\omega", {right.X + 6, right.Y - 13, 40, 24}, 18, RGB(11, 111, 191));
    }

    // The plane's points: the attractors' section points and the orbits' markers.
    if (const auto plane = trajectoryTorusSection(torus); plane && data && torus.sectionPhase) {
        const double angle = *torus.sectionPhase;
        for (std::size_t i = 0; i < data->attractors.size(); ++i) {
            if (!data->drawn(data->attractors[i])) continue;
            const bool selected = data->attractors[i].selected;
            const float r = selected ? 4.0f : 3.2f;
            const auto points = data->torusSection(i, angle, 96);
            std::size_t period = data->attractors[i].grid.periods() - points.size();
            for (const auto& q : points) {
                const auto p = project(q);
                Gdiplus::SolidBrush dot(attractorColor(*data, colours.get(), i, period++));
                g.FillEllipse(&dot, p.X - r, p.Y - r, 2 * r, 2 * r);
            }
        }
        for (std::size_t i = 0; i < data->orbits.size(); ++i) {
            if (!data->drawn(data->orbits[i])) continue;
            std::size_t period = 0;
            for (const auto& q : data->orbitTorusPoints(data->orbits[i], angle)) {
                const auto p = project(q);
                drawOrbitMarker(g, data->orbits[i], p.X, p.Y, 6.0f, orbitColor(*data, colours.get(), i, period++));
            }
        }
    } else {
        Gdiplus::SolidBrush red(Gdiplus::Color(255,195,35,50));
        for (const auto& crossing : torus.intersections) {
            const auto p = project({crossing[0], crossing[1], crossing[2]});
            g.FillEllipse(&red, p.X-4.5f, p.Y-4.5f, 9.0f, 9.0f);
        }
    }
    if (torus.sections && torus.sectionPhase) {   // the plane's drive phase
        const double turn = std::fmod(std::fmod(*torus.sectionPhase, kTau) + kTau, kTau);
        std::wostringstream phase;
        phase << L"\\text{Phase }\\psi=" << std::fixed << std::setprecision(3) << 2 * turn / kTau << L"\\,\\pi";
        drawMathTextPixels(g, phase.str(), {clip.X + 12, clip.Y + 8, std::max(1.0f, clip.Width / 2), 22}, 15, RGB(45, 55, 69));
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

}  // namespace dsl
