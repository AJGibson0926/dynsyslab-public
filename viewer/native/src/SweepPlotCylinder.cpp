// A sweep whose value is an angle, drawn on a cylinder (one per sheet when slices are nested). See SweepPlot3D.cpp.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepVolumeState.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "Plot3DDrawing.hpp"
#include "SweepBoard.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace dsl {
void SweepPlot::drawCylinder(Gdiplus::Graphics& g, const SweepVolume& data, const Plot3DCamera& camera) {
    if (data.samples.empty() || !(data.wrapPeriod > 0)) return;
    const bool nested = volumeShown() && data.anchorDepth.has_value();
    double first = data.samples.front().point.x, last = first;
    double minDepth = data.samples.front().point.y, maxDepth = minDepth;
    for (const auto& sample : data.samples) {
        first = std::min(first, sample.point.x);
        last = std::max(last, sample.point.x);
        minDepth = std::min(minDepth, sample.point.y);
        maxDepth = std::max(maxDepth, sample.point.y);
    }
    // Give constant-amplitude perpendicular data a finite longitudinal extent.
    const double axialSpan = std::max(last - first, 1e-12);
    const double shownFirst = shownX(first), shownLast = shownX(last);
    const auto unitX = [&](double x) {
        return shownLast > shownFirst ? 2.5 * ((shownX(x) - shownFirst) / (shownLast - shownFirst) - 0.5) : 0.0;
    };
    const auto radius = [&](double depth) {
        return nested ? sweepCylinderRadius(depth, minDepth, maxDepth) : 1.0;
    };
    const auto model = [&](double axial, double value, double depth) {
        return sweepCylinderPoint(axial, value, data.wrapPeriod, radius(depth));
    };
    const Plot3DBounds bounds{{-1.35,-1.1,-1.1},{1.35,1.1,1.1}};
    const Plot3DViewport viewport{plot_.X, plot_.Y, plot_.Width, plot_.Height};
    const auto origin = camera.project({0,0,0}, bounds, viewport);
    const auto ax = camera.project({1,0,0}, bounds, viewport);
    const auto ay = camera.project({0,1,0}, bounds, viewport);
    const auto az = camera.project({0,0,1}, bounds, viewport);
    const auto project = [&](Plot3DPoint p) {
        return Gdiplus::PointF(float(origin.x + p.x * (ax.x-origin.x) + p.y * (ay.x-origin.x) + p.z * (az.x-origin.x)),
            float(origin.y + p.x * (ax.y-origin.y) + p.y * (ay.y-origin.y) + p.z * (az.y-origin.y)));
    };
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    Gdiplus::Pen wire(Gdiplus::Color(210,168,184,202), 1.0f);
    const double period = data.wrapPeriod;
    const auto ring = [&](double at, double depth) {
        std::array<Gdiplus::PointF,65> arc;
        for (std::size_t i = 0; i < arc.size(); ++i)
            arc[i] = project(model(at, period * double(i) / (arc.size() - 1), depth));
        g.DrawLines(&wire, arc.data(), static_cast<INT>(arc.size()));
    };
    const auto wireCylinder = [&](double depth) {
        ring(-1.25, depth);
        ring(1.25, depth);
        for (int meridian = 0; meridian < 4; ++meridian) {
            const double angle = meridian * period / 4;
            g.DrawLine(&wire, project(model(-1.25, angle, depth)), project(model(1.25, angle, depth)));
        }
    };
    if (nested && data.sheets.size() <= 10) {
        for (const auto& sheet : data.sheets)
            if (!sheet.perpendicular && sheet.coordinate < maxDepth) wireCylinder(sheet.coordinate);
    }
    const auto cylinderGrid = [&](bool front) {
        constexpr int facets = 48;
        const double dy = ay.depth - origin.depth, dz = az.depth - origin.depth;
        const double directionLength = std::max(1e-12, std::hypot(dy, dz));
        const auto facing = [&](double phase) {
            const double theta = 6.283185307179586 * phase;
            return (dy * std::cos(theta) + dz * std::sin(theta)) / directionLength;
        };
        const auto point = [&](double axial, double phase) {
            return project(model(axial, period * phase, maxDepth));
        };
        for (int segment = 0; segment < facets; ++segment) {
            const double a = double(segment) / facets, b = double(segment + 1) / facets;
            const double direction = facing((a + b) / 2);
            if ((direction >= 0) != front) continue;
            const std::array<Gdiplus::PointF, 4> quad{
                point(-1.25, a), point(1.25, a), point(1.25, b), point(-1.25, b)};
            Gdiplus::SolidBrush fill(wrappedSurfaceFill(front, direction));
            g.FillPolygon(&fill, quad.data(), static_cast<INT>(quad.size()));
        }
        Gdiplus::Pen grid(wrappedSurfaceGrid(front), 0.85f * scale_);
        Gdiplus::Pen rim(wrappedSurfaceRim(front), 1.2f * scale_);
        for (int station = 0; station <= 5; ++station) {
            const double axial = -1.25 + 0.5 * station;
            for (int segment = 0; segment < facets; ++segment) {
                const double a = double(segment) / facets, b = double(segment + 1) / facets;
                if ((facing((a + b) / 2) >= 0) == front)
                    g.DrawLine(station == 0 || station == 5 ? &rim : &grid, point(axial, a), point(axial, b));
            }
        }
        for (int meridian = 0; meridian < 12; ++meridian) {
            const double phase = double(meridian) / 12;
            if ((facing(phase) >= 0) == front)
                g.DrawLine(&grid, point(-1.25, phase), point(1.25, phase));
        }
    };
    cylinderGrid(false);
    if (stripes_) {
        Gdiplus::SolidBrush shade(Gdiplus::Color(24, 96, 142, 190));
        const double depth = data.anchorDepth.value_or(maxDepth);
        for (std::size_t i = 0; i + 1 < clock_.size(); i += 2) {
            const double firstMark = std::max(first, clock_[i]), lastMark = std::min(last, clock_[i+1]);
            if (!(lastMark > firstMark)) continue;
            for (int arc = 0; arc < 32; ++arc) {
                const double a = period * arc / 32, b = period * (arc+1) / 32;
                const double x0 = unitX(firstMark), x1 = unitX(lastMark);
                const std::array<Gdiplus::PointF, 4> strip{project(model(x0,a,depth)), project(model(x1,a,depth)),
                    project(model(x1,b,depth)), project(model(x0,b,depth))};
                g.FillPolygon(&shade, strip.data(), static_cast<INT>(strip.size()));
            }
        }
    }
    const auto density = std::min(1.0, std::sqrt(4000000.0 / (double(plot_.Width) * plot_.Height)));
    const int width = std::max(1, int(plot_.Width * density)), height = std::max(1, int(plot_.Height * density));
    {
        auto& scene = *volume_;
        auto& cache = scene.cylindricalLayer;
        if (scene.cylinderSource != &data || scene.cylinderNested != nested) {
            scene.cylinderSource = &data;
            scene.cylinderNested = nested;
            cache.source = nullptr;
            scene.cylinderPoints.clear();
            scene.cylinderPoints.reserve(data.samples.size());
            for (const auto& sample : data.samples)
                scene.cylinderPoints.push_back(model(unitX(sample.point.x), sample.point.z, sample.point.y));
        }
        if (cache.update(data, camera, width, height, mode_)) {
            std::vector<float> front(cache.pixels.size(), -std::numeric_limits<float>::infinity());
            constexpr std::uint32_t colors[]{0xff346bab,0xffac582e,0xff15816e,0xff783393,0xffa13e60,0xff3e7834};
            double previousAngularStep = -1, cosine = 1, sine = 0;
            const double axX = (ax.x - origin.x) * (2.5 / axialSpan) * density;
            const double axY = (ax.y - origin.y) * (2.5 / axialSpan) * density;
            for (std::size_t i = 0; i < data.samples.size(); ++i) {
                const auto& sample = data.samples[i];
                const auto& p = scene.cylinderPoints[i];
                const auto q = project(p);
                const double qx = (q.X - plot_.X) * density, qy = (q.Y - plot_.Y) * density;
                if (!(qx >= 0 && qx < width && qy >= 0 && qy < height)) continue;
                const auto depth = float(p.x * (ax.depth - origin.depth) + p.y * (ay.depth - origin.depth)
                    + p.z * (az.depth - origin.depth));
                const auto rgba = sample.rgba ? sample.rgba : (mode_ == 0
                    ? colors[sample.group % std::size(colors)] : 0xffb8b8b8u);
                const auto paintPixel = [&](int x, int y) {
                    const auto pixel = std::size_t(y) * width + std::size_t(x);
                    if (depth < front[pixel]) return;
                    front[pixel] = depth;
                    cache.pixels[pixel] = rgba;
                };
                paintPixel(int(qx), int(qy));
                if (!sample.rgba) continue;
                const double stepX = sample.previewStepX > 0 ? sample.previewStepX : data.previewStepX;
                const double stepY = sample.previewStepY > 0 ? sample.previewStepY : data.previewStepY;
                if (!(stepX > 0 && stepY > 0)) continue;
                if (stepY != previousAngularStep) {
                    previousAngularStep = stepY;
                    const double angularStep = 6.283185307179586 * stepY / period;
                    cosine = std::cos(angularStep);
                    sine = std::sin(angularStep);
                }
                // A preview pixel represents a cell in the flat plot. Project
                // its footprint so the expanded side of the cylinder has no
                // regularly spaced holes between occupied cells.
                const auto tangent = project({p.x, p.y * cosine - p.z * sine, p.y * sine + p.z * cosine});
                const double thX = (tangent.X - q.X) * density, thY = (tangent.Y - q.Y) * density;
                const double span = logAxis_
                    ? (unitX(sample.point.x + .5 * stepX) - unitX(sample.point.x - .5 * stepX))
                        * axialSpan / 2.5 : stepX;
                const double cellX = axX * span, cellY = axY * span;
                const double dx = (std::abs(cellX) + std::abs(thX)) / 2;
                const double dy = (std::abs(cellY) + std::abs(thY)) / 2;
                if (dx <= 0.5 && dy <= 0.5) continue;
                // Test the projected cell against the pixel square. A centre-only
                // test drops thin cells at grazing angles and creates parallel holes.
                const double area = std::abs(cellX * thY - cellY * thX);
                const double normalX = .5 * (area + std::abs(thY) + std::abs(thX));
                const double normalY = .5 * (area + std::abs(cellX) + std::abs(cellY));
                const double reachX = std::min(4.0, dx + .5);
                const double reachY = std::min(4.0, dy + .5);
                for (int y = std::max(0, int(std::ceil(qy - reachY - .5)));
                     y <= std::min(height - 1, int(std::floor(qy + reachY - .5))); ++y)
                    for (int x = std::max(0, int(std::ceil(qx - reachX - .5)));
                         x <= std::min(width - 1, int(std::floor(qx + reachX - .5))); ++x) {
                        const double px = x + .5 - qx, py = y + .5 - qy;
                        if (std::abs(px * thY - py * thX) <= normalX
                            && std::abs(cellX * py - cellY * px) <= normalY)
                            paintPixel(x, y);
                    }
            }
        }
        Gdiplus::Bitmap image(width,height,width*4,PixelFormat32bppPARGB,reinterpret_cast<BYTE*>(cache.pixels.data()));
        g.DrawImage(&image,plot_.X,plot_.Y,plot_.Width,plot_.Height);
    }
    cylinderGrid(true);
    if (figure_->sweep().sweepCurves && (!nested || data.anchorDepth))
        drawProjectedCurves(g, *figure_->sweep().sweepCurves, showCurves_, showQCurves_, showKCurves_, scale_, first, last, 0.0,
            [&](double x, double theta) { return project(model(unitX(x), theta, data.anchorDepth.value_or(0.0))); });
    const Gdiplus::Color ink(255,49,64,81);
    for (int tick = 0; tick <= 4; ++tick) {
        const double u = tick * 0.25;
        const auto p = project(model(-1.25 + 2.5*u, -period/4, maxDepth));
        const double value = parameterOf(shownFirst + (shownLast-shownFirst)*u);
        const auto label = logAxis_ ? logTickText(value) : sweepNumberText(value, 5);
        sweepboard::plainText(g, label, p.X, p.Y+12*scale_, 12*scale_, ink,
            Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
    spatialParameterAxis_ = SpatialParameterAxis{project(model(-1.25, -period / 4, maxDepth)),
        project(model(1.25, -period / 4, maxDepth)), first, last};
    drawSpatialSelection(g);
    const auto angleLabels = std::array<std::wstring,4>{L"0", L"π/2", L"π", L"−π/2"};
    for (int tick = 0; tick < 4; ++tick) {
        const double v = (tick == 3 ? -1 : tick) * period / 4;
        const auto p = project(model(1.29, v, maxDepth));
        auto label = std::abs(period - 6.283185307179586) < 1e-9
            ? angleLabels[static_cast<std::size_t>(tick)] : sweepNumberText(v, 4);
        sweepboard::plainText(g, label, p.X + 15*scale_, p.Y, 12*scale_, ink, Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
    g.Restore(saved);
    std::wstring caption = xLabel_ == "gamma" ? L"Normalized driving amplitude γ" : sweepboard::utf16(xLabel_);
    if (logAxis_) caption += L" (log distance)";
    caption += L" · " + (yLabel_ == "theta (wrapped)" ? std::wstring(L"Angle θ (rad)") : sweepboard::utf16(yLabel_))
        + L" on T¹";
    if (nested && data.selected < data.axes.size())
        caption += L" · Radius: " + sweepboard::utf16(data.axes[data.selected].label);
    sweepboard::plainText(g, caption, plot_.X + plot_.Width/2, plot_.GetBottom() + 16*scale_,
        13*scale_, ink, Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
}
}  // namespace dsl
