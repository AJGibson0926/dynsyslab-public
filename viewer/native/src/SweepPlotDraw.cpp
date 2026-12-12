// Drawing of the sweep plot (SweepPlot.hpp), matched to the HTML explorer
// (research figure pages built by the sweep-trial explorer template): a bar of buttons, colour-mode
// radio buttons and toggles, the mode's legend, the plot with nice ticks and the axis names inside the frame, and a readout strip.
// Samples are blended into the pixel buffer directly: D += (C - D) a per pixel, a = 0.9 with fewer
// than 20 000 samples in view and 0.55 otherwise, in squares of 3, 2 or 1 px (fewer than 3 000,
// fewer than 20 000, more) times the display scale.
#include "SweepPlot.hpp"

#include "MathTextDrawing.hpp"
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <initializer_list>
#include <string>

namespace dsl {
using namespace sweepboard;
namespace {
// Light palette of the explorer: page, ink, secondary ink, grid, frame, button face, accent.
const Gdiplus::Color kBackground(255, 255, 255, 255), kInk(255, 0x1a, 0x1a, 0x1a), kSub(255, 0x66, 0x66, 0x66),
    kFrame(255, 0xc2, 0xc2, 0xc2), kButton(255, 0xf4, 0xf4, 0xf4),
    kAccent(255, 0x25, 0x7d, 0xe0), kCheckBorder(255, 0x76, 0x76, 0x76);
constexpr COLORREF kInkRef = RGB(0x1a, 0x1a, 0x1a), kSubRef = RGB(0x66, 0x66, 0x66), kAccentRef = RGB(0x25, 0x7d, 0xe0);

Gdiplus::Color periodicColour(std::size_t period, std::size_t fallback, unsigned alpha) {
    constexpr std::uint32_t colours[]{0x704b32, 0x113468, 0x812166, 0x146b64, 0x9b4f0b, 0x2b6e75,
        0xa33748, 0x5260a2, 0x3f7527, 0xa65a43, 0x63772a, 0x207987, 0x784393};
    return Gdiplus::Color((alpha << 24) | colours[(period ? period : fallback + 1) % std::size(colours)]);
}

template<class Draw>
void forSweepTicks(double lo, double hi, double pixels, double spacing, Draw draw) {
    const auto step = SweepPlot::niceStep(hi - lo, std::max(3, static_cast<int>(pixels / spacing)));
    const double first = std::ceil(lo / step);
    for (int i = 0; i < 128; ++i) {
        const double value = (first + i) * step;
        if (value > hi) break;
        draw(value, step);
    }
}

void roundRect(Gdiplus::GraphicsPath& path, const Gdiplus::RectF& r, float radius) {
    const float d = radius * 2;
    path.AddArc(r.X, r.Y, d, d, 180, 90); path.AddArc(r.GetRight() - d, r.Y, d, d, 270, 90);
    path.AddArc(r.GetRight() - d, r.GetBottom() - d, d, d, 0, 90); path.AddArc(r.X, r.GetBottom() - d, d, d, 90, 90);
    path.CloseFigure();
}

void drawViewIcon(Gdiplus::Graphics& g, const Gdiplus::RectF& r, float s, Gdiplus::Color ink, int action, bool on) {
    const float x = r.X + r.Width / 2 - 8 * s, y = r.Y + r.Height / 2 - 8 * s;
    Gdiplus::Pen pen(ink, 1.45f * s);
    pen.SetLineJoin(Gdiplus::LineJoinRound);
    const auto line = [&](std::initializer_list<Gdiplus::PointF> points) {
        std::vector<Gdiplus::PointF> scaled;
        for (const auto& p : points) scaled.emplace_back(x + p.X * s, y + p.Y * s);
        g.DrawLines(&pen, scaled.data(), static_cast<INT>(scaled.size()));
    };
    const auto box = [&](float a, float b, float width, float height) {
        g.DrawRectangle(&pen, x + a * s, y + b * s, width * s, height * s);
    };
    switch (action) {
    case -1:
        g.DrawArc(&pen, x + 2*s, y + 2*s, 12*s, 12*s, 210, 295);
        line({{2,2},{2,7},{7,7}});
        break;
    case -2:
        line({{7,3},{2,8},{7,13}}); line({{2,8},{14,8}});
        break;
    case -3:
        box(2,2,8,8); line({{9,9},{14,14}}); line({{4,6},{8,6}}); line({{6,4},{6,8}});
        break;
    case -5:
        line({{5,3},{2,3},{2,13},{5,13}}); line({{11,3},{14,3},{14,13},{11,13}});
        line({{4,8},{12,8}}); line({{6,6},{4,8},{6,10}}); line({{10,6},{12,8},{10,10}});
        break;
    case -6:
        if (on) {
            line({{2,5},{8,2},{14,5},{14,11},{8,14},{2,11},{2,5},{8,8},{14,5}});
            line({{8,8},{8,14}});
        } else {
            box(2,3,12,10); line({{4,10},{7,10},{10,6},{12,6}});
        }
        break;
    case -7:
        line({{3,3},{3,13},{14,13}}); line({{3,13},{11,5},{11,9}}); line({{7,5},{11,5}});
        break;
    case -22:
        line({{1,12},{5,4},{9,10},{14,4}});
        break;
    case -8:
        line({{1,11},{4,7}}); line({{6,6},{9,9}}); line({{11,9},{15,4}});
        break;
    case -9:
        if (on) {
            g.DrawEllipse(&pen, x + 2*s, y + 3*s, 12*s, 5*s);
            g.DrawArc(&pen, x + 2*s, y + 8*s, 12*s, 5*s, 0, 180);
            line({{2,5.5f},{2,10.5f}}); line({{14,5.5f},{14,10.5f}});
        } else {
            line({{2,8},{14,8}}); line({{4,5},{4,11}}); line({{8,5},{8,11}}); line({{12,5},{12,11}});
        }
        break;
    case -20:
        g.DrawEllipse(&pen, x + 2*s, y + 2*s, 12*s, 12*s);
        line({{8,4},{8,8},{11,9}});
        break;
    case -23:
        line({{4,2},{4,13},{7,10},{10,15}});
        line({{4,2},{13,10},{8,10}});
        break;
    case -21:
        line({{2,2},{2,14},{14,14}}); line({{4,4},{6,8},{9,10},{13,11}});
        break;
    }
}

}  // namespace

Gdiplus::Color sweepRunColour(const std::string& sweepId) {
    return periodicColour(0, std::hash<std::string>{}(sweepId), 255);
}

void styleSweepCurvePen(Gdiplus::Pen& pen, std::size_t period, std::size_t fallback, bool unstable) {
    pen.SetColor(period ? periodicColour(period, fallback, unstable ? 146 : 185)
                        : Gdiplus::Color(175, 41, 44, 49));
    if (period) {
        const float dash[]{unstable ? 2.7f : 5.0f, unstable ? 9.0f : 7.0f};
        pen.SetDashPattern(dash, 2);
    } else if (unstable) pen.SetDashStyle(Gdiplus::DashStyleDash);
}

void SweepPlot::paint(Gdiplus::Graphics& g, std::uint32_t* pixels, int stride, const Gdiplus::RectF& area,
                      bool interactive, bool backgroundRaster) {
    interactive_ = interactive;
    backgroundRaster_ = interactive || backgroundRaster;
    const float s = scale_;
    Gdiplus::SolidBrush background(kBackground);
    g.FillRectangle(&background, area);
    hits_.clear();
    float top = area.Y;
    drawBar(g, area, interactive, top);
    if (toolbarFocus_) {
        const auto focused = std::find_if(hits_.begin(), hits_.end(), [&](const Hit& hit) {
            return hit.action == toolbarFocus_;
        });
        if (focused != hits_.end()) {
            auto rect = focused->rect;
            rect.Inflate(-2 * s, -2 * s);
            Gdiplus::Pen focus(kAccent, 1.5f * s);
            focus.SetDashStyle(Gdiplus::DashStyleDot);
            g.DrawRectangle(&focus, rect.X, rect.Y, rect.Width, rect.Height);
        }
    }
    const float readout = 26 * s;
    constexpr std::size_t maxCoverageRows = 6;
    std::vector<RunTrack> tracks;
    tracks.reserve(runs_.size());
    const bool spatial = interactive && spatialSweepShown();
    const bool sliceTracks = spatial;
    const auto trackView = spatial && sweepData_ && sweepData_->count ? sweepData_->bounds : view_;
    const float trackWidth = std::max(10.0f, area.Width - 97 * s);
    const float gap = 7 * s;
    if (!sliceTracks && trackView.x1 > trackView.x0) {
        for (std::size_t i = 0; i < runs_.size(); ++i) {
            const auto left = spatial ? runs_[i].x0 : shownX(runs_[i].x0);
            const auto right = spatial ? runs_[i].x1 : shownX(runs_[i].x1);
            if (!std::isfinite(left) || !std::isfinite(right) || right < trackView.x0 || left > trackView.x1) continue;
            const double middle = (std::max(trackView.x0, left) + std::min(trackView.x1, right)) * 0.5;
            const float centre = float((middle - trackView.x0) / (trackView.x1 - trackView.x0)) * trackWidth;
            const float label = measurePlain(g, utf16(runs_[i].label), 11 * s) + 16 * s;
            tracks.push_back({i, maxCoverageRows, centre, std::min(trackWidth, std::max(46 * s, label))});
        }
    }
    // Pack the label widths, then position each row's labels near their true
    // centres while reserving room for every label farther to the right.
    std::stable_sort(tracks.begin(), tracks.end(), [](const auto& a, const auto& b) { return a.width > b.width; });
    std::array<float, maxCoverageRows> used{};
    const float inlineLeft = std::max(0.f, periodRowRight_ - 83 * s + 12 * s);
    const bool inlineRow = interactive && periodRowRight_ > 0 && !tracks.empty()
        && tracks.back().width <= trackWidth - inlineLeft;
    const auto rowStart = [&](std::size_t row) { return inlineRow && row == 0 ? inlineLeft : 0.f; };
    std::size_t rowCount = 0;
    for (auto& track : tracks) {
        for (std::size_t row = 0; row < maxCoverageRows; ++row) {
            const float width = used[row] + (used[row] > 0 ? gap : 0) + track.width;
            if (width > trackWidth - rowStart(row)) continue;
            track.row = row;
            used[row] = width;
            rowCount = std::max(rowCount, row + 1);
            break;
        }
    }
    std::stable_sort(tracks.begin(), tracks.end(), [](const auto& a, const auto& b) {
        return a.row == b.row ? a.centre < b.centre : a.row < b.row;
    });
    std::array<float, maxCoverageRows> offsets{};
    offsets[0] = rowStart(0);
    for (auto& track : tracks) {
        if (track.row == maxCoverageRows) break;
        const auto row = track.row;
        const float first = offsets[row];
        const float last = std::max(first, trackWidth - used[row]);
        track.left = std::clamp(track.centre - track.width * 0.5f, first, last);
        track.y = inlineRow && row == 0 ? area.Y + periodRowY_
            : top + (7 + 15 * (row - (inlineRow ? 1 : 0))) * s;
        offsets[row] = track.left + track.width + gap;
        used[row] -= track.width + gap;
    }
    const auto belowBar = rowCount - (inlineRow ? 1 : 0);
    const float pillY = top + (15 * belowBar + (rowCount && !inlineRow ? 8 : 0)) * s;
    top = pillY + (jobs_.empty() || sliceTracks ? 0 : 20 * s);
    const Gdiplus::RectF wrap(area.X, top, area.Width, std::max(40.0f * s, area.GetBottom() - readout - top));
    const float plotPadding = (inlineRow && !spatial ? 6 : 12) * s;
    plot_ = Gdiplus::RectF(wrap.X + 83 * s, wrap.Y + plotPadding, std::max(10.0f, wrap.Width - 97 * s),
                           std::max(10.0f, wrap.Height - 52 * s - plotPadding));
    if (pixels && (plot_.GetRight() > stride || plot_.GetBottom() > area.GetBottom())) pixels = nullptr;
    if (spatial) {
        drawVolume(g);
        if (!sliceTracks) drawStripLabels(g, tracks, rowCount, pillY, true);
        if (box_ && !selectSweep_) {
            const auto& a = box_->start;
            const auto& b = box_->end;
            const Gdiplus::RectF rectangle(float(std::min(a.x,b.x)), float(std::min(a.y,b.y)),
                float(std::abs(a.x-b.x)), float(std::abs(a.y-b.y)));
            Gdiplus::Pen outline(kAccent, s);
            const auto saved = g.Save();
            g.SetClip(plot_, Gdiplus::CombineModeIntersect);
            g.DrawRectangle(&outline, rectangle.X, rectangle.Y, rectangle.Width, rectangle.Height);
            g.Restore(saved);
        }
        return;
    }
    drawPoints(g, pixels, stride, pointsInView());
    const auto visible = pointsInView();
    drawCurves(g);
    drawAxes(g);
    drawPointMarker(g);
    drawStripLabels(g, tracks, rowCount, pillY, false);
    drawReadout(g, {area.X, wrap.GetBottom(), area.Width, readout}, visible);
}

void SweepPlot::drawPointMarker(Gdiplus::Graphics& g) const {
    float x{};
    if (pointMarker_) {
        const auto value = shownX(*pointMarker_);
        if (!(value >= view_.x0 && value <= view_.x1)) return;
        x = plot_.X + float((value - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width;
    } else {
        if (!selectPoint_ || !cursor_ || !plot_.Contains(float(cursor_->x), float(cursor_->y))) return;
        x = float(cursor_->x);
    }
    Gdiplus::Pen marker(Gdiplus::Color(225, 205, 43, 49), std::max(1.0f, scale_));
    g.DrawLine(&marker, x, plot_.Y, x, plot_.GetBottom());
}

void SweepPlot::drawCurves(Gdiplus::Graphics& g) {
    if ((!showCurves_ && !showQCurves_) || !figure_ || !figure_->sweepCurves) return;
    const auto& overlay = *figure_->sweepCurves;
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    const auto project = [&](double x, double y) {
        return Gdiplus::PointF(plot_.X + float((x - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width,
            plot_.Y + float((view_.y1 - y) / (view_.y1 - view_.y0)) * plot_.Height);
    };
    const auto half = figure_->sweepWrapPeriod / 2.0;
    for (std::size_t i = 0; i < overlay.series.size(); ++i) {
        const auto& series = overlay.series[i];
        if (series.period ? !showCurves_ : !showQCurves_) continue;
        const auto& y = series.y;
        const auto& radius = series.spectralRadius;
        Gdiplus::Pen stable(kInk, scale_);
        Gdiplus::Pen unstablePen(kInk, scale_);
        styleSweepCurvePen(stable, series.period, i, false);
        styleSweepCurvePen(unstablePen, series.period, i, true);
        std::vector<Gdiplus::PointF> stroke;
        bool unstable = false;
        const auto flush = [&] {
            if (stroke.size() > 1)
                g.DrawLines(unstable ? &unstablePen : &stable, stroke.data(), static_cast<INT>(stroke.size()));
            stroke.clear();
        };
        for (std::size_t j = 1; j < y.size(); ++j) {
            const double a = shownX(series.x[j-1]), b = shownX(series.x[j]);
            double c = y[j-1], d = y[j];
            if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !std::isfinite(d)
                || std::max(a,b) < view_.x0 || std::min(a,b) > view_.x1) {
                flush();
                continue;
            }
            double otherCopy = 0;
            if (half > 0) {
                const double period = 2 * half;
                const double step = std::remainder(d - c, period);
                c = sweepWrappedValue(c, view_.y0, period);
                d = c + step;
                if (d < view_.y0) otherCopy = period;
                else if (d >= view_.y0 + period) otherCopy = -period;
            }
            const auto p = project(a, c), q = project(b, d);
            if (!(std::isfinite(p.X) && std::isfinite(p.Y) && std::isfinite(q.X) && std::isfinite(q.Y))) {
                flush();
                continue;
            }
            const bool nextUnstable = j < radius.size() && radius[j] > 1.0;
            if (unstable != nextUnstable) flush();
            unstable = nextUnstable;
            if (otherCopy != 0) {
                flush();
                auto* pen = unstable ? &unstablePen : &stable;
                g.DrawLine(pen, p, q);
                g.DrawLine(pen, project(a, c + otherCopy), project(b, d + otherCopy));
                continue;
            }
            if (!stroke.empty() && (std::abs(stroke.back().X - p.X) > 0.1f || std::abs(stroke.back().Y - p.Y) > 0.1f))
                flush();
            if (stroke.empty()) stroke.push_back(p);
            stroke.push_back(q);
        }
        flush();
    }
    g.Restore(saved);
}

// Buttons (interactive only), then the colour modes as radio buttons and the two toggles. An export
// shows the selected mode's name instead of the controls.
void SweepPlot::drawBarContents(Gdiplus::Graphics& g, const Gdiplus::RectF& area, bool interactive, float& bottom) {
    const float s = scale_, text = 13 * s, rowHeight = 30 * s;
    float x = area.X + 10 * s, y = area.Y + 8 * s;
    float wrapX = x;
    if (interactive) periodRowY_ = periodRowRight_ = 0;
    const auto place = [&](float width) {
        if (x + width > area.GetRight() - 10 * s && x > wrapX) { x = wrapX; y += rowHeight; }
        const Gdiplus::RectF r(x, y, width, rowHeight - 6 * s);
        x += width;
        return r;
    };
    const auto button = [&](int action, std::wstring tooltip, bool on = false, bool enabled = true,
                            const std::wstring& caption = L"", int cell = -1) {
        const float labelWidth = caption.empty() ? 0.0f : measureMathTextPixels(g, caption, text).Width + 8 * s;
        auto r = cell < 0 ? place(30 * s + labelWidth)
            : Gdiplus::RectF(area.X + (10 + 30 * (cell % 4)) * s,
                            area.Y + (8 + 26 * (cell / 4)) * s, 30 * s, 24 * s);
        r.X += s;
        r.Width -= 2 * s;
        Gdiplus::GraphicsPath path;
        roundRect(path, r, 5 * s);
        Gdiplus::SolidBrush face(on ? Gdiplus::Color(255, 231, 243, 255) : kButton);
        g.FillPath(&face, &path);
        Gdiplus::Pen border(on ? kAccent : kFrame, s);
        g.DrawPath(&border, &path);
        if (action == -23 && on) {
            Gdiplus::Pen shade(Gdiplus::Color(135, 28, 86, 148), s);
            g.DrawLine(&shade, r.X + 4 * s, r.Y + s, r.GetRight() - 4 * s, r.Y + s);
            g.DrawLine(&shade, r.X + s, r.Y + 4 * s, r.X + s, r.GetBottom() - 4 * s);
        }
        drawViewIcon(g, {r.X, r.Y, 28 * s, r.Height}, s, enabled ? (on ? kAccent : kInk) : kSub, action, on);
        if (!caption.empty())
            drawMathTextPixels(g, caption, {r.X + 27 * s, r.Y, labelWidth, r.Height}, text,
                               enabled ? kInkRef : kSubRef, Gdiplus::StringAlignmentNear);
        hits_.push_back({r, enabled ? action : 0, std::move(tooltip)});
    };
    const std::wstring symbol = utf16(sweepMathSymbol(xLabel_));
    if (!interactive) {
        if (modes_.size() > 1) {
            std::wstring label = L"\\text{Colour: " + utf16(modes_[mode_].name) + L"}";
            if (stripes_) label += L"\\text{, }\\Psi\\text{-clock stripes}";
            if (logAxis_) label += L"\\text{, log axis about }" + symbol + L"_{\\infty}";
            const auto size = measureMathTextPixels(g, label, text);
            const auto r = place(size.Width + 4 * s);
            drawMathTextPixels(g, label, r, text, kInkRef);
        }
        x += 10 * s;
        drawKey(g, area, x, y, rowHeight, mode_, true);
        bottom = y + rowHeight;
        if (!runs_.empty()) {   // the job board, above the plot as in the Workbench's toolbar band
            const float height = boardSize(g, runs_, jobs_, runsOpen_, s).height;
            bottom = drawBoard(g, {area.X + 10 * s, bottom, area.Width - 20 * s, height}, runs_, jobs_, runsOpen_, s,
                               lightPalette(), false) + 6 * s;
        }
        return;
    }
    const auto viewButton = [&](int cell, int action, std::wstring tip, bool on = false, bool enabled = true) {
        button(action, std::move(tip), on, enabled, L"", cell);
    };
    viewButton(0, -1, L"Reset view · Restore the full diagram. Home.");
    viewButton(1, -2, L"Back · Restore the previous view. Backspace.");
    viewButton(2, -3, spatialSweepShown() ? L"Box zoom · Drag a rectangle to zoom the camera."
        : L"Box zoom · Drag a rectangle to zoom. Wheel with Ctrl for x only or Alt for y only.", boxMode_);
    if (!spatialSweepShown() && accumulation_)
        viewButton(3, -21, L"Log distance · Show distance to the accumulation point on a log axis.", logAxis_);
    if (!spatialSweepShown() && !clock_.empty())
        viewButton(4, -20, L"Psi-clock · Shade the clock intervals.", stripes_);
    if (hasQCurves_)
        viewButton(5, -22, L"Q-curves · Show or hide validated critical-orbit images of the scalar return map.", showQCurves_);
    if (hasPCurves_)
        viewButton(6, -8, L"P-curves · Show or hide the periodic-orbit branches.", showCurves_);
    if (figure_ && figure_->sweepWrapPeriod > 0.0)
        viewButton(8, -9, !circleAvailable() ? L"Domain · The selected third axis requires Cartesian coordinates."
            : circleDomain() ? L"Domain · Circle (T¹). Unwrap the angle onto the real axis."
                             : L"Domain · Real line (ℝ). Wrap the angle around a cylinder.",
            circleDomain(), circleAvailable());
    if (figure_ && figure_->sweepVolumeSource)
        viewButton(9, -6, volumeShown() ? L"2D / 3D · 3D is on. Return to the 2D diagram."
                                       : L"2D / 3D · 2D is on. Show the third parameter.", volumeShown());
    if (volumeShown())
        viewButton(10, -7, L"Third axis · Cycle from " + volumeAxisLabel() + L".");
    auto content = area;
    if (area.Width >= 400 * s) {
        content.X += 134 * s;
        content.Width -= 134 * s;
    } else {
        y = area.Y + 86 * s;
    }
    const float rightStart = content.X + 10 * s;
    const float topLine = y;
    x = wrapX = rightStart;
    y = topLine + 52 * s;
    if (showCurves_ && hasPCurves_) {
        std::array<bool, 33> present{};
        for (const auto& series : figure_->sweepCurves->series)
            if (series.period < present.size()) present[series.period] = true;
        present[0] = false;
        const auto count = std::count(present.begin(), present.end(), true);
        const auto label = L"Period";
        const float labelWidth = measurePlain(g, label, 11 * s) + 5 * s;
        const float cell = std::clamp((content.Width - labelWidth - 28 * s) / std::max(1.0f, float(count)), 12 * s, 19 * s);
        const auto r = place(labelWidth + cell * count + 8 * s);
        periodRowY_ = r.Y - area.Y + 12 * s;
        periodRowRight_ = r.GetRight() - area.X;
        plainText(g, label, r.X, r.Y + 10 * s, 11 * s, kSub,
                  Gdiplus::StringAlignmentNear, Gdiplus::StringAlignmentCenter);
        float left = r.X + labelWidth;
        for (std::size_t period = 1; period < present.size(); ++period) {
            if (!present[period]) continue;
            Gdiplus::SolidBrush swatch(periodicColour(period, 0, 220));
            g.FillRectangle(&swatch, left, r.Y + 4 * s, cell, 5 * s);
            plainText(g, std::to_wstring(period), left + cell / 2, r.Y + 16 * s, 9 * s, kSub,
                      Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
            left += cell;
        }
    }
    const float overlayEnd = x, overlayBottom = y + rowHeight;
    y = topLine;
    x = rightStart;
    if (figure_ && !figure_->sweepRefinementSource.empty()) {
        button(-5, spatialSweepShown() ? L"Issue sweep · Drag along the projected parameter axis to queue a sweep. S."
                                      : L"Issue sweep · Drag a parameter interval to queue a new sweep. S.",
               selectSweep_, true, L"Issue sweep");
        x += 12 * s;
        const float afterSweep = x;
        if (figure_->sweepWrapPeriod > 0) {
            x = rightStart; y = topLine + 26 * s;
            button(-23, L"Select point · Inspect the trajectory at a parameter value in the flat view.",
                   selectPoint_, !spatialSweepShown(), L"Select point");
            x = std::max(x + 12 * s, afterSweep);
            y = topLine;
        }
    }
    const float radioStart = x;
    wrapX = radioStart;
    if (modes_.size() > 1)
        for (std::size_t m = 0; m < modes_.size(); ++m) {
            const std::wstring label = L"\\text{" + utf16(modes_[m].name) + L"}";
            const auto size = measureMathTextPixels(g, label, text);
            const float dot = 12 * s;
            const auto r = place(dot + 6 * s + size.Width + 6 * s);
            const float mid = r.Y + r.Height / 2;
            Gdiplus::Pen ring(m == mode_ ? kAccent : kCheckBorder, 1.2f * s);
            g.DrawEllipse(&ring, r.X, mid - dot / 2, dot, dot);
            if (m == mode_) {
                Gdiplus::SolidBrush fill(kAccent);
                g.FillEllipse(&fill, r.X + 3 * s, mid - dot / 2 + 3 * s, dot - 6 * s, dot - 6 * s);
            }
            drawMathTextPixels(g, label, {r.X + dot + 6 * s, r.Y, size.Width + 4 * s, r.Height}, text,
                               m == mode_ ? kInkRef : kSubRef);
            hits_.push_back({r, -10 - static_cast<int>(m)});
            x += 10 * s;
        }
    const bool intersectsPeriodKey = radioStart < overlayEnd && overlayEnd > rightStart;
    float keyY = y + 26 * s;
    if (intersectsPeriodKey && y > topLine) keyY = std::max(keyY, overlayBottom);
    auto keyArea = content;
    if (area.GetRight() - radioStart >= 210 * s) {
        keyArea.X = radioStart - 10 * s;
        keyArea.Width = area.GetRight() - keyArea.X;
    }
    bottom = std::max({area.Y + 86 * s, y + rowHeight, overlayBottom});
    if (modes_.size() > 1)
        for (std::size_t mode = 0; mode < modes_.size(); ++mode) {
            float keyX = keyArea.X + 10 * s, row = keyY;
            drawKey(g, keyArea, keyX, row, rowHeight, mode, mode == mode_,
                intersectsPeriodKey ? overlayBottom : 0.0f);
            bottom = std::max(bottom, row + rowHeight);
            const float period = area.Y + periodRowY_;
            if (periodRowRight_ > 0 && keyY + 12 * s <= period + 8 * s && row + 12 * s >= period - 8 * s)
                periodRowRight_ = 0;
        }
}

// The selected mode's compact key, continuing the bar's rows: per item its swatches side by side (a
// hue family or a lightness ramp) and a short text. A mode without a key lists up to twelve of its
// categories. It never adds rows of its own below the bar.
void SweepPlot::drawKey(Gdiplus::Graphics& g, const Gdiplus::RectF& area, float& x, float& y, float rowHeight,
                        std::size_t modeIndex, bool paint, float wrapBelow) {
    if (modeIndex >= modes_.size()) return;
    const auto& mode = modes_[modeIndex];
    std::vector<Mode::KeyItem> items = mode.key;
    if (items.empty()) {
        std::vector<std::size_t> entries;
        for (const auto i : mode.legend) if (i < mode.colors.size() && i < mode.counts.size() && mode.counts[i]) entries.push_back(i);
        for (std::size_t k = 0; k < entries.size() && k < 12; ++k)
            items.push_back({{mode.colors[entries[k]]}, entries[k] < mode.labels.size() ? mode.labels[entries[k]] : std::string()});
    }
    const float s = scale_, text = 12 * s, swatch = 9 * s;
    for (const auto& item : items) {
        const auto label = utf16(item.text);
        const float swatches = static_cast<float>(item.colors.size()) * (swatch + 1 * s) + (item.colors.empty() ? 0.0f : 4 * s);
        const float width = swatches + measurePlain(g, label, text) + 12 * s;
        if (x + width > area.GetRight() - 10 * s && x > area.X + 10 * s) {
            x = area.X + 10 * s;
            y = std::max(y + rowHeight, wrapBelow);
        }
        if (!paint) { x += width; continue; }
        const float mid = y + (rowHeight - 6 * s) / 2;
        float at = x;
        for (const auto rgb : item.colors) {
            Gdiplus::SolidBrush fill(Gdiplus::Color(255, (rgb >> 16) & 0xFF, (rgb >> 8) & 0xFF, rgb & 0xFF));
            g.FillRectangle(&fill, at, mid - swatch / 2, swatch, swatch);
            at += swatch + 1 * s;
        }
        plainText(g, label, x + swatches, mid, text, kSub, Gdiplus::StringAlignmentNear, Gdiplus::StringAlignmentCenter);
        x += width;
    }
}

// Above the plot, along each running chunk's strip: its % (or its failure, in red), with a
// short host tag for a remote worker ("starloom 42%"). A label that would overlap the previous one is
// left out; the job board lists every chunk.
void SweepPlot::drawStripLabels(Gdiplus::Graphics& g, const std::vector<RunTrack>& tracks,
    std::size_t rowCount, float pillY, bool spatial) {
    if (!rowCount && jobs_.empty()) return;
    const double first = spatial && spatialParameterAxis_ ? spatialParameterAxis_->first : view_.x0;
    const double last = spatial && spatialParameterAxis_ ? spatialParameterAxis_->last : view_.x1;
    if (!(last > first)) return;
    const float s = scale_, text = 11 * s;
    const auto project = [&](double x) {
        return plot_.X + float(((spatial ? x : shownX(x)) - first) / (last - first)) * plot_.Width;
    };
    const auto saved = g.Save();
    const float top = rowCount ? tracks.front().y - 8 * s : pillY;
    g.SetClip(Gdiplus::RectF(plot_.X, top, plot_.Width, plot_.GetBottom() - top),
        Gdiplus::CombineModeIntersect);
    std::size_t leaderIndex = 0;
    for (const auto& track : tracks) {
        const auto& run = runs_[track.index];
        const float rawLeft = project(run.x0), rawRight = project(run.x1);
        if (rawRight < plot_.X || rawLeft > plot_.GetRight()) continue;
        const auto colour = sweepRunColour(run.sweepId);
        Gdiplus::Pen edge(Gdiplus::Color(136, colour.GetR(), colour.GetG(), colour.GetB()), s);
        Gdiplus::Pen leader(Gdiplus::Color(147, colour.GetR(), colour.GetG(), colour.GetB()), 1.1f * s);
        for (const float x : {rawLeft, rawRight})
            if (x >= plot_.X && x <= plot_.GetRight()) {
                if (!spatial) {
                    edge.SetDashStyle(Gdiplus::DashStyleDot);
                    g.DrawLine(&edge, x, plot_.Y, x, plot_.GetBottom());
                    edge.SetDashStyle(Gdiplus::DashStyleSolid);
                }
                g.DrawLine(&edge, x, plot_.Y - 3 * s, x, plot_.Y + 3 * s);
            }
        if (track.row < rowCount) {
            const float fromY = track.y + 6 * s;
            const float centre = plot_.X + track.left + track.width * 0.5f;
            const float left = std::max(plot_.X, rawLeft), right = std::min(plot_.GetRight(), rawRight);
            const float fraction = (static_cast<float>(leaderIndex++) + 0.5f) / std::max(1.f, float(tracks.size()));
            const float branchY = fromY + (plot_.Y - fromY) * (0.23f + 0.54f * fraction);
            g.DrawLine(&leader, centre, fromY, centre, branchY);
            g.DrawLine(&leader, std::min(left, centre), branchY, std::max(right, centre), branchY);
            g.DrawLine(&leader, left, branchY, left, plot_.Y);
            g.DrawLine(&leader, right, branchY, right, plot_.Y);
        }
    }
    for (const auto& track : tracks) {
        if (track.row >= rowCount) break;
        const auto& run = runs_[track.index];
        const float left = plot_.X + track.left;
        const float trackY = track.y;
        Gdiplus::SolidBrush face(Gdiplus::Color(250, 255, 255, 255));
        g.FillRectangle(&face, left, trackY - 7 * s, track.width, 13 * s);
        const auto colour = sweepRunColour(run.sweepId);
        Gdiplus::Pen pending(Gdiplus::Color(150, 111, 122, 135), 2 * s);
        Gdiplus::Pen published(colour, 2 * s);
        const float start = left + 3 * s, end = std::max(start, left + track.width - 3 * s);
        const float lineY = trackY + 4 * s;
        g.DrawLine(&pending, start, lineY, end, lineY);
        const auto bar = [&](double x) {
            const double span = run.x1 - run.x0;
            return span > 0 ? start + float(std::clamp((x - run.x0) / span, 0.0, 1.0)) * (end - start) : start;
        };
        for (const auto& [a, b] : run.published) {
            if (a < b) g.DrawLine(&published, bar(a), lineY, bar(b), lineY);
        }
        const auto card = g.Save();
        g.SetClip(Gdiplus::RectF(left, trackY - 7 * s, track.width, 12 * s), Gdiplus::CombineModeIntersect);
        plainText(g, utf16(run.label), left + track.width * 0.5f, trackY - 2 * s, text, kInk,
            Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
        g.Restore(card);
    }
    g.Restore(saved);
    std::vector<std::pair<float, const Figure::SweepJob*>> order;
    for (const auto& job : jobs_) {
        const float x = (project(job.x0) + project(job.x1)) / 2;
        if (x >= plot_.X && x <= plot_.GetRight()) order.push_back({x, &job});
    }
    std::sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    const auto palette = lightPalette();
    float lastPill = -1e9f;
    for (const auto& [x, job] : order) {
        const bool publishing = job->status.rfind("Publishing", 0) == 0;
        std::wstring label = job->failed ? utf16(job->status) : publishing ? L"Publishing" : percentText(job->fraction);
        if (!job->host.empty() && !job->failed) label = utf16(shortHost(job->host)) + L" " + label;
        const float w = measurePlain(g, label, text) + 8 * s, h = 15 * s;
        const float left = std::clamp(x - w / 2, plot_.X + 1, std::max(plot_.X + 1, plot_.GetRight() - w - 1));
        if (left < lastPill + 3 * s) continue;
        lastPill = left + w;
        const Gdiplus::RectF pill(left, pillY + 3 * s, w, h);
        Gdiplus::GraphicsPath path; roundRect(path, pill, 4 * s);
        Gdiplus::SolidBrush face(Gdiplus::Color(225, 255, 255, 255)); g.FillPath(&face, &path);
        Gdiplus::Pen border(job->failed ? palette.failing : palette.running, 1.0f * s); g.DrawPath(&border, &path);
        plainText(g, label, pill.X + pill.Width / 2, pill.Y + h / 2, text, job->failed ? palette.failing : palette.running,
                  Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
    }
}

void SweepPlot::drawPoints(Gdiplus::Graphics& g, std::uint32_t* pixels, int stride, std::size_t visible) {
    const int ox = static_cast<int>(std::lround(plot_.X)), oy = static_cast<int>(std::lround(plot_.Y));
    const int pw = std::max(1, static_cast<int>(std::lround(plot_.Width)));
    const int ph = std::max(1, static_cast<int>(std::lround(plot_.Height)));
    std::vector<std::uint32_t> local;
    std::uint32_t* base = pixels;
    int pitch = stride;
    if (pixels) g.Flush(Gdiplus::FlushIntentionSync);   // the background is in the buffer before blending
    else { local.assign(static_cast<std::size_t>(pw) * ph, 0xFFFFFFFFu); base = local.data(); pitch = pw; }
    const int offX = pixels ? ox : 0, offY = pixels ? oy : 0;
    const double sx = pw / (view_.x1 - view_.x0), sy = ph / (view_.y1 - view_.y0);
    const auto pixelColumn = [&](double x, bool upper) {
        const double projected = (x - view_.x0) * sx;
        if (!(projected > 0)) return 0;
        if (projected >= pw) return pw;
        return static_cast<int>(upper ? std::ceil(projected) : std::floor(projected));
    };
    // Clock and job strips are constant vertically. Composite one background row,
    // then copy it into the plot before blending the sample raster.
    std::vector<std::uint32_t> strip(pw, 0xffffffffu);
    bool striped = false;
    // Psi-clock: every other interval between successive flips and merges, faintly shaded.
    if (stripes_ && clock_.size() > 1)
        for (std::size_t k = 0; k + 1 < clock_.size(); k += 2) {
            const int a = pixelColumn(shownX(clock_[k]), false);
            const int b = pixelColumn(shownX(clock_[k + 1]), true);
            if (a >= b) continue;
            striped = true;
            for (int px = a; px < b; ++px) {
                const std::uint32_t d = strip[px];
                const int db = d & 0xFF, dg = (d >> 8) & 0xFF, dr = (d >> 16) & 0xFF;
                strip[px] = 0xFF000000u | static_cast<std::uint32_t>(dr - dr / 16) << 16
                    | static_cast<std::uint32_t>(dg - dg / 20) << 8 | static_cast<std::uint32_t>(db - db / 40);
            }
        }
    // Shade pending coverage behind the samples, then mark the current chunk.
    const auto shade = [&](double x0, double x1, int R, int G, int Bc, int alpha) {
        const auto left = shownX(x0), right = shownX(x1);
        if (right < view_.x0 || left > view_.x1) return;
        const int a = pixelColumn(left, false);
        const int b = std::min(pw, std::max(a + 2, pixelColumn(right, true)));
        if (b <= 0 || a >= pw) return;
        striped = true;
        for (int px = a; px < b; ++px) {
            const std::uint32_t d = strip[px];
            const int db = d & 0xFF, dg = (d >> 8) & 0xFF, dr = (d >> 16) & 0xFF;
            strip[px] = 0xFF000000u | static_cast<std::uint32_t>(dr + (((R - dr) * alpha) >> 8)) << 16
                | static_cast<std::uint32_t>(dg + (((G - dg) * alpha) >> 8)) << 8
                | static_cast<std::uint32_t>(db + (((Bc - db) * alpha) >> 8));
        }
    };
    // Grey covers the union of pending intervals. Each sweep clears its own published intervals.
    std::vector<std::pair<double, double>> planned;
    for (const auto& run : runs_) {
        double next = run.x0;
        for (const auto& [a, b] : run.published) {
            if (a > next) planned.emplace_back(next, std::min(a, run.x1));
            next = std::max(next, b);
        }
        if (next < run.x1) planned.emplace_back(next, run.x1);
    }
    std::sort(planned.begin(), planned.end());
    for (std::size_t k = 0; k < planned.size();) {
        double a = planned[k].first, b = planned[k].second;
        for (++k; k < planned.size() && planned[k].first <= b; ++k) b = std::max(b, planned[k].second);
        if (a < b) shade(a, b, 0x8c, 0x95, 0x9f, 36);
    }
    for (const auto& job : jobs_) {
        if (job.failed) shade(job.x0, job.x1, 0xd6, 0x3a, 0x32, 84);   // about 0.33
        else shade(job.x0, job.x1, 0x2f, 0xa8, 0x65, 72);              // about 0.28
    }
    if (striped) for (int py = 0; py < ph; ++py)
        std::copy(strip.begin(), strip.end(), base + static_cast<std::size_t>(offY + py) * pitch + offX);
    // Grid lines sit below the samples. Painting a light grid over a capped
    // scatter raster used to wash out occupied pixels along every tick.
    const auto gridPixel = [](std::uint32_t pixel) {
        constexpr auto mask = 0x00ffffffu;
        return 0xff000000u | ((pixel & mask) - ((pixel >> 5) & 0x00070707u));
    };
    forSweepTicks(view_.x0, view_.x1, pw + 58 * scale_, 110 * scale_, [&](double x, double) {
        const int col = pixelColumn(x, false);
        if (col >= pw) return;
        for (int py = 0; py < ph; ++py) {
            auto& pixel = base[static_cast<std::size_t>(offY + py) * pitch + offX + col];
            pixel = gridPixel(pixel);
        }
    });
    forSweepTicks(view_.y0, view_.y1, ph + 10 * scale_, 60 * scale_, [&](double y, double) {
        const auto row = static_cast<int>((view_.y1 - y) * sy);
        if (row < 0 || row >= ph) return;
        auto* start = base + static_cast<std::size_t>(offY + row) * pitch + offX;
        for (int px = 0; px < pw; ++px) start[px] = gridPixel(start[px]);
    });
    const int r = visible < 3000 ? 3 : visible < 20000 ? 2 : 1;
    const int rr = std::max(1, static_cast<int>(std::lround(r * scale_ * 0.75)));
    const int a = visible < 20000 ? 230 : 141;   // 0.9 and 0.55 of 256
    const double x0 = view_.x0 - shownOrigin_, y1 = view_.y1;
    static const std::vector<std::uint32_t> noColors;
    static const std::vector<std::uint16_t> noCategories;
    const auto& colors = modes_.empty() ? noColors : modes_[mode_].colors;
    const auto& categories = modes_.empty() || mode_ >= categories_.size() ? noCategories : categories_[mode_];
    const double period = figure_ ? figure_->sweepWrapPeriod : 0;
    if (!sweepData_) for (std::size_t i = 0; i < x_.size(); ++i) {
        const double fx = (x_[i] - x0) * sx, fy = (y1 - sweepWrappedValue(y_[i], view_.y0, period)) * sy;
        if (!(fx >= 0 && fy >= 0 && fx < pw && fy < ph)) continue;
        const std::uint32_t rgb = i < categories.size() && categories[i] < colors.size() ? colors[categories[i]] : 0xB8B8B8u;
        const int R = (rgb >> 16) & 0xFF, G = (rgb >> 8) & 0xFF, Bc = rgb & 0xFF;
        const int px = static_cast<int>(fx), py = static_cast<int>(fy);
        for (int dy = 0; dy < rr && py + dy < ph; ++dy) {
            std::uint32_t* row = base + static_cast<std::size_t>(offY + py + dy) * pitch + offX + px;
            for (int dx = 0; dx < rr && px + dx < pw; ++dx) {
                const std::uint32_t d = row[dx];
                const int db = d & 0xFF, dg = (d >> 8) & 0xFF, dr = (d >> 16) & 0xFF;
                row[dx] = 0xFF000000u | static_cast<std::uint32_t>(dr + (((R - dr) * a) >> 8)) << 16
                    | static_cast<std::uint32_t>(dg + (((G - dg) * a) >> 8)) << 8
                    | static_cast<std::uint32_t>(db + (((Bc - db) * a) >> 8));
            }
        }
    }
    if (!pixels) {
        Gdiplus::Bitmap bitmap(pw, ph, pw * 4, PixelFormat32bppRGB, reinterpret_cast<BYTE*>(local.data()));
        const auto interpolation = g.GetInterpolationMode();
        const auto offset = g.GetPixelOffsetMode();
        g.SetInterpolationMode(Gdiplus::InterpolationModeNearestNeighbor);
        g.SetPixelOffsetMode(Gdiplus::PixelOffsetModeHalf);
        g.DrawImage(&bitmap, ox, oy, pw, ph);
        g.SetInterpolationMode(interpolation); g.SetPixelOffsetMode(offset);
    }
    if (sweepData_) drawLodPoints(g, pixels, stride);
}

void SweepPlot::drawAxes(Gdiplus::Graphics& g) {
    const float s = scale_, tick = 12 * s;
    const auto smoothing = g.GetSmoothingMode();
    g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
    Gdiplus::Font tickFont(L"Segoe UI", tick, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::SolidBrush tickInk(kSub);
    Gdiplus::StringFormat tickFormat;
    tickFormat.SetLineAlignment(Gdiplus::StringAlignmentCenter);
    tickFormat.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    const auto tickText = [&](const std::wstring& label, float x, float y, Gdiplus::StringAlignment alignment) {
        tickFormat.SetAlignment(alignment);
        const Gdiplus::RectF labelArea(x - 400, y - 40, 800, 80);
        g.DrawString(label.c_str(), -1, &tickFont, labelArea, &tickFormat, &tickInk);
    };
    const float left = plot_.X, right = plot_.GetRight(), top = plot_.Y, bottom = plot_.GetBottom();
    forSweepTicks(view_.x0, view_.x1, plot_.Width + 58 * s, 110 * s, [&](double v, double xs) {
        const int xd = decimals(xs);
        const float x = static_cast<float>(left + (v - view_.x0) / (view_.x1 - view_.x0) * plot_.Width);
        std::wstring label = sweepNumberText(v, xd);
        if (logAxis_ && accumulation_) {   // |parameter - accumulation| = 10^(|v| - kDecades)
            const double decades = std::abs(v) - 7.0;
            label = std::abs(v) < 1e-9 ? sweepNumberText(*accumulation_, 7)
                : (v < 0 ? L"\u2212" : L"+") + std::wstring(L"1e") + sweepNumberText(decades, decimals(xs));
        }
        tickText(label, x, bottom + 14 * s, Gdiplus::StringAlignmentCenter);
    });
    forSweepTicks(view_.y0, view_.y1, plot_.Height + 10 * s, 60 * s, [&](double v, double ys) {
        const float y = static_cast<float>(top + (view_.y1 - v) / (view_.y1 - view_.y0) * plot_.Height);
        const double period = figure_ ? figure_->sweepWrapPeriod : 0;
        tickText(sweepNumberText(sweepWrappedValue(v, -period / 2, period), decimals(ys)),
            left - 6 * s - 400, y, Gdiplus::StringAlignmentFar);
    });
    Gdiplus::Pen frame(kFrame, 1.0f);
    g.DrawRectangle(&frame, left, top, plot_.Width - 1, plot_.Height - 1);
    g.SetSmoothingMode(smoothing);
    const auto xName = logAxis_ && accumulation_
        ? L"\\text{log scale: }" + utf16(sweepMathSymbol(xLabel_)) + L" - " + utf16(sweepMathSymbol(xLabel_)) + L"_{\\infty}"
        : xLabel_ == "gamma" ? L"\\text{Normalized driving amplitude }\\gamma"
        : utf16(sweepMathLabel(xLabel_));
    const auto yName = yLabel_ == "theta (wrapped)" ? L"\\text{Wrapped angle }\\theta\\text{ (rad)}"
                                                   : utf16(sweepMathLabel(yLabel_));
    drawMathTextPixels(g, xName, {left, bottom + 23 * s, plot_.Width, 22 * s},
                       14 * s, kInkRef, Gdiplus::StringAlignmentCenter);
    const auto labelTransform = g.Save();
    g.TranslateTransform(left - 64 * s, top + plot_.Height / 2);
    g.RotateTransform(-90);
    drawMathTextPixels(g, yName, {-plot_.Height / 2, -10 * s, plot_.Height, 20 * s}, 14 * s,
                       kInkRef, Gdiplus::StringAlignmentCenter);
    g.Restore(labelTransform);
    if (box_) {
        Gdiplus::Pen dashed(kAccent, 1.0f * s);
        const Gdiplus::REAL pattern[]{4.0f, 3.0f};
        dashed.SetDashPattern(pattern, 2);
        const float bx = std::clamp(float(std::min(box_->start.x, box_->end.x)), left, right);
        const float ex = std::clamp(float(std::max(box_->start.x, box_->end.x)), left, right);
        const float by = selectSweep_ ? top : float(std::min(box_->start.y, box_->end.y));
        const float ey = selectSweep_ ? bottom : float(std::max(box_->start.y, box_->end.y));
        if (selectSweep_) {
            Gdiplus::SolidBrush selection(Gdiplus::Color(32, kAccent.GetR(), kAccent.GetG(), kAccent.GetB()));
            g.FillRectangle(&selection, bx, by, ex - bx, ey - by);
        }
        g.DrawRectangle(&dashed, bx, by, ex - bx, ey - by);
    }
}

void SweepPlot::drawReadout(Gdiplus::Graphics& g, const Gdiplus::RectF& strip, std::size_t visible) {
    const float s = scale_, text = 13 * s;
    const auto gamma = utf16(sweepMathSymbol(xLabel_)), theta = utf16(sweepMathSymbol(yLabel_));
    const double span = view_.x1 - view_.x0;
    const int rd = decimals(span / 10) + 1;
    const double p0 = parameterOf(view_.x0), p1 = parameterOf(view_.x1);
    const int pd = decimals(std::max(std::abs(p1 - p0), 1e-12) / 10) + 1;
    std::wstring line = gamma + L" " + sweepNumberText(p0, logAxis_ ? pd : rd) + L" to " + sweepNumberText(p1, logAxis_ ? pd : rd)
        + L"  \u00b7  " + sweepCountText(visible) + L" points in view";
    if (detailPending()) line = gamma + L" " + sweepNumberText(p0, rd) + L" to " + sweepNumberText(p1, rd) + L"  \u00b7  refining detail";
    if (raster_ && !raster_->error.empty()) line += L"  \u00b7  " + utf16(raster_->error);
    if (cursor_ && plot_.Contains(static_cast<float>(cursor_->x), static_cast<float>(cursor_->y))) {
        const double period = figure_ ? figure_->sweepWrapPeriod : 0;
        line = gamma + L" = " + sweepNumberText(parameterOf(dataX(cursor_->x)), logAxis_ ? 10 : decimals(span / 1000)) + L", " + theta + L" = "
            + sweepNumberText(sweepWrappedValue(dataY(cursor_->y), -period / 2, period),
                decimals((view_.y1 - view_.y0) / 1000)) + L"  \u00b7  " + line;
    }
    if (!notice_.empty()) line = L"\\text{" + notice_ + L"}";
    if (selectSweep_) line = L"\\text{Drag horizontally to select a sweep range. Esc cancels.}";
    const Gdiplus::RectF left(strip.X + 10 * s, strip.Y, strip.Width * 0.62f, strip.Height);
    drawMathTextPixels(g, line, left, text, kSubRef);
    drawReadoutTitle(g, {strip.X + strip.Width * 0.6f, strip.Y, strip.Width * 0.4f - 10 * s, strip.Height}, text);
    (void)kInk;
}

void drawSweepFigure(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                     const std::optional<AxisLimits>& limits) {
    SweepPlot plot;
    plot.load(figure, {});
    if (limits) plot.setView({limits->xMin, limits->xMax, limits->yMin, limits->yMax});
    plot.paint(graphics, nullptr, 0, card, false);
}

}  // namespace dsl
