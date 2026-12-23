// Drawing of the sweep plot (SweepPlot.hpp), matched to the HTML explorer
// (research figure pages built by the sweep-trial explorer template): a bar of buttons, colour-mode
// radio buttons and toggles, the mode's legend, the plot with nice ticks and the axis names inside the frame, and a readout strip.
// Samples are blended into the pixel buffer directly: D += (C - D) a per pixel, a = 0.9 with fewer
// than 20 000 samples in view and 0.55 otherwise, in squares of 3, 2 or 1 px (fewer than 3 000,
// fewer than 20 000, more) times the display scale.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"
#include "SweepPlotTicks.hpp"
#include "PointMovieButtons.hpp"
#include "dynsyslab_viewer/BoardButton.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"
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
    const auto curveStroke = [&](std::uint32_t vivid, std::uint32_t muted) {
        Gdiplus::Pen curve(Gdiplus::Color(ink.GetValue() == kSub.GetValue() ? muted : vivid), 1.55f * s);
        curve.SetStartCap(Gdiplus::LineCapRound);
        curve.SetEndCap(Gdiplus::LineCapRound);
        g.DrawBezier(&curve, x + 9*s, y + 12.6f*s, x + 13.6f*s, y + 13.4f*s,
                     x + 12.1f*s, y + 3.1f*s, x + 17.4f*s, y + 3.4f*s);
    };
    switch (action) {
    case -1:
        drawResetIcon(g, pen, x, y, s);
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
        g.DrawEllipse(&pen, x + .5f*s, y + 2*s, 6.6f*s, 10.7f*s);
        line({{4.4f,9.6f},{7.4f,13.8f}});
        curveStroke(0xff783790, 0xff66517a);
        break;
    case -8:
        line({{1,14},{1,2},{4.9f,2},{6.7f,3.5f},{6.7f,6.5f},{4.9f,8},{1,8}});
        curveStroke(0xffac4032, 0xff805247);
        break;
    case -31:   // capital lambda
        line({{2,14},{8,2},{14,14}});
        break;
    case -29:
        line({{1,2},{1,14}}); line({{6.9f,2},{1,8},{6.9f,14}});
        curveStroke(0xff186a58, 0xff46685f);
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
    case -32:   // three rows into one
        line({{1,3},{5,3},{8,8},{15,8}}); line({{1,8},{8,8}}); line({{1,13},{5,13},{8,8}}); line({{12,5},{15,8},{12,11}});
        break;
    case -23:
        line({{4,2},{4,13},{7,10},{10,15}});
        line({{4,2},{13,10},{8,10}});
        break;
    case -24:
        line({{2,11},{5,9},{7,5},{10,4},{13,7}});
        g.DrawEllipse(&pen, x + 8*s, y + 6*s, 5*s, 5*s);
        line({{12,10},{15,13}});
        break;
    case -30:   // intervals that shrink by a constant ratio
        line({{1,12},{15,12}}); line({{1,9},{1,15}}); line({{9,9},{9,15}}); line({{13,9},{13,15}}); line({{15,9},{15,15}});
        line({{3,7},{6,1},{9,7},{3,7}});
        break;
    case -21:
        line({{2,2},{2,14},{14,14}}); line({{4,4},{6,8},{9,10},{13,11}});
        break;
    }
}

}  // namespace

std::map<std::string, Gdiplus::Color> sweepRunColours(std::vector<std::string> ids) {
    constexpr std::uint32_t palette[]{0x004da0,0xa12437,0x006d5e,0x7b37a0,0x994700,0x34651b,
        0x805915,0xa62070,0x0b637f,0x4d4689,0x95462c,0x3b576d};
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    std::array<bool, std::size(palette)> claimed{};
    std::map<std::string, Gdiplus::Color> result;
    for (const auto& id : ids) {
        const auto preferred = std::hash<std::string>{}(id) % std::size(palette);
        auto index = preferred;
        while (claimed[index]) {
            index = (index+1) % std::size(palette);
            if (index == preferred) break;
        }
        claimed[index] = true;
        result.emplace(id, Gdiplus::Color(0xff000000u | palette[index]));
    }
    return result;
}

void styleSweepCurvePen(Gdiplus::Pen& pen, std::size_t period, std::size_t fallback, bool unstable,
                        bool reflectedCritical) {
    if (reflectedCritical) {
        const float dash[]{4.0f, 5.0f};
        pen.SetColor(Gdiplus::Color(183, 95, 58, 143));
        pen.SetDashPattern(dash, 2);
        return;
    }
    pen.SetColor(period ? periodicColour(period, fallback, unstable ? 146 : 185)
                        : Gdiplus::Color(175, 41, 44, 49));
    if (period) {
        const float dash[]{unstable ? 2.7f : 5.0f, unstable ? 9.0f : 7.0f};
        pen.SetDashPattern(dash, 2);
    } else if (unstable) pen.SetDashStyle(Gdiplus::DashStyleDash);
}

void SweepPlot::paintDiagram(Gdiplus::Graphics& g, std::uint32_t* pixels, int stride, const Gdiplus::RectF& area,
                      bool interactive, bool backgroundRaster) {
    interactive_ = interactive;
    backgroundRaster_ = interactive || backgroundRaster;
    const float s = scale_;
    if (pixels && area.X == 0 && area.Width == float(stride)) {
        g.Flush(Gdiplus::FlushIntentionSync);
        std::fill_n(pixels + std::size_t(area.Y) * stride, std::size_t(area.Height) * stride, kBackground.GetValue());
    } else {
        Gdiplus::SolidBrush background(kBackground);
        g.FillRectangle(&background, area);
    }
    hits_.clear();
    float top = area.Y;
    if (bare_) { periodRowY_ = periodRowRight_ = 0; legendBounds_ = {}; top += 6 * s; }
    else drawBar(g, area, interactive, top);
    const float controlsBottom = top;
    if (interactive && !bare_) drawCurveSearchClock(g);
    drawProvenanceKey(g, area);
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
    const float readout = interactive && spatialSweepShown() ? 22 * s : 0.f;
    constexpr std::size_t maxCoverageRows = 8, bottomStart = 6;
    constexpr std::size_t bottomRows = maxCoverageRows - bottomStart;
    const bool stableSheet = interactive && figure_ && figure_->sweep().sweepVolumeSource && !spatialSweepShown();
    const auto usableCoverageRows = stableSheet ? std::size_t{1} : bottomStart;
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
            const float label = labels_.width(g, utf16(runs_[i].label), 11 * s) + 16 * s;
            tracks.push_back({i, maxCoverageRows, centre, std::min(trackWidth, std::max(46 * s, label))});
        }
    }
    // Pack the label widths, then position each row's labels near their true
    // centres while reserving room for every label farther to the right.
    std::stable_sort(tracks.begin(), tracks.end(), [](const auto& a, const auto& b) { return a.width > b.width; });
    std::array<float, maxCoverageRows> used{};
    const float inlineLeft = std::max(0.f, periodRowRight_ - 83 * s + 12 * s);
    // Beside the last row of buttons only: with a legend or constants under that row, the lines to the strips would cross them.
    const bool inlineRow = interactive && periodRowRight_ > 0 && !tracks.empty() && controlsBottom - area.Y - periodRowY_ < 24 * s
        && tracks.back().width <= trackWidth - inlineLeft;
    const auto rowStart = [&](std::size_t row) { return inlineRow && row == 0 ? inlineLeft : 0.f; };
    std::size_t rowCount = 0, bottomCount = 0;
    for (auto& track : tracks) {
        const auto& current = runs_[track.index];
        bool overlapsTop = false, overlapsBottom = false;
        for (const auto& placed : tracks) {
            if (placed.row == maxCoverageRows) continue;
            const auto& other = runs_[placed.index];
            const double shared = std::min(current.x1, other.x1) - std::max(current.x0, other.x0);
            const double span = std::max(current.x1, other.x1) - std::min(current.x0, other.x0);
            if (shared <= .45 * span) continue;
            if (placed.below) overlapsBottom = true;
            else overlapsTop = true;
        }
        const auto placeOnSide = [&](bool below) {
            const auto begin = below ? bottomStart : 0;
            const auto end = below ? maxCoverageRows : usableCoverageRows;
            for (std::size_t row = begin; row < end; ++row) {
                const float width = used[row] + (used[row] > 0 ? gap : 0) + track.width;
                if (width > trackWidth - rowStart(row)) continue;
                track.row = row; track.below = below; used[row] = width;
                if (below) bottomCount = std::max(bottomCount, row - bottomStart + 1);
                else rowCount = std::max(rowCount, row + 1);
                return true;
            }
            return false;
        };
        const bool startBelow = !overlapsBottom || overlapsTop;
        if (!placeOnSide(startBelow)) placeOnSide(!startBelow);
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
        track.y = track.below ? 18 * s + 15 * s * (row - bottomStart) : inlineRow && row == 0 ? area.Y + periodRowY_
            : controlsBottom + (5 + 15 * (row - (inlineRow ? 1 : 0))) * s;
        offsets[row] = track.left + track.width + gap;
        used[row] -= track.width + gap;
    }
    const bool inlineRowUsed = inlineRow && rowCount > 0;
    const auto belowBar = rowCount - (inlineRowUsed ? 1 : 0);
    if (!spatial) top = controlsBottom + (36 + 13 * (stableSheet ? 1 : belowBar)) * s;
    const auto reservedRows = stableSheet ? bottomRows : bottomCount;
    const float bottomChrome = (spatial ? 52 : reservedRows ? 28 + (reservedRows - 1) * 15 : 10) * s;
    const Gdiplus::RectF wrap(area.X, top, area.Width, std::max(40.0f * s, area.GetBottom() - readout - top));
    const float plotPadding = (spatial ? 12 : 2) * s;
    plot_ = Gdiplus::RectF(wrap.X + 83 * s, wrap.Y + plotPadding, std::max(10.0f, wrap.Width - 97 * s),
                           std::max(10.0f, wrap.Height - bottomChrome - plotPadding));
    if (pixels && (plot_.GetRight() > stride || plot_.GetBottom() > area.GetBottom())) pixels = nullptr;
    if (spatial) {
        drawVolume(g);
        if (interactive && volumeShown()) drawOrientation(g);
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
    selection_->draw(g, selectionView());
    drawCurves(g);
    drawConstants(g);
    for (auto& track : tracks) if (track.below) track.y += plot_.GetBottom();
    std::vector<Gdiplus::RectF> axisText;
    drawAxes(g, axisText);
    drawStripLabels(g, tracks, plot_.Y - 40 * s, axisText);
    drawPointMarker(g);
    drawPointBifurcations(g);
}

// Buttons (interactive only), then the colour modes as radio buttons and the two toggles. An export
// shows the selected mode's name instead of the controls.
void SweepPlot::drawBarContents(Gdiplus::Graphics& g, const Gdiplus::RectF& area, bool interactive, float& bottom) {
    const float s = scale_, text = 13 * s, rowHeight = 30 * s;
    float x = area.X + 10 * s, y = area.Y + 8 * s;
    float wrapX = x;
    if (interactive) {
        periodRowY_ = periodRowRight_ = 0;
        legendBounds_ = {};
    }
    const auto place = [&](float width) {
        if (x + width > area.GetRight() - 10 * s && x > wrapX) { x = wrapX; y += rowHeight; }
        const Gdiplus::RectF r(x, y, width, rowHeight - 6 * s);
        x += width;
        return r;
    };
    int maxCell = -1;   // the toolbar grid is four wide; its height follows the last row in use
    const auto button = [&](int action, std::wstring tooltip, bool on = false, bool enabled = true,
                            const std::wstring& caption = L"", int cell = -1) {
        const float labelWidth = caption.empty() ? 0.0f : measureMathTextPixels(g, caption, text).Width + 8 * s;
        maxCell = std::max(maxCell, cell);
        auto r = cell < 0 ? place(30 * s + labelWidth)
            : Gdiplus::RectF(area.X + (10 + 30 * (cell % 4)) * s,
                            area.Y + (8 + 26 * (cell / 4)) * s, 30 * s, 24 * s);
        r.X += s;
        r.Width -= 2 * s;
        boardbutton::drawFace(g, r, s, on);
        if (action == -23 && on) {
            Gdiplus::Pen shade(Gdiplus::Color(135, 28, 86, 148), s);
            g.DrawLine(&shade, r.X + 4 * s, r.Y + s, r.GetRight() - 4 * s, r.Y + s);
            g.DrawLine(&shade, r.X + s, r.Y + 4 * s, r.X + s, r.GetBottom() - 4 * s);
        }
        const bool clock = action == -24 && curveSearchBusy_;
        if (!clock)
            drawViewIcon(g, {r.X, r.Y, 28 * s, r.Height}, s, enabled ? (on ? kAccent : kInk) : kSub, action, on);
        if (!caption.empty())
            drawMathTextPixels(g, caption, {r.X + 27 * s, r.Y, labelWidth, r.Height}, text,
                               enabled ? kInkRef : kSubRef, Gdiplus::StringAlignmentNear);
        hits_.push_back({r, enabled ? action : 0, std::move(tooltip), clock});
    };
    const std::wstring symbol = utf16(sweepMathSymbol(xLabel_));
    if (!interactive) {
        if (modes_.size() > 1) {
            std::wstring label = L"\\text{Colour: " + utf16(modes_[mode_].name) + L"}";
            if (stripes_) label += L"\\text{, }\\Psi\\text{-clock stripes}";
            if (showConstants_) label += L"\\text{, cascade constants}";
            if (logAxis_) label += L"\\text{, log axis about }" + symbol + L"_{\\infty}";
            const auto size = measureMathTextPixels(g, label, text);
            const auto r = place(size.Width + 4 * s);
            drawMathTextPixels(g, label, r, text, kInkRef);
        }
        x += 10 * s;
        drawKey(g, area, x, y, rowHeight, mode_, true);
        bottom = y + rowHeight;
        bottom = std::max(bottom, drawConstantsSummary(g, area.X + 10 * s, bottom, area.GetRight() - 10 * s) + 4 * s);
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
        : L"Box zoom · Drag a rectangle to zoom. Wheel with Shift for x only or Ctrl for y only.", boxMode_);
    if (!centres_.empty() || sweepData_)
        viewButton(3, -21, L"Log distance · Distance to accumulation points: of the selected cascades, or the outermost in view.", logAxis_);
    if (!clock_.empty())
        viewButton(4, -20, L"Psi-clock · Shade the clock intervals.", stripes_);
    if (hasConstants())
        viewButton(11, -30, L"Constants · Mark the flips, band merges and accumulation point, the ratios that tend to δ, ρ and α, and where theory expects a change.",
                   showConstants_, !spatialSweepShown());
    // P and Q keep their places on a page whose curves have not been searched for yet.
    const bool searchable = figure_ && !figure_->sweep().sweepRefinementSource.empty() && figure_->sweep().sweepWrapPeriod > 0;
    if (hasQCurves_ || searchable)
        viewButton(5, -22, hasQCurves_ ? L"Q-curves · Show or hide validated critical-orbit images of the scalar return map."
            : L"Q-curves · None on this page yet. Find curves looks for them.", hasQCurves_ && showQCurves_, hasQCurves_);
    if (hasPCurves_ || searchable)
        viewButton(6, -8, hasPCurves_ ? L"P-curves · Show or hide the periodic-orbit branches."
            : L"P-curves · None on this page yet. Find curves looks for them.", hasPCurves_ && showCurves_, hasPCurves_);
    if (hasKCurves_)
        viewButton(12, -29, L"K-curves · Show or hide reflected critical images of the return map.", showKCurves_);
    if (figure_ && figure_->sweep().sweepLyapunov && !spatialSweepShown())
        viewButton(7, -31, L"Λ · Show the Lyapunov exponent under the diagram, on the same parameter axis.", showLyapunov_);
    if (figure_ && figure_->sweep().sweepWrapPeriod > 0.0)
        viewButton(8, -9, !circleAvailable() ? L"Domain · The selected third axis requires Cartesian coordinates."
            : circleDomain() ? L"Domain · Circle (T¹). Unwrap the angle onto the real axis."
                             : L"Domain · Real line (ℝ). Wrap the angle around a cylinder.",
            circleDomain(), circleAvailable());
    if (figure_ && figure_->sweep().sweepVolumeSource)
        viewButton(9, -6, volumeShown() ? L"2D / 3D · 3D is on. Return to the 2D diagram."
                                       : L"2D / 3D · 2D is on. Show the third parameter.", volumeShown());
    if (volumeShown())
        viewButton(10, -7, L"Third axis · Cycle from " + volumeAxisLabel() + L".");
    auto content = area;
    if (area.Width >= 400 * s) {
        content.X += 134 * s;
        content.Width -= 134 * s;
    } else {
        y = area.Y + (8 + 26 * (maxCell / 4 + 1)) * s;
    }
    const float rightStart = content.X + 10 * s;
    const float topLine = y;
    x = wrapX = rightStart;
    y = topLine + 52 * s;
    if (searchable) {
        button(-24, curveSearchBusy_ ? L"Find curves · Searching this sheet"
               : L"Find curves · Search this sheet for periodic orbits and validated critical images.",
               curveSearchBusy_, !curveSearchBusy_ && !spatialSweepShown() && !figure_->sweep().sweepRefinementSlice);
        x += 10 * s;
    }
    if (hasPCurves_ && x + 62 * s < area.GetRight()) {
        std::array<bool, 33> present{};
        for (const auto& series : figure_->sweep().sweepCurves->series)
            if (series.period < present.size()) present[series.period] = true;
        present[0] = false;
        const auto count = std::count(present.begin(), present.end(), true);
        const auto label = L"Period";
        const float labelWidth = measurePlain(g, label, 11 * s) + 5 * s;
        const float available = std::max(1.f, area.GetRight() - 18 * s - x - labelWidth);
        const float cell = std::min(19 * s, available / std::max(1.0f, float(count)));
        const Gdiplus::RectF r(x, y, labelWidth + cell * count + 8 * s, rowHeight - 6 * s);
        x += r.Width;
        periodRowY_ = r.Y - area.Y + 12 * s;
        periodRowRight_ = r.GetRight() - area.X;
        // Keep the job-label row anchored while the overlay is hidden.
        if (showCurves_) {
            plainText(g, label, r.X, r.Y + 10 * s, 11 * s, kSub,
                      Gdiplus::StringAlignmentNear, Gdiplus::StringAlignmentCenter);
            float left = r.X + labelWidth;
            for (std::size_t period = 1; period < present.size(); ++period) {
                if (!present[period]) continue;
                Gdiplus::SolidBrush swatch(periodicColour(period, 0, 220));
                g.FillRectangle(&swatch, left, r.Y + 4 * s, cell, 5 * s);
                if (cell >= 9 * s)
                    plainText(g, std::to_wstring(period), left + cell / 2, r.Y + 16 * s, 9 * s, kSub,
                              Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
                left += cell;
            }
        }
    }
    const float overlayBottom = y + rowHeight;
    y = topLine;
    x = rightStart;
    if (figure_ && !figure_->sweep().sweepRefinementSource.empty()) {
        button(-5, spatialSweepShown() ? L"Issue sweep · Drag along the projected parameter axis to queue a sweep. S."
                                      : L"Issue sweep · Drag a parameter interval to queue a new sweep. S.",
               selectSweep_, true);
        const bool several = figure_->sweep().sweepModes.size() && figure_->sweep().sweepModes.front().legend.size() > 1;
        button(-32, several ? L"Consolidate sweeps \u00b7 Treat every sweep of this diagram as one, and combine their files so that it loads faster."
                            : L"Consolidate sweeps \u00b7 This diagram is one sweep already.", false, several);
        x += 12 * s;
        const float afterSweep = x;
        if (figure_->sweep().sweepWrapPeriod > 0) {
            x = rightStart; y = topLine + 26 * s;
            button(-23, L"Select point · Inspect the trajectory at a parameter value in the flat view.",
                   selectPoint_, !spatialSweepShown());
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
    if (modes_.size() <= 1 && figure_ && figure_->sweep().sweepColoursPending) {
        // The colour labels are still being read: the modes are named, greyed, so the bar does not change when they arrive.
        for (const char* name : {"Address", "Band count", "Slowest resonance", "Attractor identity", "Ergodic component"}) {
            const std::wstring label = L"\\text{" + utf16(name) + L"}";
            const auto size = measureMathTextPixels(g, label, text);
            const float dot = 12 * s;
            const auto r = place(dot + 6 * s + size.Width + 6 * s);
            const float mid = r.Y + r.Height / 2;
            Gdiplus::Pen ring(Gdiplus::Color(255, 205, 210, 218), 1.2f * s);
            g.DrawEllipse(&ring, r.X, mid - dot / 2, dot, dot);
            drawMathTextPixels(g, label, {r.X + dot + 6 * s, r.Y, size.Width + 4 * s, r.Height}, text, RGB(160, 168, 178));
            hits_.push_back({r, 0, L"Colour labels are being read. The modes follow in a moment."});
            x += 10 * s;
        }
    }
    float keyY = y + 26 * s;
    if (y > topLine) keyY = std::max(keyY, overlayBottom);
    auto keyArea = content;
    if (area.GetRight() - radioStart >= 210 * s) {
        keyArea.X = radioStart - 10 * s;
        keyArea.Width = area.GetRight() - keyArea.X;
    }
    bottom = std::max({area.Y + (8 + 26 * std::max(3, maxCell / 4 + 1)) * s, y + rowHeight, overlayBottom});
    // The constants' sequences: right of the buttons, below the key, above the axis title.
    const bool roomRight = area.GetRight() - radioStart >= 210 * s;
    const float summaryTop = roomRight ? keyY + rowHeight - 4 * s : std::max(keyY + rowHeight - 4 * s, overlayBottom);
    const float summaryBottom = drawConstantsSummary(g, roomRight ? radioStart : keyArea.X + 10 * s, summaryTop, area.GetRight() - 10 * s);
    if (summaryBottom > summaryTop) {
        bottom = std::max(bottom, summaryBottom + 4 * s);
        // The first row of job labels may sit beside the period row, but not over these lines.
        const float period = area.Y + periodRowY_;
        if (summaryTop < period + 10 * s && summaryBottom > period - 10 * s) periodRowRight_ = 0;
    }
    if (modes_.size() > 1)
        for (std::size_t mode = 0; mode < modes_.size(); ++mode) {
            float keyX = keyArea.X + 10 * s, row = keyY;
            if (mode == 0 && modes_[mode].name == "Sweep") {
                if (mode == mode_)
                    layoutProvenanceKey(g, {keyX - area.X, row - area.Y,
                        std::max(0.f, keyArea.GetRight() - keyX - 10 * s), rowHeight - 6 * s});
            } else drawKey(g, keyArea, keyX, row, rowHeight, mode, mode == mode_, overlayBottom);
            bottom = std::max(bottom, row + rowHeight);
            const float period = area.Y + periodRowY_;
            if (periodRowRight_ > 0 && keyY + 12 * s <= period + 8 * s && row + 12 * s >= period - 8 * s)
                periodRowRight_ = 0;
        }
}

void SweepPlot::layoutProvenanceKey(Gdiplus::Graphics& g, const Gdiplus::RectF& bounds) {
    legendBounds_ = bounds;
    legendEntries_.clear();
    const auto& mode = modes_.front();
    const float s = scale_;
    float width = 0;
    for (const auto index : mode.legend) {
        if (index >= mode.labels.size() || index >= mode.colors.size() || mode.labels[index].empty()) continue;
        auto label = utf16(mode.labels[index]);
        const float next = width + measurePlain(g, label, 12 * s) + 26 * s;
        legendEntries_.push_back({std::move(label), mode.colors[index], width, next});
        width = next;
    }
    const auto maximum = L"+" + std::to_wstring(legendEntries_.size()) + L" more";
    const float counter = std::min(bounds.Width * 0.55f, measurePlain(g, maximum, 12 * s) + 8 * s);
    legendWidth_ = width > bounds.Width ? bounds.Width - counter : bounds.Width;
    legendLimit_ = std::max(0.f, width - legendWidth_);
    legendOffset_ = std::clamp(legendOffset_, 0.f, legendLimit_);
}

void SweepPlot::drawProvenanceKey(Gdiplus::Graphics& g, const Gdiplus::RectF& plotArea) {
    legendHit_ = {};
    if (!interactive_ || legendBounds_.Width <= 0 || legendEntries_.empty()) return;
    auto bounds = legendBounds_;
    bounds.X += plotArea.X;
    bounds.Y += plotArea.Y;
    legendHit_ = bounds;
    const float s = scale_, mid = bounds.Y + bounds.Height / 2;
    const auto saved = g.Save();
    g.SetClip(Gdiplus::RectF(bounds.X, bounds.Y, legendWidth_, bounds.Height), Gdiplus::CombineModeIntersect);
    const float last = legendOffset_ + legendWidth_;
    const auto start = std::upper_bound(legendEntries_.begin(), legendEntries_.end(), legendOffset_,
        [](float offset, const auto& entry) { return offset < entry.end; });
    std::size_t visible = 0;
    for (auto entry = start; entry != legendEntries_.end() && entry->start < last; ++entry) {
        const float x = bounds.X + entry->start - legendOffset_;
        Gdiplus::SolidBrush fill(Gdiplus::Color(0xff000000u | entry->color));
        g.FillRectangle(&fill, x, mid - 4.5f * s, 9 * s, 9 * s);
        plainText(g, entry->label, x + 14 * s, mid, 12 * s, kSub,
            Gdiplus::StringAlignmentNear, Gdiplus::StringAlignmentCenter);
        if (entry->start >= legendOffset_ && entry->end - 12 * s <= last) ++visible;
    }
    g.Restore(saved);
    if (legendLimit_ > 0) {
        const auto counterClip = g.Save();
        g.SetClip(Gdiplus::RectF(bounds.X + legendWidth_, bounds.Y, bounds.Width - legendWidth_, bounds.Height),
            Gdiplus::CombineModeIntersect);
        const auto label = L"+" + std::to_wstring(legendEntries_.size() - visible) + L" more";
        plainText(g, label, bounds.GetRight(), mid, 12 * s, kSub,
            Gdiplus::StringAlignmentFar, Gdiplus::StringAlignmentCenter);
        g.Restore(counterClip);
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
    float pillY, const std::vector<Gdiplus::RectF>& axisText) {
    if (tracks.empty() && jobs_.empty()) return;
    const double first = view_.x0, last = view_.x1;
    if (!(last > first)) return;
    const float s = scale_, text = 11 * s;
    const auto project = [&](double x) {
        return plot_.X + float((shownX(x) - first) / (last - first)) * plot_.Width;
    };
    const auto saved = g.Save();
    float top = pillY, bottom = plot_.GetBottom();
    std::vector<std::string> ids;
    for (const auto& track : tracks) {
        if (track.row >= 8) continue;
        top = std::min(top, track.y - 8 * s);
        bottom = std::max(bottom, track.y + 8 * s);
        ids.push_back(runs_[track.index].sweepId);
    }
    const auto colours = sweepRunColours(std::move(ids));
    g.SetClip(Gdiplus::RectF(plot_.X, top, plot_.Width, bottom - top), Gdiplus::CombineModeIntersect);
    const auto leaders = g.Save();
    for (const auto& label : axisText) g.ExcludeClip(label);
    std::size_t leaderIndex = 0;
    for (const auto& track : tracks) {
        if (track.row >= 8) continue;
        const auto& run = runs_[track.index];
        const float rawLeft = project(run.x0), rawRight = project(run.x1);
        if (rawRight < plot_.X || rawLeft > plot_.GetRight()) continue;
        const auto colour = colours.at(run.sweepId);
        Gdiplus::Pen edge(Gdiplus::Color(136, colour.GetR(), colour.GetG(), colour.GetB()), s);
        Gdiplus::Pen leader(Gdiplus::Color(147, colour.GetR(), colour.GetG(), colour.GetB()), 1.1f * s);
        const float attachment = track.below ? plot_.GetBottom() : plot_.Y;
        for (const float x : {rawLeft, rawRight})
            if (x >= plot_.X && x <= plot_.GetRight()) {
                // Antialiasing dots over the full height costs more than the rest of a frame.
                const auto previous = g.GetSmoothingMode();
                if (interactive_) g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
                edge.SetDashStyle(Gdiplus::DashStyleDot);
                g.DrawLine(&edge, x, plot_.Y, x, plot_.GetBottom());
                edge.SetDashStyle(Gdiplus::DashStyleSolid);
                g.SetSmoothingMode(previous);
                g.DrawLine(&edge, x, attachment - 3 * s, x, attachment + 3 * s);
            }
        {
            const float fromY = track.y + (track.below ? -7 : 6) * s;
            const float centre = plot_.X + track.left + track.width * 0.5f;
            const float left = std::max(plot_.X, rawLeft), right = std::min(plot_.GetRight(), rawRight);
            const float fraction = (static_cast<float>(leaderIndex++) + 0.5f) / std::max(1.f, float(tracks.size()));
            const float branchY = track.below
                ? fromY + (attachment - fromY) * (0.23f + 0.54f * fraction)
                : fromY + std::max(0.f, attachment - 37 * s - fromY) * fraction;
            g.DrawLine(&leader, centre, fromY, centre, branchY);
            g.DrawLine(&leader, std::min(left, centre), branchY, std::max(right, centre), branchY);
            g.DrawLine(&leader, left, branchY, left, attachment);
            g.DrawLine(&leader, right, branchY, right, attachment);
        }
    }
    g.Restore(leaders);
    for (const auto& track : tracks) {
        if (track.row >= 8) break;
        const auto& run = runs_[track.index];
        const float left = plot_.X + track.left;
        const float trackY = track.y;
        Gdiplus::SolidBrush face(Gdiplus::Color(250, 255, 255, 255));
        g.FillRectangle(&face, left, trackY - 7 * s, track.width, 13 * s);
        const auto colour = colours.at(run.sweepId);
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
        if (interactive_) labels_.plain(g, utf16(run.label), left + track.width * 0.5f, trackY - 2 * s, text, colour,
            Gdiplus::StringAlignmentCenter);
        else plainText(g, utf16(run.label), left + track.width * 0.5f, trackY - 2 * s, text, colour,
            Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
        g.Restore(card);
    }
    g.Restore(saved);
    std::vector<std::pair<float, const SweepFigure::SweepJob*>> order;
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
        const Gdiplus::RectF pill(left, pillY + 3 * s, w, h);
        if (std::any_of(axisText.begin(), axisText.end(), [&](const auto& bounds) { return bounds.IntersectsWith(pill); }))
            continue;
        lastPill = left + w;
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
    forSweepAxisTicks(logAxis_ ? &centres_ : nullptr, view_.x0, view_.x1, pw + 58 * scale_, 110 * scale_, [&](double x, double, const auto*) {
        const int col = pixelColumn(x, false);
        if (col >= pw) return;
        for (int py = 0; py < ph; ++py) {
            auto& pixel = base[static_cast<std::size_t>(offY + py) * pitch + offX + col];
            pixel = gridPixel(pixel);
        }
    });
    const double valuePeriod = figure_ ? figure_->sweep().sweepWrapPeriod : 0;
    forSweepValueTicks(view_.y0, view_.y1, ph + 10 * scale_, 60 * scale_, valuePeriod, [&](double y, double, int) {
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
    const double period = figure_ ? figure_->sweep().sweepWrapPeriod : 0;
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

void SweepPlot::drawAxes(Gdiplus::Graphics& g, std::vector<Gdiplus::RectF>& horizontalText) {
    const float s = scale_, tick = 12 * s;
    const auto smoothing = g.GetSmoothingMode();
    g.SetSmoothingMode(Gdiplus::SmoothingModeNone);
    Gdiplus::Font tickFont(L"Segoe UI", tick, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
    Gdiplus::SolidBrush tickInk(kSub);
    Gdiplus::StringFormat tickFormat;
    tickFormat.SetLineAlignment(Gdiplus::StringAlignmentCenter);
    tickFormat.SetFormatFlags(Gdiplus::StringFormatFlagsNoWrap);
    const auto tickText = [&](const std::wstring& label, float x, float y, Gdiplus::StringAlignment alignment) {
        if (interactive_) {
            labels_.plain(g, label, alignment == Gdiplus::StringAlignmentFar ? x + 400 : x, y, tick, kSub, alignment);
            return;
        }
        tickFormat.SetAlignment(alignment);
        const Gdiplus::RectF labelArea(x - 400, y - 40, 800, 80);
        g.DrawString(label.c_str(), -1, &tickFont, labelArea, &tickFormat, &tickInk);
    };
    const float left = plot_.X, right = plot_.GetRight(), top = plot_.Y, bottom = plot_.GetBottom();
    forSweepAxisTicks(logAxis_ ? &centres_ : nullptr, view_.x0, view_.x1, plot_.Width + 58 * s, 110 * s, [&](double v, double xs, const auto* centre) {
        const int xd = decimals(xs);
        const float x = static_cast<float>(left + (v - view_.x0) / (view_.x1 - view_.x0) * plot_.Width);
        std::wstring label = sweepNumberText(v, xd);
        if (centre) {   // |parameter - centre| = 10^(|u| - decades)
            const double u = v - centre->shown, decades = std::abs(u) - centre->decades;
            label = std::abs(u) < 1e-9 ? sweepNumberText(centre->at, int(centre->decades))
                : (u < 0 ? L"\u2212" : L"+") + std::wstring(L"1e") + sweepNumberText(decades, decimals(xs));
        }
        const float tickY = top - 10 * s;
        if (!runs_.empty() || !jobs_.empty()) {
            const float width = measurePlain(g, label, tick) + 4 * s;
            horizontalText.emplace_back(x - width / 2, tickY - 8 * s, width, 16 * s);
        }
        tickText(label, x, tickY, Gdiplus::StringAlignmentCenter);
    });
    const double period = figure_ ? figure_->sweep().sweepWrapPeriod : 0;
    forSweepValueTicks(view_.y0, view_.y1, plot_.Height + 10 * s, 60 * s, period, [&](double v, double ys, int end) {
        const float y = static_cast<float>(top + (view_.y1 - v) / (view_.y1 - view_.y0) * plot_.Height);
        tickText(end ? std::wstring(end < 0 ? L"\u2212" : L"") + L"\u03c0" : sweepNumberText(sweepWrappedValue(v, -period / 2, period), decimals(ys)),
            left - 6 * s - 400, y, Gdiplus::StringAlignmentFar);
    });
    Gdiplus::Pen frame(kFrame, 1.0f);
    g.DrawRectangle(&frame, left, top, plot_.Width - 1, plot_.Height - 1);
    g.SetSmoothingMode(smoothing);
    const auto xName = logAxis_
        ? L"\\text{log scale: }" + utf16(sweepMathSymbol(xLabel_)) + L" - " + utf16(sweepMathSymbol(xLabel_)) + L"_{\\infty}"
              + (centres_.size() > 1 ? L"\\text{ of the nearest cascade}" : L"")
        : xLabel_ == "gamma" ? L"\\text{Normalized driving amplitude }\\gamma"
        : utf16(sweepMathLabel(xLabel_));
    const auto yName = yLabel_ == "theta (wrapped)" ? L"\\text{Angle }\\theta\\text{ (rad)}"
                                                   : utf16(sweepMathLabel(yLabel_));
    const float titleTop = top - 36 * s;
    if (!runs_.empty() || !jobs_.empty()) {
        const auto textSize = measureMathTextPixels(g, xName, 14 * s);
        const float width = std::min(plot_.Width, textSize.Width + 8 * s);
        horizontalText.emplace_back(left + (plot_.Width - width) / 2, titleTop, width, 18 * s);
    }
    if (interactive_) {
        labels_.math(g, xName, {left, titleTop, plot_.Width, 18 * s}, 14 * s, kInkRef, Gdiplus::StringAlignmentCenter);
        labels_.math(g, yName, {left - 74 * s, top, 20 * s, plot_.Height}, 14 * s, kInkRef, Gdiplus::StringAlignmentCenter, true);
    } else {
    drawMathTextPixels(g, xName, {left, titleTop, plot_.Width, 18 * s},
                       14 * s, kInkRef, Gdiplus::StringAlignmentCenter);
    const auto labelTransform = g.Save();
    g.TranslateTransform(left - 64 * s, top + plot_.Height / 2);
    g.RotateTransform(-90);
    drawMathTextPixels(g, yName, {-plot_.Height / 2, -10 * s, plot_.Height, 20 * s}, 14 * s,
                       kInkRef, Gdiplus::StringAlignmentCenter);
    g.Restore(labelTransform);
    }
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

void drawSweepFigure(Gdiplus::Graphics& graphics, const Figure& figure, const Gdiplus::RectF& card,
                     const std::optional<AxisLimits>& limits) {
    SweepPlot plot;
    plot.load(figure, {});
    if (limits) plot.setView({limits->xMin, limits->xMax, limits->yMin, limits->yMax});
    plot.paint(graphics, nullptr, 0, card, false);
}

}  // namespace dsl
