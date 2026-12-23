// What the sweep plot draws over its samples: the curves of periodic orbits and critical values, the marker of a
// selected parameter or range, and the clock of a running curve search.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"
#include "TorusOrbitStyle.hpp"

#include "SweepBoard.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {
namespace {
const Gdiplus::Color kInk(255, 0x1a, 0x1a, 0x1a), kAccent(255, 0x25, 0x7d, 0xe0);
}

bool SweepPlot::setCurveSearchBusy(bool busy) {
    if (curveSearchBusy_ == busy) return false;
    curveSearchBusy_ = busy;
    barImage_.reset();
    return true;
}

std::optional<RECT> SweepPlot::curveSearchClockBounds() const {
    if (!curveSearchBusy_) return {};
    const auto hit = std::find_if(hits_.begin(), hits_.end(), [](const Hit& entry) { return entry.busyClock; });
    if (hit == hits_.end()) return {};
    const float s = scale_, x = hit->rect.X + 14 * s, y = hit->rect.Y + hit->rect.Height / 2;
    return RECT{LONG(std::floor(x - 9*s)), LONG(std::floor(y - 9*s)),
                LONG(std::ceil(x + 9*s)), LONG(std::ceil(y + 9*s))};
}

void SweepPlot::drawCurveSearchClock(Gdiplus::Graphics& g) const {
    const auto bounds = curveSearchClockBounds();
    if (!bounds) return;
    const float s = scale_, x = (bounds->left + bounds->right) / 2.0f,
                y = (bounds->top + bounds->bottom) / 2.0f;
    const auto state = g.Save();
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    Gdiplus::SolidBrush face(Gdiplus::Color(255, 231, 243, 255));
    g.FillRectangle(&face, float(bounds->left), float(bounds->top),
                    float(bounds->right - bounds->left), float(bounds->bottom - bounds->top));
    Gdiplus::Pen rim(kAccent, 1.25f * s), hands(kAccent, 1.4f * s);
    hands.SetEndCap(Gdiplus::LineCapRound);
    g.DrawEllipse(&rim, x - 6.4f*s, y - 6.4f*s, 12.8f*s, 12.8f*s);
    const double angle = 6.283185307179586 * double(GetTickCount64() % 1400) / 1400.0;
    g.DrawLine(&hands, x, y, x - 2.5f*s, y - 1.3f*s);
    g.DrawLine(&hands, x, y, x + float(std::sin(angle))*4.2f*s, y - float(std::cos(angle))*4.2f*s);
    g.Restore(state);
}

bool SweepPlot::paintCurveSearchClock(HDC target, const RECT& update) const {
    const auto bounds = curveSearchClockBounds();
    if (!bounds || update.left < bounds->left || update.top < bounds->top
        || update.right > bounds->right || update.bottom > bounds->bottom) return false;
    Gdiplus::Graphics graphics(target);
    drawCurveSearchClock(graphics);
    return true;
}

// The red parameter line (or selected range) on another plot sharing the parameter axis (the Lyapunov strip).
void SweepPlot::drawPointMarkerIn(Gdiplus::Graphics& g, const Gdiplus::RectF& frame) const {
    Gdiplus::Pen marker(Gdiplus::Color(225, 205, 43, 49), std::max(1.0f, scale_));
    const auto x = [&](double parameter) {
        return plot_.X + float((shownX(parameter) - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width;
    };
    if (pointRange_) {
        const float a = x(pointRange_->first), b = x(pointRange_->second);
        Gdiplus::SolidBrush fill(Gdiplus::Color(24, 205, 43, 49));
        const Gdiplus::RectF range(std::min(a, b), frame.Y, std::abs(b - a), frame.Height);
        g.FillRectangle(&fill, range);
        g.DrawRectangle(&marker, range);
        return;
    }
    float at{};
    if (pointMarker_) at = x(*pointMarker_);
    else {
        const bool inside = cursor_ && (plot_.Contains(float(cursor_->x), float(cursor_->y))
            || lyapunovRect_.Contains(float(cursor_->x), float(cursor_->y)));
        if (!selectPoint_ || !inside) return;
        at = adhere_ && snap_ ? x(*snap_) : float(cursor_->x);
    }
    g.DrawLine(&marker, at, frame.Y, at, frame.GetBottom());
}

std::wstring SweepPlot::eventName(double parameter) const {
    if (!figure_ || !figure_->sweep().sweepCascade) return {};
    const auto& c = *figure_->sweep().sweepCascade;
    const auto same = [&](double v) { return std::abs(v - parameter) <= 1e-12 * std::max(1.0, std::abs(parameter)); };
    for (std::size_t i = 0; i < c.flips.size(); ++i) if (same(c.flips[i])) return L"flip " + std::to_wstring(i + 1);
    for (std::size_t i = 0; i < c.merges.size(); ++i) if (same(c.merges[i])) return L"band merge " + std::to_wstring(i + 1);
    if (c.accumulation && same(*c.accumulation)) return L"accumulation point";
    if (c.zeroFlip && same(*c.zeroFlip)) return L"zero flip";
    if (c.zeroMerge && same(*c.zeroMerge)) return L"zero merge";
    for (std::size_t i = 0; i < clock_.size(); ++i) if (stripes_ && same(clock_[i])) return L"clock mark";
    return {};
}

// "γ = 1.02899 · flip 3" beside the pointer while Select point is on or Ctrl is held; the name appears when the line has snapped.
void SweepPlot::drawPointTooltip(Gdiplus::Graphics& g) {
    if (!(selectPoint_ || adhere_) || !cursor_ || (pointDrag_ && !(adhere_ && snap_)) || spatialSweepShown()) return;
    const bool inPlot = plot_.Contains(float(cursor_->x), float(cursor_->y));
    if (!inPlot && !lyapunovRect_.Contains(float(cursor_->x), float(cursor_->y))) return;
    const double value = pointParameter(*cursor_);
    if (!std::isfinite(value)) return;
    wchar_t number[48];
    swprintf(number, 48, L"%.9g", value);
    // The symbol is the last word of the axis label ("Normalized driving amplitude γ").
    const auto space = xLabel_.find_last_of(' ');
    const auto symbol = sweepboard::utf16(space == std::string::npos ? xLabel_ : xLabel_.substr(space + 1));
    std::wstring text = (symbol.empty() ? std::wstring(L"parameter") : symbol) + L" = " + number;
    if (adhere_ && snap_) if (auto name = eventName(*snap_); !name.empty()) text += L"  \u00b7  " + name;
    const float s = scale_, width = labels_.width(g, text, 12 * s) + 14 * s, height = 20 * s;
    const float x = std::min(float(cursor_->x) + 12 * s, plot_.GetRight() - width);
    const float y = std::clamp(float(cursor_->y) - 28 * s, plot_.Y + 2 * s, lyapunovRect_.GetBottom() - height);
    Gdiplus::SolidBrush face(Gdiplus::Color(245, 255, 255, 255));
    Gdiplus::Pen edge(Gdiplus::Color(255, 0xc2, 0xc2, 0xc2), 1.0f);
    g.FillRectangle(&face, x, y, width, height);
    g.DrawRectangle(&edge, x, y, width, height);
    labels_.plain(g, text, x + 7 * s, y + height / 2, 12 * s, Gdiplus::Color(255, 0x1a, 0x1a, 0x1a), Gdiplus::StringAlignmentNear);
}

void SweepPlot::drawPointMarker(Gdiplus::Graphics& g) const {
    Gdiplus::Pen marker(Gdiplus::Color(225, 205, 43, 49), std::max(1.0f, scale_));
    if (pointRange_) {
        const auto a = shownX(pointRange_->first), b = shownX(pointRange_->second);
        const auto first = std::max(view_.x0, std::min(a, b));
        const auto last = std::min(view_.x1, std::max(a, b));
        if (!(last > first)) return;
        const auto x = [&](double value) {
            return plot_.X + float((value - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width;
        };
        const Gdiplus::RectF range(x(first), plot_.Y, x(last) - x(first), plot_.Height);
        Gdiplus::SolidBrush fill(Gdiplus::Color(24, 205, 43, 49));
        g.FillRectangle(&fill, range);
        g.DrawRectangle(&marker, range);
        if (pointPlayback_) {
            const auto value = shownX(pointPlayback_->parameter);
            if (value >= first && value <= last) {
                const auto saved = g.Save();
                g.SetClip(plot_, Gdiplus::CombineModeIntersect);
                const auto currentX = x(value);
                Gdiplus::Pen cursor(Gdiplus::Color(240, 151, 18, 31), 1.8f * scale_);
                Gdiplus::SolidBrush crossing(Gdiplus::Color(255, 195, 35, 50));
                g.DrawLine(&cursor, currentX, plot_.Y, currentX, plot_.GetBottom());
                const double period = figure_->sweep().sweepWrapPeriod;
                const float radius = 3.5f * scale_;
                for (const auto ordinate : pointPlayback_->ordinates) {
                    const auto wrapped = sweepWrappedValue(ordinate, view_.y0, period);
                    if (wrapped < view_.y0 || wrapped > view_.y1) continue;
                    const auto y = plot_.Y + float((view_.y1 - wrapped) / (view_.y1 - view_.y0)) * plot_.Height;
                    g.FillEllipse(&crossing, currentX - radius, y - radius, 2 * radius, 2 * radius);
                }
                g.Restore(saved);
            }
        }
        return;
    }
    float x{};
    if (pointMarker_) {
        const auto value = shownX(*pointMarker_);
        if (!(value >= view_.x0 && value <= view_.x1)) return;
        x = plot_.X + float((value - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width;
    } else {
        if (!selectPoint_ || !cursor_ || !plot_.Contains(float(cursor_->x), float(cursor_->y))) return;
        x = adhere_ && snap_ ? plot_.X + float((shownX(*snap_) - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width
                             : float(cursor_->x);
    }
    g.DrawLine(&marker, x, plot_.Y, x, plot_.GetBottom());
}

void SweepPlot::drawPointBifurcations(Gdiplus::Graphics& g) const {
    if (!pointBifurcations_ || !pointBifurcations_->display->bifurcations || !pointMarker_ || pointRange_ || !figure_ || spatialSweepShown()) return;
    const double period = figure_->sweep().sweepWrapPeriod;
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    for (const auto& event : pointBifurcations_->bifurcations) {
        const auto x = shownX(event.parameter);
        if (!(x >= view_.x0 && x <= view_.x1)) continue;
        for (const auto ordinate : event.ordinates) {
            const auto y = period > 0 ? sweepWrappedValue(ordinate, view_.y0, period) : ordinate;
            if (y < view_.y0 || y > view_.y1) continue;
            drawBifurcationMarker(g, event.kind, plot_.X + float((x - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width,
                                  plot_.Y + float((view_.y1 - y) / (view_.y1 - view_.y0)) * plot_.Height, 4 * scale_);
        }
    }
    g.Restore(saved);
}

void SweepPlot::drawCurves(Gdiplus::Graphics& g) {
    if ((!showCurves_ && !showQCurves_ && !showKCurves_) || !figure_ || !figure_->sweep().sweepCurves) return;
    const auto& overlay = *figure_->sweep().sweepCurves;
    const auto saved = g.Save();
    g.SetClip(plot_, Gdiplus::CombineModeIntersect);
    const auto project = [&](double x, double y) {
        return Gdiplus::PointF(plot_.X + float((x - view_.x0) / (view_.x1 - view_.x0)) * plot_.Width,
            plot_.Y + float((view_.y1 - y) / (view_.y1 - view_.y0)) * plot_.Height);
    };
    const auto half = figure_->sweep().sweepWrapPeriod / 2.0;
    for (std::size_t i = 0; i < overlay.series.size(); ++i) {
        const auto& series = overlay.series[i];
        const bool visible = series.reflectedCritical ? showKCurves_ : (series.period ? showCurves_ : showQCurves_);
        if (!visible) continue;
        const auto& y = series.y;
        const auto& radius = series.spectralRadius;
        Gdiplus::Pen stable(kInk, scale_);
        Gdiplus::Pen unstablePen(kInk, scale_);
        styleSweepCurvePen(stable, series.period, i, false, series.reflectedCritical);
        styleSweepCurvePen(unstablePen, series.period, i, true, series.reflectedCritical);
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
}  // namespace dsl
