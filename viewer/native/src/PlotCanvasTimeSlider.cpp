// The canvas's time slider (Payload::timeSlider): a track along the bottom whose thumb sets a time. That time is a dot on every
// curve coloured by time (its state then) and a vertical line through every plot against time, so the phase plane and the time
// series are read together.
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"

#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace dsl {
namespace {
bool againstTime(const Figure& figure) { return figure.kind == "time"; }
bool timed(const Trace& trace) { return trace.encoding == "time" && !trace.colorValues.empty(); }
}  // namespace

int PlotCanvas::timeSliderHeight() const {
    return payload_ && payload_->timeSlider && timeSpan() ? theme::scalePixels(window_, 34) : 0;
}

// From the first time to the last over the curves coloured by time and the plots against time.
std::optional<std::pair<double, double>> PlotCanvas::timeSpan() const {
    if (!payload_ || !payload_->timeSlider) return std::nullopt;
    double low = std::numeric_limits<double>::infinity(), high = -low;
    const auto include = [&](const std::vector<double>& values) {
        for (const double v : values) if (std::isfinite(v)) { low = std::min(low, v); high = std::max(high, v); }
    };
    for (const auto& figure : payload_->figures)
        for (const auto& trace : figure.traces) {
            if (timed(trace)) include(trace.colorValues);
            else if (againstTime(figure)) include(trace.x);
        }
    if (!(high > low)) return std::nullopt;
    return std::make_pair(low, high);
}

void PlotCanvas::drawTimeSlider(Gdiplus::Graphics& graphics, int width, int top) {
    const auto span = timeSpan();
    if (!span || !cursorTime_) return;
    const auto px = [&](int v) { return float(theme::scalePixels(window_, v)); };
    const float left = px(16), right = float(width) - px(110), y = float(top) + px(17);
    sliderTrack_ = {LONG(left), LONG(top), LONG(std::max(left + 1, right)), LONG(top + timeSliderHeight())};
    const double fraction = std::clamp((*cursorTime_ - span->first) / (span->second - span->first), 0.0, 1.0);
    const float at = left + float(fraction) * (right - left);
    Gdiplus::Pen track(theme::color(theme::plotGrid), px(4)), done(theme::color(theme::accent), px(4));
    track.SetStartCap(Gdiplus::LineCapRound); track.SetEndCap(Gdiplus::LineCapRound);
    done.SetStartCap(Gdiplus::LineCapRound); done.SetEndCap(Gdiplus::LineCapRound);
    graphics.DrawLine(&track, left, y, right, y);
    if (at > left) graphics.DrawLine(&done, left, y, at, y);
    Gdiplus::SolidBrush thumb(theme::color(sliderHeld_ ? theme::accentStrong : theme::accent));
    Gdiplus::Pen ring(theme::color(theme::plotBackground), px(2));
    const float r = px(7);
    graphics.FillEllipse(&thumb, at - r, y - r, 2 * r, 2 * r);
    graphics.DrawEllipse(&ring, at - r, y - r, 2 * r, 2 * r);
    char value[48]{};
    std::snprintf(value, sizeof value, "t = %.4g", *cursorTime_);
    const std::wstring text(value, value + std::char_traits<char>::length(value));
    drawMathText(graphics, text, {right + px(12), y - px(11), px(96), px(22)}, fonts_->body, theme::plotText, Gdiplus::StringAlignmentNear);
}

// The state at the slider's time on each curve coloured by time, and the line at that time on a plot against time.
void PlotCanvas::drawTimeCursor(Gdiplus::Graphics& graphics, const Figure& figure, const PlotTransform& t) const {
    if (!cursorTime_ || figure.kind == "three_d" || !(t.xMax > t.xMin)) return;
    const double time = *cursorTime_;
    const auto x = [&](double value) { return float(t.left + (value - t.xMin) / (t.xMax - t.xMin) * t.width); };
    const auto state = graphics.Save();
    graphics.SetClip(Gdiplus::RectF(float(t.left), float(t.top), float(t.width), float(t.height)), Gdiplus::CombineModeIntersect);
    if (againstTime(figure) && time >= t.xMin && time <= t.xMax) {
        Gdiplus::Pen line(theme::color(theme::accentStrong, 220), 1.6f);
        line.SetDashStyle(Gdiplus::DashStyleDash);
        graphics.DrawLine(&line, x(time), float(t.top), x(time), float(t.top + t.height));
    }
    Gdiplus::SolidBrush dot(theme::color(theme::plotText));
    Gdiplus::Pen halo(theme::color(theme::plotBackground), 1.6f);
    for (const auto& trace : figure.traces) {
        if (!timed(trace)) continue;
        const auto& times = trace.colorValues;
        const std::size_t count = std::min({times.size(), trace.x.size(), trace.y.size()});
        if (count == 0) continue;
        // The last sample at or before the time, and the share of the step to the next.
        const auto after = std::upper_bound(times.begin(), times.begin() + std::ptrdiff_t(count), time);
        const std::size_t k = after == times.begin() ? 0 : std::size_t(after - times.begin()) - 1;
        const std::size_t next = std::min(k + 1, count - 1);
        const double step = times[next] - times[k], share = step > 0 ? std::clamp((time - times[k]) / step, 0.0, 1.0) : 0.0;
        const double sx = trace.x[k] + share * (trace.x[next] - trace.x[k]), sy = trace.y[k] + share * (trace.y[next] - trace.y[k]);
        if (!std::isfinite(sx) || !std::isfinite(sy)) continue;
        const float px = x(sx), py = float(plotPixelY(t, sy)), r = 4.6f;
        graphics.FillEllipse(&dot, px - r, py - r, 2 * r, 2 * r);
        graphics.DrawEllipse(&halo, px - r, py - r, 2 * r, 2 * r);
    }
    graphics.Restore(state);
}

// A press on the track takes the thumb there; a drag moves it. True when the slider took the message.
bool PlotCanvas::timeSliderInput(UINT message, POINT point) {
    if (message == WM_CAPTURECHANGED) { const bool held = std::exchange(sliderHeld_, false); if (held) InvalidateRect(window_, nullptr, FALSE); return false; }
    if (!payload_ || !payload_->timeSlider) return false;
    const auto span = timeSpan();
    if (!span) return false;
    const bool onTrack = point.y >= sliderTrack_.top && point.y < sliderTrack_.bottom
        && point.x >= sliderTrack_.left - 10 && point.x <= sliderTrack_.right + 10;
    if (message == WM_LBUTTONDOWN && !onTrack) return false;
    if (message == WM_MOUSEMOVE && !sliderHeld_) {
        if (onTrack) { SetCursor(LoadCursorW(nullptr, IDC_HAND)); return true; }
        return false;
    }
    if (message == WM_LBUTTONUP) {
        if (!sliderHeld_) return false;
        sliderHeld_ = false;
        if (GetCapture() == window_) ReleaseCapture();
        InvalidateRect(window_, nullptr, FALSE);
        return true;
    }
    if (message == WM_LBUTTONDOWN) { sliderHeld_ = true; SetCapture(window_); }
    const double width = std::max(1L, sliderTrack_.right - sliderTrack_.left);
    const double fraction = std::clamp((point.x - sliderTrack_.left) / width, 0.0, 1.0);
    cursorTime_ = span->first + fraction * (span->second - span->first);
    SetCursor(LoadCursorW(nullptr, IDC_HAND));
    InvalidateRect(window_, nullptr, FALSE);
    return true;
}

}  // namespace dsl
