#pragma once
// The round tick values of the bifurcation diagram's axes; its raster (grid lines) and its labels use the same ones.
#include "SweepPlot.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {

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

// The parameter axis' ticks. In log-distance each centre has its own, at whole decades of the distance from it where there is room:
// draw(shown value, step, centre), centre null on a linear axis. Between two centres they keep half a spacing from where these meet.
template<class Draw>
void forSweepAxisTicks(const dynsyslab::core::LogDistanceAxis* axis, double lo, double hi, double pixels, double spacing, Draw draw) {
    if (!axis || axis->empty()) { forSweepTicks(lo, hi, pixels, spacing, [&](double value, double step) { draw(value, step, static_cast<const dynsyslab::core::LogDistanceAxis::Centre*>(nullptr)); }); return; }
    const double perPixel = (hi - lo) / std::max(pixels, 1.0);
    for (const auto* c = axis->begin(); c != axis->end(); ++c) {
        const double from = c == axis->begin() ? lo : std::max(lo, (c - 1)->last + 0.5 * spacing * perPixel);
        const double to = c + 1 == axis->end() ? hi : std::min(hi, c->last - 0.5 * spacing * perPixel);
        if (!(from < to)) continue;
        double step = SweepPlot::niceStep(hi - lo, std::max(3, static_cast<int>(pixels / spacing)));
        if (hi - lo > 3) step = std::max(1.0, std::ceil(step));
        const double first = std::ceil((from - c->shown) / step);
        for (int i = 0; i < 128 && c->shown + (first + i) * step <= to; ++i) draw(c->shown + (first + i) * step, step, c);
    }
}

// The ordinate's ticks. An angle (period 2 pi) also has one at every odd multiple of pi in view, where its range ends; the round
// values too close to it give way. draw(value, step, pi): pi is -1 for the lower end of the range, 1 for the upper, 0 elsewhere.
template<class Draw>
void forSweepValueTicks(double lo, double hi, double pixels, double spacing, double period, Draw draw) {
    constexpr double pi = 3.14159265358979323846;
    const bool angle = std::abs(period - 2 * pi) < 1e-9 && hi > lo;
    const double slack = 1e-6 * (hi - lo), clear = angle ? 0.3 * spacing * (hi - lo) / std::max(pixels, 1.0) : 0.0;
    const auto nearest = [&](double value) { return pi * (2 * std::floor(value / (2 * pi)) + 1); };
    forSweepTicks(lo, hi, pixels, spacing, [&](double value, double step) {
        const double end = nearest(value);   // the odd multiple of pi of this turn, or the one before it
        const auto hides = [&](double at) { return at >= lo - slack && at <= hi + slack && std::abs(value - at) < clear; };
        if (!angle || (!hides(end) && !hides(end - 2 * pi))) draw(value, step, 0);
    });
    if (!angle) return;
    double at = nearest(lo - slack);
    if (at - 2 * pi >= lo - slack) at -= 2 * pi;
    if (at < lo - slack) at += 2 * pi;
    for (int i = 0; i < 8 && at <= hi + slack; ++i, at += 2 * pi) draw(std::clamp(at, lo, hi), 1.0, at < (lo + hi) / 2 ? -1 : 1);
}

}  // namespace dsl
