// Auto-adhere (docs/architecture/PLOT_GESTURES.md, "Bifurcation diagram"): with Select point on, while Ctrl is held the line follows the
// mouse, but near a flip, a band merge, the accumulation point or a clock mark it snaps to that parameter and stays there until the
// mouse has moved a good way off. The two distances are the hysteresis; a line that is snapped never flickers between neighbours.
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {

std::vector<double> SweepPlot::eventParameters() const {
    std::vector<double> events;
    if (figure_ && figure_->sweep().sweepCascade) {
        const auto& cascade = *figure_->sweep().sweepCascade;
        events.insert(events.end(), cascade.flips.begin(), cascade.flips.end());
        events.insert(events.end(), cascade.merges.begin(), cascade.merges.end());
        for (const auto& single : {cascade.accumulation, cascade.zeroFlip, cascade.zeroMerge})
            if (single) events.push_back(*single);
    }
    if (figure_ && showConstants_) for (const auto& mark : figure_->sweep().sweepMarks) events.push_back(mark.parameter);
    if (stripes_) events.insert(events.end(), clock_.begin(), clock_.end());
    events.erase(std::remove_if(events.begin(), events.end(), [](double v) { return !std::isfinite(v); }), events.end());
    return events;
}

std::optional<double> SweepPlot::snapTarget(double mousePixelX, std::optional<double> current, float capture, float release) const {
    if (!(plot_.Width > 0) || !(view_.x1 > view_.x0)) return std::nullopt;
    const auto pixel = [&](double parameter) {
        return plot_.X + (shownX(parameter) - view_.x0) / (view_.x1 - view_.x0) * plot_.Width;
    };
    if (current && std::abs(pixel(*current) - mousePixelX) <= release) return current;   // sticks until the mouse is far off
    std::optional<double> best;
    double distance = capture;
    for (const double event : eventParameters()) {
        const double d = std::abs(pixel(event) - mousePixelX);
        if (d <= distance) { distance = d; best = event; }
    }
    return best;
}

void SweepPlot::updateSnap(POINT point) {
    if (!adhere_) return;
    snap_ = (pointDrag_ || plot_.Contains(float(point.x), float(point.y)) || lyapunovRect_.Contains(float(point.x), float(point.y)))
        ? snapTarget(double(point.x), snap_, kSnapCapture * scale_, kSnapRelease * scale_) : std::nullopt;
}

bool SweepPlot::setAdhere(bool held) {
    held = held && selectPoint_;   // without it, Ctrl selects pieces of the diagram's components (SweepPlotSelection.cpp)
    if (held == adhere_) return false;
    adhere_ = held;
    snap_.reset();
    if (held) {
        if (cursor_) updateSnap(*cursor_);
        if (pointDrag_ && cursor_) trackPointSelection(*cursor_, false);   // a line already held jumps to the mark at once
    } else if (pointDrag_) {
        if (cursor_) trackPointSelection(*cursor_, false);                 // and back under the mouse
    }
    return true;
}

}  // namespace dsl
