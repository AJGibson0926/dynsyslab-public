// The mouse on the diagram's components (DiagramSelection.hpp) while Select point, Box zoom and Issue sweep are off, and what the
// torus and the Poincare section are told of the selection.
#include "SweepPlot.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {

DiagramSelection::View SweepPlot::selectionView() const {
    return {view_, plot_, figure_ ? figure_->sweep().sweepWrapPeriod : 0.0, scale_, logAxis_, [this](double parameter) { return shownX(parameter); }};
}

bool SweepPlot::choosesComponents() const {
    return sweepData_ && figure_ && !selectPoint_ && !selectSweep_ && !boxMode_ && !spatialSweepShown();
}

// The attractor under the pointer. The first question starts the graph's computation.
std::optional<std::uint32_t> SweepPlot::componentAt(POINT point) const {
    if (!choosesComponents() || !plot_.Contains(float(point.x), float(point.y))) return std::nullopt;
    selection_->prepare();
    return selection_->at(point, selectionView());
}

// A click that was not a drag: true when it changed the selection.
bool SweepPlot::clickComponent(POINT point, unsigned keys) {
    if (!choosesComponents()) return false;
    const bool add = keys & gesture::kShift, remove = keys & gesture::kAlt, piece = keys & gesture::kControl;
    if (const auto node = componentAt(point)) {
        using Change = DiagramSelection::Change;
        selection_->change(*node, piece, remove ? Change::remove : add ? Change::add : Change::replace, selectionView());
        return true;
    }
    if (selection_->busy()) { notice_ = L"Finding the diagram's components. Click again in a moment."; return false; }
    return !(keys & gesture::kKeys) && selection_->clear();
}

// A diagram has an accumulation point for every cascade. The axis is about up to three: the widest of the selected cascades, else of
// the outermost ones in view, so zooming in on a window and switching the axis on shows the window's own.
void SweepPlot::toggleLogAxis() {
    if (!logAxis_ && sweepData_) {
        selection_->prepare();
        if (selection_->busy()) { notice_ = L"Finding the diagram's cascades. Try again in a moment."; return; }
        dynsyslab::core::LogDistanceAxis centres;
        for (const auto& cascade : selection_->cascades(view_.x0, view_.x1)) {
            // The labels' value is more precise where both mean the same cascade.
            const bool same = knownAccumulation_ && std::abs(*knownAccumulation_ - cascade.accumulation) <= std::max(cascade.uncertainty, 0.02 * cascade.extent());
            if (same) centres.add(*knownAccumulation_);
            else centres.add(cascade.accumulation, std::clamp(std::floor(-std::log10(cascade.uncertainty)), 3.0, 7.0));
        }
        centred_ = !centres.empty();
        if (!centred_ && knownAccumulation_) centres.add(*knownAccumulation_);
        if (centres.empty()) { notice_ = L"No period-doubling cascade is resolved here. A finer sweep of the range can show one."; return; }
        centres_ = centres;
    }
    setLogAxis(!logAxis_);
}

bool SweepPlot::pollSelection() {
    if (!selection_->poll()) return false;
    if (notice_.rfind(L"Finding the diagram's", 0) == 0) notice_.clear();
    return true;
}

}  // namespace dsl
