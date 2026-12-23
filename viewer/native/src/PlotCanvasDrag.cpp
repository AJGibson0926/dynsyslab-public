// The mouse drags of a plot canvas: panels, pinned readings, the ranges and the camera.
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "PlotStateDomain.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace dsl {
namespace {
CurveProbe curveProbe(const Plot3DProbe& probe) {
    CurveProbe result;
    result.traceIndex = probe.traceIndex;
    result.segmentIndex = probe.segmentIndex;
    result.segmentFraction = probe.segmentFraction;
    result.x = probe.value.x; result.y = probe.value.y; result.z = probe.value.z;
    result.pixelX = probe.projected.x; result.pixelY = probe.projected.y;
    result.distancePixels = probe.distancePixels;
    return result;
}

template <typename Value>
void moveIndexed(std::map<std::size_t, Value>& values,
                 std::size_t from, std::size_t to) {
    std::map<std::size_t, Value> adjusted;
    for (auto& entry : values) {
        std::size_t index = entry.first;
        if (index == from) index = to;
        else if (from < to && index > from && index <= to) --index;
        else if (to < from && index >= to && index < from) ++index;
        adjusted[index] = std::move(entry.second);
    }
    values = std::move(adjusted);
}

}  // namespace

bool PlotCanvas::setPointer(POINT point) {
    const unsigned keys = gesture::modifiers();
    if (!(keys & (gesture::kControl | gesture::kAlt))) return false;
    for (const auto& hit : hitRegions_) if (payload_ && hit.figureIndex < payload_->figures.size() && PtInRect(&hit.plot, point)) {
        const bool threeD = payload_->figures[hit.figureIndex].kind == "three_d";
        // In 3-D, Ctrl alone turns the view under a drag: the pointer shows that rather than the wheel's x-only zoom.
        const auto pointer = threeD && (keys & gesture::kKeys) == gesture::kControl ? gesture::Pointer::turn
            : gesture::pointerFor(gesture::wheelAxis(keys, threeD));
        if (pointer == gesture::Pointer::arrow) return false;
        gesture::show(pointer);
        return true;
    }
    return false;
}

void PlotCanvas::zoomToBox() {
    const auto& t = dragStartTransform_;
    const auto x = [&](LONG pixel) { return t.xMin + (std::clamp(double(pixel), t.left, t.left + t.width) - t.left) / t.width * (t.xMax - t.xMin); };
    const auto y = [&](LONG pixel) { return plotDataY(t, std::clamp(double(pixel), t.top, t.top + t.height)); };
    InvalidateRect(window_, nullptr, FALSE);
    if (std::abs(boxEnd_.x - dragOrigin_.x) < 5 || std::abs(boxEnd_.y - dragOrigin_.y) < 5) return;
    const auto [left, right] = std::minmax(x(dragOrigin_.x), x(boxEnd_.x));
    const auto [low, high] = std::minmax(y(dragOrigin_.y), y(boxEnd_.y));
    AxisLimits limits{left, right, low, high};
    if (payload_ && draggedFigure_ < payload_->figures.size()) keepPhysical(payload_->figures[draggedFigure_], limits);
    if (left < right && low < high) axisLimits_[draggedFigure_] = limits;
}

void PlotCanvas::pointerDrag(POINT point) {
    if (dragMode_ == DragMode::torusSection) { turnTorusSection(point); return; }
    if (dragMode_ == DragMode::box) {
        boxEnd_ = point;
        hoverProbe_.reset(); InvalidateRect(window_, nullptr, FALSE);
        gesture::show(gesture::Pointer::box); return;
    }
    if (dragMode_ == DragMode::reorder && payload_) {
        auto target = hitPanel(point);
        if (verticallyScrollable() && target) {
            const auto hit = std::find_if(hitRegions_.begin(),hitRegions_.end(),
                [&](const auto& region) { return region.visualIndex == *target; });
            if (hit == hitRegions_.end() || (splitWorkspace() && spectrumPanel(payload_->figures[hit->figureIndex]))) target.reset();
            else target = hit->figureIndex;
        }
        if (target && *target != draggedPanel_ && payload_->layout == "grid"
            && payload_->figures[draggedPanel_].gridRow >= 0 && payload_->figures[*target].gridRow >= 0) {
            auto& dragged = payload_->figures[draggedPanel_];  // two cells of a comparison grid change places
            auto& other = payload_->figures[*target];
            std::swap(dragged.gridRow, other.gridRow); std::swap(dragged.gridColumn, other.gridColumn);
            hoverProbe_.reset(); InvalidateRect(window_, nullptr, FALSE);
            UpdateWindow(window_);
        } else if (target && *target != draggedPanel_ &&
            movePanel(payload_->figures, draggedPanel_, *target)) {
            rasterCache_.reset();
            moveIndexed(pinnedProbes_, draggedPanel_, *target);
            moveIndexed(axisLimits_, draggedPanel_, *target);
            moveIndexed(cameras3D_, draggedPanel_, *target);
            draggedPanel_ = *target;
            hoverProbe_.reset();
            InvalidateRect(window_, nullptr, FALSE);
        }
        SetCursor(LoadCursorW(nullptr, IDC_SIZEALL)); return;
    }
    if (dragMode_ == DragMode::resize && payload_ &&
        draggedPanel_ < payload_->figures.size()) {
        const int columnDelta = static_cast<int>(std::lround(
            static_cast<double>(point.x - dragOrigin_.x) /
            std::max(1.0f, layoutCellWidth_)));
        const int rowDelta = static_cast<int>(std::lround(
            static_cast<double>(point.y - dragOrigin_.y) /
            std::max(1.0f, layoutCellHeight_)));
        auto& figure = payload_->figures[draggedPanel_];
        const int columns = std::clamp(dragStartColumnSpan_ + columnDelta,
            1, std::max(layoutColumns_, 1));
        const int rows = std::clamp(dragStartRowSpan_ + rowDelta,
            1, std::max(layoutRows_, 1));
        if (figure.gridSpan != columns || figure.rowSpan != rows) {
            figure.gridSpan = columns; figure.rowSpan = rows;
            InvalidateRect(window_, nullptr, FALSE);
        }
        SetCursor(LoadCursorW(nullptr, IDC_SIZENWSE)); return;
    }
    if (dragMode_ == DragMode::probe && payload_) {
        const auto pinned = pinnedProbes_.find(draggedFigure_);
        for (const auto& hit : hitRegions_) {
            if (hit.figureIndex != draggedFigure_ || pinned == pinnedProbes_.end()
                || draggedFigure_ >= payload_->figures.size()) continue;
            std::optional<CurveProbe> probe;
            if (payload_->figures[draggedFigure_].kind == "three_d") {
                const Plot3DCamera camera(cameras3D_[cameraSlot(draggedFigure_)]);
                const auto value = nearestPlot3DProbe(payload_->figures[draggedFigure_],
                    camera, {hit.transform.left, hit.transform.top,
                        hit.transform.width, hit.transform.height}, point.x, point.y,
                    std::numeric_limits<double>::infinity(), pinned->second.traceIndex);
                if (value) probe = curveProbe(*value);
            } else probe = nearestCurveProbe(payload_->figures[draggedFigure_],
                hit.transform, point.x, point.y,
                std::numeric_limits<double>::infinity(), pinned->second.traceIndex);
            if (probe) {
                pinned->second = *probe;
                hoverProbe_ = CanvasProbe{draggedFigure_, *probe};
                InvalidateRect(window_, nullptr, FALSE);
            }
            break;
        }
        SetCursor(LoadCursorW(nullptr, IDC_ARROW)); return;
    }
    if (dragMode_ == DragMode::pan) {
        const auto moved = panPlotTransform(dragStartTransform_,
            point.x - dragOrigin_.x, point.y - dragOrigin_.y);
        AxisLimits limits{moved.xMin, moved.xMax, moved.yMin, moved.yMax};
        if (payload_ && draggedFigure_ < payload_->figures.size()) keepPhysical(payload_->figures[draggedFigure_], limits);
        axisLimits_[draggedFigure_] = limits;
        hoverProbe_.reset(); InvalidateRect(window_, nullptr, FALSE);
        SetCursor(LoadCursorW(nullptr, IDC_SIZEALL)); return;
    }
    if ((dragMode_ == DragMode::orbit3d || dragMode_ == DragMode::pan3d
         || dragMode_ == DragMode::zoom3d) && payload_
        && draggedFigure_ < payload_->figures.size()) {
        const auto hit = std::find_if(hitRegions_.begin(), hitRegions_.end(),
            [&](const auto& region) { return region.figureIndex == draggedFigure_; });
        if (hit != hitRegions_.end()) {
            Plot3DCamera camera(dragStartCamera3D_);
            const double dx = point.x - dragOrigin_.x;
            const double dy = point.y - dragOrigin_.y;
            if (dragMode_ == DragMode::orbit3d) camera.orbit(dx, dy, dragConstrain3D_);
            else if (dragMode_ == DragMode::pan3d) camera.pan(dx, dy,
                {hit->transform.left, hit->transform.top,
                 hit->transform.width, hit->transform.height});
            else camera.zoomDrag(dy);
            cameras3D_[cameraSlot(draggedFigure_)] = camera.state();
            rasterCache_.reset(); hoverProbe_.reset();
            InvalidateRect(window_, nullptr, FALSE);
        }
        gesture::show(dragMode_ == DragMode::zoom3d ? gesture::Pointer::height
            : dragMode_ == DragMode::orbit3d ? gesture::Pointer::turn : gesture::Pointer::move); return;
    }
}

}  // namespace dsl
