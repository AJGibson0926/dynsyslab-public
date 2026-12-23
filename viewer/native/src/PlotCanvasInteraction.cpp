#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PanelWorkspace.hpp"
#include "dynsyslab_viewer/PlotPresentation.hpp"
#include "SweepPlot.hpp"
#include "PlotStateDomain.hpp"
#include "Plot3DDrawing.hpp"

#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace dsl {
namespace {

constexpr UINT_PTR keyTimer = 0x4B45;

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

}  // namespace

bool PlotCanvas::zoomPlotAt(POINT point, int wheelDelta, bool reset, unsigned modifiers) {
    if (!payload_) return false;
    if (hitRegions_.empty()) UpdateWindow(window_);
    for (const auto& hit : hitRegions_) {
        const auto i = hit.figureIndex;
        if (i >= payload_->figures.size()) continue;
        const auto& kind = payload_->figures[i].kind;
        if (payload_->figures[i].interaction == "none" && PtInRect(&hit.card, point)) return false;
        if (!PtInRect(reset && kind == "krom_spectrum" ? &hit.card : &hit.plot, point)) continue;
        stopScroll();
        const double steps = static_cast<double>(wheelDelta) / WHEEL_DELTA;
        auto t = hit.transform;
        if (reset) {
            if (kind == "three_d") cameras3D_[cameraSlot(i)] = Plot3DCameraState::initialFor(payload_->figures[i]);
            else axisLimits_.erase(i);
        } else if (kind == "three_d") {
            Plot3DCamera camera(cameras3D_[cameraSlot(i)]);
            const double factor = std::pow(1.12, steps);
            const auto axis = gesture::wheelAxis(modifiers, true);
            if (axis == gesture::Axis::all) camera.zoomAt(factor, point.x, point.y, {t.left, t.top, t.width, t.height});
            else { const auto f = gesture::axisFactors(axis, factor); camera.scaleAxes(f.x, f.y, f.z); }
            cameras3D_[cameraSlot(i)] = camera.state();
            active3DFigure_ = i;
        } else {
            // Multiple wheel messages can arrive before the next paint.
            const auto current = axisLimits_.find(i);
            if (current != axisLimits_.end()) {
                t.xMin = current->second.xMin; t.xMax = current->second.xMax;
                t.yMin = current->second.yMin; t.yMax = current->second.yMax;
            }
            const double factor = std::pow(kind == "krom_spectrum" ? 0.7 : 0.8, steps);
            const auto f = gesture::axisFactors(gesture::wheelAxis(modifiers, false), factor);
            auto limits = zoomPlotLimits(t, point.x, point.y, f.x, f.y);
            if (!limits) return true;
            keepPhysical(payload_->figures[i], *limits);   // not past r = 0 unless the solution went there (StateDomain.hpp)
            axisLimits_[i] = *limits;
        }
        hoverProbe_.reset();
        if (reset) hitRegions_.clear();
        InvalidateRect(window_, nullptr, FALSE);
        return true;
    }
    return false;
}

// Whether the plot under the pointer takes no part in what the mouse does (Figure::interaction).
bool PlotCanvas::stillAt(POINT point) const {
    if (payload_) for (const auto& hit : hitRegions_)
        if (PtInRect(&hit.card, point)) return hit.figureIndex < payload_->figures.size() && payload_->figures[hit.figureIndex].interaction == "none";
    return false;
}

void PlotCanvas::pointerDown(POINT point, unsigned modifiers, int button) {
    stopScroll();
    SetFocus(window_);
    if (verticallyScrollable() && scrollBar_.visible()
        && scrollBar_.contains(window_,scrollViewport_,point.x,point.y)) {
        scrollBar_.buttonDown(window_,scrollViewport_,point.x,point.y);
        hoverProbe_.reset(); InvalidateRect(window_,nullptr,FALSE); return;
    }
    if (stillAt(point)) return;
    if (button == 0 && selectEigenvalueAt(point,modifiers)) return;
    for (const auto& hit : hitRegions_) {
        if (PtInRect(&hit.close, point)) { removePanel(verticallyScrollable() ? hit.figureIndex : hit.visualIndex); return; }
        if (PtInRect(&hit.resize, point)) {
            ensureComposition();
            if (!payload_ || hit.visualIndex >= payload_->figures.size()) return;
            dragMode_ = DragMode::resize; draggedPanel_ = verticallyScrollable() ? hit.figureIndex : hit.visualIndex;
            dragOrigin_ = point;
            dragStartColumnSpan_ = payload_->figures[draggedPanel_].gridSpan;
            dragStartRowSpan_ = payload_->figures[draggedPanel_].rowSpan;
            SetCapture(window_); return;
        }
        if (PtInRect(&hit.card, point) && !PtInRect(&hit.plot, point)) {
            ensureComposition(); dragMode_ = DragMode::reorder;
            draggedPanel_ = verticallyScrollable() ? hit.figureIndex : hit.visualIndex; dragOrigin_ = point;
            SetCapture(window_); return;
        }
    }
    for (const auto& hit : hitRegions_) {
        if (!PtInRect(&hit.plot, point) || !payload_
            || hit.figureIndex >= payload_->figures.size()) continue;
        auto& figure = payload_->figures[hit.figureIndex];
        if (figure.kind == "three_d") {
            active3DFigure_ = hit.figureIndex;
            const Plot3DViewport viewport{hit.transform.left, hit.transform.top,
                hit.transform.width, hit.transform.height};
            const auto control = figure.trajectoryTorus || figure.fixedBounds3D
                ? hitPlot3DOrientation(viewport, point.x, point.y) : Plot3DControl::none;
            if (control != Plot3DControl::none && button == 0) {
                Plot3DCamera camera(cameras3D_[cameraSlot(hit.figureIndex)]);
                if (control == Plot3DControl::reset) camera.setState(Plot3DCameraState::initialFor(figure));
                else camera.apply(control);
                cameras3D_[cameraSlot(hit.figureIndex)] = camera.state();
                rasterCache_.reset(); InvalidateRect(window_, nullptr, FALSE); return;
            }
            if (button == 0 && modifiers == 0 && figure.trajectoryTorus && figure.trajectoryTorus->sections) {
                const Plot3DCamera camera(cameras3D_[cameraSlot(hit.figureIndex)]);
                if (torusPlaneHit(figure, camera, viewport, point.x, point.y)) {   // a drag of the section plane turns it
                    dragMode_ = DragMode::torusSection; draggedFigure_ = hit.figureIndex;
                    dragStartTransform_ = hit.transform; hoverProbe_.reset();
                    SetCapture(window_); turnTorusSection(point); return;
                }
            }
            const bool torus = figure.trajectoryTorus && figure.trajectoryTorus->sections;
            if (button == 0 && modifiers == 0 && figure.interaction.empty() && !torus) {
                const auto pinned = pinnedProbes_.find(hit.figureIndex);
                if (pinned != pinnedProbes_.end()
                    && std::hypot(pinned->second.pixelX - point.x,
                                  pinned->second.pixelY - point.y) <= 10.0) {
                    selectedProbe_ = hit.figureIndex; InvalidateRect(window_, nullptr, FALSE);
                    dragMode_ = DragMode::probe; draggedFigure_ = hit.figureIndex;
                    SetCapture(window_); return;
                }
                const Plot3DCamera camera(cameras3D_[cameraSlot(hit.figureIndex)]);
                const auto probe = nearestPlot3DProbe(figure, camera, viewport,
                    point.x, point.y, 9.0);
                if (probe) {
                    pinnedProbes_[hit.figureIndex] = curveProbe(*probe);
                    selectedProbe_ = hit.figureIndex;
                    hoverProbe_ = CanvasProbe{hit.figureIndex, curveProbe(*probe)};
                    dragMode_ = DragMode::probe; draggedFigure_ = hit.figureIndex;
                    InvalidateRect(window_, nullptr, FALSE); SetCapture(window_); return;
                }
            }
            // A drag pans; with Ctrl it turns the view (PlotGestures.hpp). Alt alone zooms. A sweep point's torus is there to be
            // looked at from all sides: a drag turns it, and Shift pans.
            const bool shift = (modifiers & gesture::kShift) != 0;
            const bool ctrl = (modifiers & gesture::kControl) != 0 || (torus && !shift);
            dragMode_ = button == 1 ? DragMode::pan3d
                : button == 2 || ((modifiers & gesture::kAlt) && !ctrl) ? DragMode::zoom3d
                : ctrl ? DragMode::orbit3d : DragMode::pan3d;
            draggedFigure_ = hit.figureIndex; dragOrigin_ = point;
            dragStartCamera3D_ = cameras3D_[cameraSlot(hit.figureIndex)];
            dragConstrain3D_ = shift;
            hoverProbe_.reset(); SetCapture(window_); return;
        }
        const auto pinned = pinnedProbes_.find(hit.figureIndex);
        const std::optional<CurveProbe> pinnedValue = pinned == pinnedProbes_.end()
            ? std::nullopt : std::optional<CurveProbe>(pinned->second);
        const auto decision = !figure.interaction.empty() || (modifiers & gesture::kControl) ? PlotPointerDecision{} : inspectPlotPointer(figure,
            hit.transform, pinnedValue, point.x, point.y, 10.0);
        if (decision.kind == PlotPointerKind::pinned_probe) {
            selectedProbe_ = hit.figureIndex; InvalidateRect(window_, nullptr, FALSE);
            dragMode_ = DragMode::probe; draggedFigure_ = hit.figureIndex;
            SetCapture(window_); return;
        }
        if (decision.kind == PlotPointerKind::curve && decision.probe) {
            pinnedProbes_[hit.figureIndex] = *decision.probe;
            selectedProbe_ = hit.figureIndex;
            hoverProbe_ = CanvasProbe{hit.figureIndex, *decision.probe};
            dragMode_ = DragMode::probe; draggedFigure_ = hit.figureIndex;
            InvalidateRect(window_, nullptr, FALSE); SetCapture(window_); return;
        }
        if (button == 0 && selectedProbe_) { selectedProbe_.reset(); InvalidateRect(window_, nullptr, FALSE); }   // a click elsewhere deselects
        const bool box = button == 0 && (modifiers & gesture::kKeys) == gesture::kControl && figure.kind != "krom_spectrum";
        dragMode_ = box ? DragMode::box : DragMode::pan; draggedFigure_ = hit.figureIndex;
        dragOrigin_ = boxEnd_ = point; dragStartTransform_ = hit.transform;
        hoverProbe_.reset(); SetCapture(window_); return;
    }
}

void PlotCanvas::pointerMove(POINT point) {
    if (verticallyScrollable()) {
        if (scrollBar_.mouseMove(window_,scrollViewport_,point.x,point.y)) {
            hoverProbe_.reset(); InvalidateRect(window_,nullptr,FALSE); SetCursor(LoadCursorW(nullptr,IDC_ARROW)); return;
        }
        if (scrollBar_.visible() && scrollBar_.contains(window_,scrollViewport_,point.x,point.y)) {
            SetCursor(LoadCursorW(nullptr,IDC_ARROW)); return;
        }
    }
    if (dragMode_ != DragMode::none) { pointerDrag(point); return; }
    keys_.watch(window_, keyTimer);
    if (stillAt(point)) {
        if (hoveredPanel_ || hoverProbe_ || hoveredEigenvalue_ >= 0) {
            hoveredPanel_.reset(); hoverProbe_.reset(); hoveredEigenvalue_ = -1; InvalidateRect(window_, nullptr, FALSE);
        }
        SetCursor(LoadCursorW(nullptr, IDC_ARROW)); return;
    }
    const auto hovered = hitPanel(point);
    if (hovered != hoveredPanel_) {
        hoveredPanel_ = hovered; InvalidateRect(window_, nullptr, FALSE);
    }
    TRACKMOUSEEVENT tracking{sizeof(tracking), TME_LEAVE, window_, 0};
    TrackMouseEvent(&tracking);
    hoverEigenvalueAt(point);
    if (hoveredEigenvalue_ >= 0) { SetCursor(LoadCursorW(nullptr, IDC_HAND)); return; }
    for (const auto& hit : hitRegions_) {
        if (splitWorkspace() && spectrumPanel(payload_->figures[hit.figureIndex]) && PtInRect(&hit.card,point)) {
            SetCursor(LoadCursorW(nullptr,IDC_ARROW)); return;
        }
        if (PtInRect(&hit.close, point)) {
            if (hoverProbe_) { hoverProbe_.reset(); InvalidateRect(window_, nullptr, FALSE); }
            SetCursor(LoadCursorW(nullptr, IDC_ARROW)); return;
        }
        if (PtInRect(&hit.resize, point)) {
            SetCursor(LoadCursorW(nullptr, IDC_SIZENWSE)); return;
        }
        if (PtInRect(&hit.card, point) && !PtInRect(&hit.plot, point)) {
            SetCursor(LoadCursorW(nullptr, IDC_SIZEALL)); return;
        }
        if (PtInRect(&hit.plot, point) && payload_
            && hit.figureIndex < payload_->figures.size()) {
            if (payload_->figures[hit.figureIndex].kind == "three_d") {
                const Plot3DViewport viewport{hit.transform.left, hit.transform.top,
                    hit.transform.width, hit.transform.height};
                const auto control = payload_->figures[hit.figureIndex].trajectoryTorus || payload_->figures[hit.figureIndex].fixedBounds3D
                    ? hitPlot3DOrientation(viewport, point.x, point.y) : Plot3DControl::none;
                const bool changed = !hovered3DFigure_
                    || *hovered3DFigure_ != hit.figureIndex
                    || hovered3DControl_ != control;
                hovered3DFigure_ = hit.figureIndex;
                hovered3DControl_ = control;
                active3DFigure_ = hit.figureIndex;
                if (changed) { rasterCache_.reset(); InvalidateRect(window_, nullptr, FALSE); }
                std::optional<CanvasProbe> candidate;
                if (control == Plot3DControl::none && payload_->figures[hit.figureIndex].interaction.empty()
                    && !(payload_->figures[hit.figureIndex].trajectoryTorus && payload_->figures[hit.figureIndex].trajectoryTorus->sections)) {
                    const Plot3DCamera camera(cameras3D_[cameraSlot(hit.figureIndex)]);
                    const auto probe = nearestPlot3DProbe(payload_->figures[hit.figureIndex],
                        camera, viewport, point.x, point.y, 9.0);
                    if (probe) candidate = CanvasProbe{hit.figureIndex, curveProbe(*probe)};
                }
                const bool probeChanged = hoverProbe_.has_value() != candidate.has_value()
                    || (hoverProbe_ && candidate
                        && (hoverProbe_->figureIndex != candidate->figureIndex
                            || hoverProbe_->probe.segmentIndex != candidate->probe.segmentIndex
                            || std::abs(hoverProbe_->probe.pixelX - candidate->probe.pixelX) >= 0.25
                            || std::abs(hoverProbe_->probe.pixelY - candidate->probe.pixelY) >= 0.25));
                if (probeChanged) { hoverProbe_ = candidate; InvalidateRect(window_, nullptr, FALSE); }
                if (control != Plot3DControl::none) { SetCursor(LoadCursorW(nullptr, IDC_HAND)); return; }
                if (setPointer(point)) return;
                if (const auto& hovered3D = payload_->figures[hit.figureIndex]; hovered3D.trajectoryTorus && hovered3D.trajectoryTorus->sections) {
                    // A drag turns the section plane through the drive phase, or the torus; with Shift it pans.
                    gesture::show(gesture::modifiers() & gesture::kShift ? gesture::Pointer::move : gesture::Pointer::turn);
                    return;
                }
                if (candidate) SetCursor(LoadCursorW(nullptr, IDC_ARROW));
                else gesture::show(gesture::Pointer::move);
                return;
            }
            const auto pinned = pinnedProbes_.find(hit.figureIndex);
            const std::optional<CurveProbe> pinnedValue = pinned == pinnedProbes_.end()
                ? std::nullopt : std::optional<CurveProbe>(pinned->second);
            const auto decision = !payload_->figures[hit.figureIndex].interaction.empty() ? PlotPointerDecision{}
                : inspectPlotPointer(payload_->figures[hit.figureIndex], hit.transform, pinnedValue, point.x, point.y);
            const std::optional<CanvasProbe> candidate = decision.kind == PlotPointerKind::curve
                ? std::optional<CanvasProbe>(CanvasProbe{hit.figureIndex, *decision.probe})
                : std::nullopt;
            const bool changed = hoverProbe_.has_value() != candidate.has_value()
                || (hoverProbe_ && candidate
                    && (hoverProbe_->figureIndex != candidate->figureIndex
                        || hoverProbe_->probe.traceIndex != candidate->probe.traceIndex
                        || std::abs(hoverProbe_->probe.pixelX - candidate->probe.pixelX) >= 0.25
                        || std::abs(hoverProbe_->probe.pixelY - candidate->probe.pixelY) >= 0.25));
            if (changed) {
                hoverProbe_ = candidate; InvalidateRect(window_, nullptr, FALSE);
            }
            if (setPointer(point)) return;
            SetCursor(LoadCursorW(nullptr,
                decision.kind == PlotPointerKind::background ? IDC_SIZEALL : IDC_ARROW));
            return;
        }
    }
    if (hovered3DFigure_ || hovered3DControl_ != Plot3DControl::none) {
        hovered3DFigure_.reset(); hovered3DControl_ = Plot3DControl::none;
        rasterCache_.reset(); InvalidateRect(window_, nullptr, FALSE);
    }
    if (hoverProbe_) { hoverProbe_.reset(); InvalidateRect(window_, nullptr, FALSE); }
    SetCursor(LoadCursorW(nullptr, IDC_ARROW));
}

void PlotCanvas::pointerUp() {
    scrollBar_.cancelDrag(window_);
    if (dragMode_ == DragMode::none) return;
    if (dragMode_ == DragMode::box) zoomToBox();
    const bool compositionChanged = dragMode_ == DragMode::reorder
        || dragMode_ == DragMode::resize;
    dragMode_ = DragMode::none;
    if (GetCapture() == window_) ReleaseCapture();
    if (compositionChanged) notifyCompositionChanged();
}

LRESULT CALLBACK PlotCanvas::procedure(HWND window, UINT message,
                                        WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<PlotCanvas*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<PlotCanvas*>(
            reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (!self) return DefWindowProcW(window, message, wparam, lparam);
    // A right click opens the plot's menu; a right drag (a 3-D view's pan, a sweep's cancelled selection) does not.
    if (message == WM_RBUTTONDOWN) self->menuPress_ = POINT{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
    if (message == WM_MOUSEMOVE && self->menuPress_ && (std::abs(GET_X_LPARAM(lparam) - self->menuPress_->x) > 4 || std::abs(GET_Y_LPARAM(lparam) - self->menuPress_->y) > 4))
        self->menuPress_.reset();
    if (message == WM_RBUTTONUP && self->menuPress_) {
        const auto point = *std::exchange(self->menuPress_, {});
        self->pointerUp();
        // On a placed point, that point's menu; elsewhere the plot's.
        if (const auto figure = self->pinnedProbeAt(point)) self->showPointMenu(*figure, point);
        else self->showPlotMenu(point);
        return 0;
    }
    if (message == WM_CONTEXTMENU && lparam == -1) {   // the keyboard's menu key: the first panel
        self->showPlotMenu(self->hitRegions_.empty() ? POINT{20, 60} : POINT{self->hitRegions_.front().plot.left, self->hitRegions_.front().plot.top});
        return 0;
    }
    if (self->sweepInput(message, wparam, lparam)) {
        if (message == WM_RBUTTONDOWN) self->menuPress_.reset();
        return 0;
    }   // a sweep plot handles its own gestures
    if ((message == WM_LBUTTONDOWN || message == WM_LBUTTONDBLCLK || message == WM_MBUTTONDOWN
         || message == WM_RBUTTONDOWN) && self->sweepMode()) return 0;
    if (message == WM_SETCURSOR && reinterpret_cast<HWND>(wparam) == window
        && LOWORD(lparam) == HTCLIENT) {
        // pointerMove owns the cursor, including during captured drags. Prevent
        // DefWindowProc from restoring the class arrow before each mouse move.
        return TRUE;
    }
    if (message == WM_PAINT) {
        PAINTSTRUCT paint{}; HDC target = BeginPaint(window, &paint);
        const auto* sweep = self->sweepMode() ? self->sweepPlot_.get() : nullptr;
        if (!sweep || !sweep->paintCurveSearchClock(target, paint.rcPaint)) self->paintWindow(target);
        EndPaint(window, &paint); return 0;
    }
    if (message == WM_PRINTCLIENT) {
        // Windows can capture the window during a drag. A sweep capture uses the
        // same cached viewport as WM_PAINT so it never opens indexes on this thread.
        self->paint(reinterpret_cast<HDC>(wparam), true); return 0;
    }
    if (message == WM_LBUTTONDBLCLK && self->zoomPlotAt({GET_X_LPARAM(lparam),GET_Y_LPARAM(lparam)},0,true)) return 0;
    if (message == WM_SIZE) { self->stopScroll(); self->updateScrollLayout(); InvalidateRect(window,nullptr,FALSE); return 0; }
    if (message == WM_TIMER && wparam == cacheTimerId_) { self->warmPlotCache(); return 0; }
    if (message == WM_TIMER && wparam == keyTimer) {
        if (self->keys_.changed(window, keyTimer) && self->dragMode_ == DragMode::none) {
            POINT at{}; GetCursorPos(&at); ScreenToClient(window, &at); self->pointerMove(at);
        }
        return 0;
    }
    if (message == WM_TIMER && wparam == scrollTimerId_) { self->advanceScroll(); return 0; }
    if (message == WM_DESTROY) {
        self->hoverSweepTooltip(0);
        if (self->sweepTooltip_) DestroyWindow(self->sweepTooltip_);
        self->sweepTooltip_ = nullptr;
        self->sweepTools_.clear();
        KillTimer(window,cacheTimerId_); self->stopScroll(); self->rasterCache_.reset(); self->dropFrame();
        self->sweepPlot_.reset(); self->sweepPayload_.reset();   // its cached images must go before GDI+ does
        return 0;
    }
    if (message == WM_MOUSEWHEEL) {
        POINT point{GET_X_LPARAM(lparam),GET_Y_LPARAM(lparam)}; ScreenToClient(window,&point);
        if (!GET_WHEEL_DELTA_WPARAM(wparam) || self->zoomPlotAt(point, GET_WHEEL_DELTA_WPARAM(wparam), false, gesture::modifiers(GET_KEYSTATE_WPARAM(wparam)))) return 0;
        if (self->verticallyScrollable()) {
            self->wheelScroll(GET_WHEEL_DELTA_WPARAM(wparam)); return 0;
        }
        if (!self->composed_)
            GET_WHEEL_DELTA_WPARAM(wparam) < 0 ? self->nextPage() : self->previousPage();
        return 0;
    }
    if ((message == WM_LBUTTONDOWN || message == WM_MOUSEMOVE || message == WM_LBUTTONUP || message == WM_CAPTURECHANGED)
        && self->timeSliderInput(message, {GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)})) return 0;
    if (message == WM_LBUTTONDOWN) {
        self->pointerDown({GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)}, gesture::modifiers(wparam), 0); return 0;
    }
    if (message == WM_MBUTTONDOWN || message == WM_RBUTTONDOWN) {
        self->pointerDown({GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)}, gesture::modifiers(wparam),
            message == WM_MBUTTONDOWN ? 1 : 2); return 0;
    }
    if (message == WM_MOUSEMOVE) {
        self->pointerMove({GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)}); return 0;
    }
    if (message == WM_LBUTTONUP || message == WM_MBUTTONUP || message == WM_RBUTTONUP) {
        self->pointerUp(); return 0;
    }
    if (message == WM_GETDLGCODE) return DLGC_WANTARROWS | DLGC_WANTCHARS;
    if (message == WM_KEYDOWN) {
        if (wparam == VK_DELETE && self->deleteSelectedProbe()) return 0;
        if (self->key3D(wparam, gesture::modifiers())) return 0;
    }
    if (message == WM_SETFOCUS) {
        if (!self->active3DFigure_ && self->payload_)
            for (const auto& hit : self->hitRegions_)
                if (hit.figureIndex < self->payload_->figures.size()
                    && self->payload_->figures[hit.figureIndex].kind == "three_d") {
                    self->active3DFigure_ = hit.figureIndex; break;
                }
        InvalidateRect(window, nullptr, FALSE); return 0;
    }
    if (message == WM_KILLFOCUS) {
        InvalidateRect(window, nullptr, FALSE); return 0;
    }
    if (message == WM_CAPTURECHANGED) { self->dragMode_ = DragMode::none; return 0; }
    if (message == WM_MOUSELEAVE) {
        if (self->dragMode_ == DragMode::none) self->hoverProbe_.reset();
        self->hoveredPanel_.reset(); self->hovered3DFigure_.reset();
        if (self->hovered3DControl_ != Plot3DControl::none) self->rasterCache_.reset();
        self->hovered3DControl_ = Plot3DControl::none; self->hoveredEigenvalue_ = -1;
        InvalidateRect(window, nullptr, FALSE); return 0;
    }
    if (message == WM_ERASEBKGND) return 1;
    return DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
