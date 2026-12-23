// The canvas in sweep mode (PlotCanvas.hpp): one sweep bifurcation figure fills the canvas and is
// drawn by SweepPlot into a DIB section. Large plots transform a cached raster during gestures;
// a cancellable worker queries the spatial hierarchy. Painting never decodes archive samples.
#include "dynsyslab_viewer/PlotCanvas.hpp"
#include "dynsyslab_viewer/PlotDragToolbar.hpp"

#include "SweepPlot.hpp"
#include <commctrl.h>

#include <windowsx.h>

#include <algorithm>

namespace dsl {
namespace {
constexpr UINT_PTR sweepDetailTimer = 763;
constexpr UINT_PTR sweepTooltipTimer = 764;
std::vector<std::size_t> pageFigures(const Payload& payload, int page) {
    std::vector<std::size_t> result;
    for (std::size_t i = 0; i < payload.figures.size(); ++i)
        if (payload.figures[i].dashboardPage == page || (payload.figures[i].dashboardPage < 0 && page == 0))
            result.push_back(i);
    return result;
}
}  // namespace

void PlotCanvas::updateSweepPayload(std::shared_ptr<Payload> payload) {
    payload_ = std::move(payload);
    InvalidateRect(window_, nullptr, FALSE);
}

bool PlotCanvas::sweepMode() const {
    if (!payload_) return false;
    const auto figures = pageFigures(*payload_, page_);
    return figures.size() == 1 && payload_->figures[figures.front()].kind == "sweep_bifurcation";
}

SweepPlot* PlotCanvas::shownSweepPlot() {
    if (!sweepMode()) return nullptr;
    if (!sweepPlot_) { sweepPlot_ = std::make_shared<SweepPlot>(); sweepPlot_->setStart(sweepStart_); }
    if (sweepPayload_ != payload_ || sweepPage_ != page_) {
        sweepPayload_ = payload_; sweepPage_ = page_;
        sweepPlot_->load(payload_->figures[pageFigures(*payload_, page_).front()], payload_->source + "|" + payload_->view);
    }
    return sweepPlot_.get();
}

void PlotCanvas::toggleSweepBoard() {
    if (auto* plot = shownSweepPlot()) plot->toggleRuns();
}

void PlotCanvas::setSweepNotice(std::wstring message) {
    if (auto* plot = shownSweepPlot()) {
        plot->setNotice(std::move(message));
        InvalidateRect(window_, nullptr, FALSE);
    }
}

void PlotCanvas::syncSweepTooltips(std::vector<std::pair<RECT, std::wstring>> tools) {
    if (std::equal(tools.begin(), tools.end(), sweepTools_.begin(), sweepTools_.end(),
        [](const auto& a, const auto& b) { return EqualRect(&a.first, &b.first) && a.second == b.second; })) return;
    if (!sweepTooltip_ && !tools.empty()) {
        sweepTooltip_ = CreateWindowExW(WS_EX_TOPMOST | WS_EX_TRANSPARENT, TOOLTIPS_CLASSW, nullptr,
            WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, CW_USEDEFAULT, CW_USEDEFAULT, CW_USEDEFAULT, CW_USEDEFAULT,
            window_, nullptr, GetModuleHandleW(nullptr), nullptr);
        if (sweepTooltip_) {
            SendMessageW(sweepTooltip_, TTM_SETMAXTIPWIDTH, 0, 360);
        }
    }
    if (!sweepTooltip_) return;
    hoverSweepTooltip(0);
    TTTOOLINFOW tool{};
    tool.cbSize = TTTOOLINFOW_V1_SIZE;
    tool.hwnd = window_;
    for (std::size_t i = 0; i < sweepTools_.size(); ++i) {
        tool.uId = i + 1;
        SendMessageW(sweepTooltip_, TTM_DELTOOLW, 0, reinterpret_cast<LPARAM>(&tool));
    }
    sweepTools_ = std::move(tools);
    tool.uFlags = TTF_TRACK | TTF_ABSOLUTE;
    for (std::size_t i = 0; i < sweepTools_.size(); ++i) {
        tool.uId = i + 1;
        tool.rect = sweepTools_[i].first;
        tool.lpszText = sweepTools_[i].second.data();
        SendMessageW(sweepTooltip_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&tool));
    }
}

void PlotCanvas::hoverSweepTooltip(UINT_PTR tool) {
    if (tool == sweepHoveredTool_) return;
    KillTimer(window_, sweepTooltipTimer);
    if (sweepTooltip_ && sweepHoveredTool_) {
        TTTOOLINFOW info{};
        info.cbSize = TTTOOLINFOW_V1_SIZE;
        info.hwnd = window_;
        info.uId = sweepHoveredTool_;
        SendMessageW(sweepTooltip_, TTM_TRACKACTIVATE, FALSE, reinterpret_cast<LPARAM>(&info));
    }
    sweepHoveredTool_ = tool;
    if (tool) SetTimer(window_, sweepTooltipTimer, 430, nullptr);
}

void PlotCanvas::paintSweep(HDC target, bool interactive) {
    RECT client{}; GetClientRect(window_, &client);
    const int width = std::max(1L, client.right), height = std::max(1L, client.bottom);
    shownSweepPlot();
    const auto figure = pageFigures(*payload_, page_).front();
    // Limits set from outside (render --x-range/--y-range) are taken once; afterwards the plot owns its view.
    if (const auto limits = axisLimits_.find(figure); limits != axisLimits_.end()) {
        sweepPlot_->setView({limits->second.xMin, limits->second.xMax, limits->second.yMin, limits->second.yMax});
        axisLimits_.erase(limits);
    }
    hitRegions_.clear();   // one panel, so callers that list the visible figures find it
    PanelHitRegion region;
    region.figureIndex = figure;
    region.plot = {0, 0, width, height};
    hitRegions_.push_back(region);
    sweepPlot_->setScale(static_cast<float>(GetDpiForWindow(window_)) / 96.0f);
    // The window keeps its surface from frame to frame: a new one costs as much as drawing the samples.
    const bool kept = interactive && frameBits_ && frameSize_.cx == width && frameSize_.cy == height;
    BITMAPINFO info{};
    info.bmiHeader.biSize = sizeof(info.bmiHeader);
    info.bmiHeader.biWidth = width; info.bmiHeader.biHeight = -height;   // top-down rows
    info.bmiHeader.biPlanes = 1; info.bmiHeader.biBitCount = 32; info.bmiHeader.biCompression = BI_RGB;
    void* bits = frameBits_;
    HDC memory = CreateCompatibleDC(target);
    HBITMAP section = kept ? frame_ : CreateDIBSection(memory, &info, DIB_RGB_COLORS, &bits, nullptr, 0);
    if (!memory || !section || !bits) {
        if (section && !kept) DeleteObject(section);
        if (memory) DeleteDC(memory);
        return;
    }
    const auto previous = SelectObject(memory, section);
    GdiFlush();   // the last copy to the window has read the surface before it is written again
    sweepPlot_->setBare(payload_->figures[figure].interaction == "view");
    {
        Gdiplus::Graphics graphics(memory);
        graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        graphics.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAliasGridFit);
        sweepPlot_->paint(graphics, static_cast<std::uint32_t*>(bits), width,
                          Gdiplus::RectF(0, 0, static_cast<float>(width), static_cast<float>(height)),
                          interactive && payload_->figures[figure].interaction != "none");   // a still picture is whole at once
    }
    BitBlt(target, 0, 0, width, height, memory, 0, 0, SRCCOPY);
    SelectObject(memory, previous);
    DeleteDC(memory);
    if (!interactive) DeleteObject(section);
    else if (!kept) {
        dropFrame();
        frame_ = section; frameBits_ = static_cast<std::uint32_t*>(bits); frameSize_ = {width, height};
    }
    if (interactive) syncSweepTooltips(sweepPlot_->toolbarTooltips());
    if (interactive && sweepPlot_->detailPending()) SetTimer(window_, sweepDetailTimer, USER_TIMER_MINIMUM, nullptr);
    else KillTimer(window_, sweepDetailTimer);
}

bool PlotCanvas::sweepInput(UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_TIMER && wparam == sweepTooltipTimer) {
        KillTimer(window_, sweepTooltipTimer);
        if (sweepTooltip_ && sweepHoveredTool_ && sweepHoveredTool_ <= sweepTools_.size()) {
            const auto& rect = sweepTools_[sweepHoveredTool_ - 1].first;
            POINT current{};
            GetCursorPos(&current);
            ScreenToClient(window_, &current);
            if (PtInRect(&rect, current)) {
                POINT anchor{rect.left, rect.bottom + 4};
                ClientToScreen(window_, &anchor);
                TTTOOLINFOW info{};
                info.cbSize = TTTOOLINFOW_V1_SIZE;
                info.hwnd = window_;
                info.uId = sweepHoveredTool_;
                SendMessageW(sweepTooltip_, TTM_TRACKPOSITION, 0, MAKELPARAM(anchor.x, anchor.y));
                SendMessageW(sweepTooltip_, TTM_TRACKACTIVATE, TRUE, reinterpret_cast<LPARAM>(&info));
            } else hoverSweepTooltip(0);
        }
        return true;
    }
    if (message == WM_TIMER && wparam == sweepDetailTimer) {
        if (sweepPlot_ && (sweepPlot_->pollSelection() || sweepPlot_->detailChanged())) InvalidateRect(window_, nullptr, FALSE);
        if (!sweepMode() || !sweepPlot_ || !sweepPlot_->detailPending()) {
            KillTimer(window_, sweepDetailTimer);
            InvalidateRect(window_, nullptr, FALSE);
        }
        return true;
    }
    auto* currentPlot = shownSweepPlot();
    if (!currentPlot) return false;
    auto& plot = *currentPlot;
    const bool wasVolume = plot.volumeShown();
    // Ctrl is auto-adhere: Select point for as long as it is held, its line snapping to the marks (SweepPlotAdhere.cpp).
    if (message == WM_MOUSEMOVE || message == WM_KEYDOWN || message == WM_KEYUP || message == WM_LBUTTONDOWN)
        if (plot.setAdhere((GetKeyState(VK_CONTROL) & 0x8000) != 0)) InvalidateRect(window_, nullptr, FALSE);
    const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
    bool redraw = false;
    switch (message) {
    case WM_MOUSEWHEEL: {
        hoverSweepTooltip(0);
        POINT local = point; ScreenToClient(window_, &local);
        // About the cursor: both axes; Ctrl the value only; Shift the parameter only.
        const auto keys = GET_KEYSTATE_WPARAM(wparam);
        redraw = plot.wheel(local, GET_WHEEL_DELTA_WPARAM(wparam), (keys & MK_SHIFT) != 0, (keys & MK_CONTROL) != 0);
        // The sweep owns these bounds. The generic panel zoom also hits the toolbar
        // and would apply ranges computed from a different coordinate transform.
        break;
    }
    case WM_LBUTTONDOWN:
        hoverSweepTooltip(0);
        SetFocus(window_);
        redraw = plot.pointerDown(point, (wparam & MK_CONTROL) != 0, (wparam & MK_SHIFT) != 0);   // Shift zooms to a box
        if (plot.dragging()) SetCapture(window_);
        gesture::show(plot.pointer(point));   // the hand closes
        break;
    case WM_MOUSEMOVE: {
        TRACKMOUSEEVENT tracking{sizeof(tracking), TME_LEAVE, window_, 0};
        TrackMouseEvent(&tracking);
        const auto hit = std::find_if(sweepTools_.begin(), sweepTools_.end(), [&](const auto& tool) {
            return PtInRect(&tool.first, point);
        });
        hoverSweepTooltip(plot.dragging() || hit == sweepTools_.end() ? 0 : std::distance(sweepTools_.begin(), hit) + 1);
        redraw = plot.pointerMove(point);
        gesture::show(plot.pointer(point));
        if (plot.selection().busy()) SetTimer(window_, sweepDetailTimer, USER_TIMER_MINIMUM, nullptr);   // it says when it is ready
        break;
    }
    case WM_RBUTTONDOWN:
        if (!plot.cancelSweepDrag()) return false;
        if (GetCapture() == window_) ReleaseCapture();
        SendMessageW(GetParent(window_), kSweepRangeSelectedMessage, 1, 0);
        redraw = true;
        break;
    case WM_LBUTTONUP: {
        const bool wasSweepDrag = plot.sweepDragActive();
        redraw = plot.pointerUp(point);
        if (GetCapture() == window_) ReleaseCapture();
        gesture::show(plot.pointer(point));
        if (auto selection = plot.takeSweepSelection()) {
            sweepSelection_ = std::move(selection);
            PostMessageW(GetParent(window_), kSweepRangeSelectedMessage, 0, 0);
        } else if (wasSweepDrag) {
            SendMessageW(GetParent(window_), kSweepRangeSelectedMessage, 1, 0);
        }
        break;
    }
    case WM_LBUTTONDBLCLK:
        redraw = plot.doubleClick(point) || plot.pointerDown(point, false);
        if (plot.dragging()) SetCapture(window_);
        break;
    case WM_XBUTTONDOWN: if (GET_XBUTTON_WPARAM(wparam) != XBUTTON1) return false; redraw = plot.back(); break;
    case WM_KEYUP:
        if (wparam != VK_CONTROL && wparam != VK_SHIFT) return false;
        redraw = true;
        break;
    case WM_KILLFOCUS:
        if (plot.setAdhere(false)) InvalidateRect(window_, nullptr, FALSE);
        return false;
    case WM_KEYDOWN:
        if (wparam == VK_CONTROL || wparam == VK_SHIFT) redraw = true;
        else if (plot.toolbarKey(wparam)) redraw = true;
        else if (wparam == VK_BACK) redraw = plot.back();
        else if (wparam == VK_HOME) redraw = plot.reset();
        else if (wparam == 'S') redraw = plot.toggleSweepSelection();
        else if (wparam == VK_ESCAPE && (plot.cancelPointDrag() || plot.cancelSweepSelection())) {
            if (GetCapture() == window_) ReleaseCapture();
            redraw = true;
        }
        else return false;
        break;
    case WM_MOUSELEAVE: hoverSweepTooltip(0); redraw = plot.leave(); break;
    case WM_CAPTURECHANGED:
        if (plot.dragging()) {
            if (!plot.cancelLegendDrag() && !plot.cancelPointDrag() && !plot.cancelSweepSelection()) plot.pointerUp(point);
            InvalidateRect(window_, nullptr, FALSE);
        }
        return false;
    default: return false;
    }
    if (auto selection = plot.takePointSelection()) {
        if (!sweepPointSelection_) PostMessageW(GetParent(window_), kSweepPointSelectedMessage, 0, 0);
        sweepPointSelection_ = std::move(selection);
    }
    if (wasVolume != plot.volumeShown())
        PostMessageW(GetParent(window_), kSweepBoardLayoutMessage, 0, 0);
    if (plot.takePointSelectionClosed()) {
        sweepPointSelection_.reset();
        PostMessageW(GetParent(window_), kSweepPointClosedMessage, 0, 0);
    }
    if (plot.takeLyapunovBackfill()) PostMessageW(GetParent(window_), kSweepLyapunovMessage, 0, 0);
    if (plot.takeConsolidateRequest()) PostMessageW(GetParent(window_), kSweepConsolidateMessage, 0, 0);
    if (plot.takeCurveSearchRequest()) PostMessageW(GetParent(window_), kSweepFindCurvesMessage, 0, 0);
    if (redraw) InvalidateRect(window_, nullptr, FALSE); // coalesce input; never synchronously paint each mouse message
    return true;
}

void PlotCanvas::setLiveResize(bool on) {
    if (liveResize_ == on) return;
    liveResize_ = on;
    if (!on && window_) InvalidateRect(window_, nullptr, FALSE);
}

void PlotCanvas::dropFrame() {
    if (frame_) DeleteObject(frame_);
    frame_ = nullptr; frameBits_ = nullptr;
    frameSize_ = {};
}

void PlotCanvas::paintWindow(HDC target) {
    RECT client{}; GetClientRect(window_, &client);
    const int width = std::max(1L, client.right), height = std::max(1L, client.bottom);
    HDC memory = CreateCompatibleDC(target);
    if (!memory) { paint(target, true); return; }
    if (liveResize_ && frame_) {   // the last frame, stretched: no sample is visited during the drag
        const auto previous = SelectObject(memory, frame_);
        SetStretchBltMode(target, COLORONCOLOR);
        StretchBlt(target, 0, 0, width, height, memory, 0, 0, frameSize_.cx, frameSize_.cy, SRCCOPY);
        SelectObject(memory, previous);
        DeleteDC(memory);
        return;
    }
    if (sweepMode()) { DeleteDC(memory); paint(target, true); return; }   // it has its own surface
    HBITMAP bitmap = CreateCompatibleBitmap(target, width, height);
    if (!bitmap) { DeleteDC(memory); paint(target, true); return; }
    const auto previous = SelectObject(memory, bitmap);
    paint(memory, true);
    BitBlt(target, 0, 0, width, height, memory, 0, 0, SRCCOPY);
    SelectObject(memory, previous);
    DeleteDC(memory);
    dropFrame();
    frame_ = bitmap;
    frameSize_ = {width, height};
}

}  // namespace dsl
