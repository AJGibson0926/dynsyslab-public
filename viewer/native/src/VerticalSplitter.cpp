#include "dynsyslab_viewer/VerticalSplitter.hpp"

#include <windowsx.h>

#include <cstdlib>

#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>

namespace dsl {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabVerticalSplitter";

}  // namespace

bool VerticalSplitter::registerClass(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_SIZEWE);
    type.lpszClassName = kClassName;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

bool VerticalSplitter::create(HWND parent, int controlId, Pane pane) {
    pane_ = pane;
    const HINSTANCE instance = reinterpret_cast<HINSTANCE>(
        GetWindowLongPtrW(parent, GWLP_HINSTANCE));
    if (!registerClass(instance)) return false;
    window_ = CreateWindowExW(0, kClassName, L"", WS_CHILD | WS_VISIBLE |
        WS_CLIPSIBLINGS, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(controlId)), instance, this);
    return window_ != nullptr;
}

void VerticalSplitter::move(int x, int y, int width, int height) {
    MoveWindow(window_, x, y, std::max(1, width), std::max(1, height), TRUE);
}

void VerticalSplitter::show(bool visible) {
    ShowWindow(window_, visible ? SW_SHOW : SW_HIDE);
}

void VerticalSplitter::reportPosition() {
    POINT cursor{};
    if (!GetCursorPos(&cursor)) return;
    HWND parent = GetParent(window_);
    ScreenToClient(parent, &cursor);
    pending_ = false;
    lastReport_ = GetTickCount64();
    SendMessageW(parent, kVerticalSplitterMovedMessage,
        static_cast<WPARAM>(GetDlgCtrlID(window_)), static_cast<LPARAM>(cursor.x));
}

void VerticalSplitter::setCollapsed(bool collapsed) {
    if (collapsed_ == collapsed) return;
    collapsed_ = collapsed;
    if (window_) InvalidateRect(window_, nullptr, FALSE);
}

namespace {
// The pull-tab: the middle 56 px (DPI-scaled) of the splitter.
RECT pullTab(HWND window) {
    RECT area{}; GetClientRect(window, &area);
    const int half = MulDiv(28, static_cast<int>(GetDpiForWindow(window)), 96);
    const int middle = (area.top + area.bottom) / 2;
    return {area.left, middle - half, area.right, middle + half};
}
}  // namespace

const wchar_t* VerticalSplitter::cursorAt(POINT client) const {
    const RECT tab = pullTab(window_);
    return PtInRect(&tab, client) ? IDC_HAND : IDC_SIZEWE;
}

void VerticalSplitter::endDrag() {
    if (!dragging_) return;
    dragging_ = false;
    KillTimer(window_, 1);
    const HWND parent = GetParent(window_);
    const auto id = static_cast<WPARAM>(GetDlgCtrlID(window_));
    if (moved_) reportPosition();   // the final position, even when the last move was throttled
    SendMessageW(GetParent(window_), kVerticalSplitterDragMessage, static_cast<WPARAM>(GetDlgCtrlID(window_)), 0);
    if (!moved_ && onTab_) SendMessageW(parent, kVerticalSplitterToggleMessage, id, 0);
    InvalidateRect(window_, nullptr, FALSE);
}

void VerticalSplitter::paint(HDC target) const {
    RECT area{};
    GetClientRect(window_, &area);
    const auto fill = [&](const RECT& where, COLORREF color) {
        const auto brush = CreateSolidBrush(color);
        FillRect(target, &where, brush);
        DeleteObject(brush);
    };
    const int center = (area.left + area.right) / 2;
    fill(area, theme::background);
    fill({center - 1, area.top, center + 1, area.bottom}, hovered_ || dragging_ ? theme::accent : theme::border);
    // The pull-tab: a filled handle with a chevron toward where the pane goes on a click.
    const RECT tab = pullTab(window_);
    fill(tab, overTab_ || dragging_ ? theme::accent : theme::muted);
    const auto px = [&](int size) { return MulDiv(size, static_cast<int>(GetDpiForWindow(window_)), 96); };
    const auto pen = CreatePen(PS_SOLID, std::max(1, px(3) / 2), RGB(255, 255, 255));
    const auto old = SelectObject(target, pen);
    const int cy = (tab.top + tab.bottom) / 2, d = (collapsed_ == (pane_ == Pane::left) ? 1 : -1) * px(3) / 2;
    const POINT chevron[]{{center - d, cy - px(5)}, {center + d, cy}, {center - d, cy + px(5)}};
    Polyline(target, chevron, 3);
    SelectObject(target, old);
    DeleteObject(pen);
}

// The parent relayouts on every report, so moves are coalesced to about 30 per second; the capture
// holds the drag when the cursor leaves the thin splitter.
LRESULT VerticalSplitter::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    if (messageValue == WM_SETCURSOR) {
        POINT at{};
        GetCursorPos(&at);
        ScreenToClient(window_, &at);
        SetCursor(LoadCursorW(nullptr, dragging_ && moved_ ? IDC_SIZEWE : cursorAt(at)));
        return TRUE;
    }
    if (messageValue == WM_LBUTTONDOWN) {
        dragging_ = true; moved_ = false;
        GetCursorPos(&down_);
        POINT local{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        const RECT tab = pullTab(window_);
        onTab_ = PtInRect(&tab, local) != FALSE;
        SetCapture(window_);
        SendMessageW(GetParent(window_), kVerticalSplitterDragMessage, static_cast<WPARAM>(GetDlgCtrlID(window_)), 1);
        InvalidateRect(window_, nullptr, FALSE);
        return 0;
    }
    if (messageValue == WM_MOUSEMOVE) {
        if (!hovered_) {
            hovered_ = true;
            TRACKMOUSEEVENT tracking{sizeof(tracking), TME_LEAVE, window_, 0};
            TrackMouseEvent(&tracking);
            InvalidateRect(window_, nullptr, FALSE);
        }
        const RECT tab = pullTab(window_);
        const POINT at{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (const bool over = PtInRect(&tab, at) != FALSE; over != overTab_) { overTab_ = over; InvalidateRect(window_, nullptr, FALSE); }
        if (dragging_ && !moved_) {   // a drag starts after 3 px; less is a click (the pull-tab)
            POINT now{}; GetCursorPos(&now);
            moved_ = std::abs(now.x - down_.x) > 3 || std::abs(now.y - down_.y) > 3;
            if (moved_) SetCursor(LoadCursorW(nullptr, IDC_SIZEWE));
        }
        if (dragging_ && moved_) {
            if (GetTickCount64() - lastReport_ >= 33) reportPosition();
            else if (!pending_) { pending_ = true; SetTimer(window_, 1, 33, nullptr); }
        }
        return 0;
    }
    if (messageValue == WM_TIMER && wparam == 1) {
        KillTimer(window_, 1);
        if (dragging_ && pending_) reportPosition();
        return 0;
    }
    if (messageValue == WM_MOUSELEAVE) {
        hovered_ = overTab_ = false;
        InvalidateRect(window_, nullptr, FALSE);
        return 0;
    }
    if (messageValue == WM_LBUTTONUP) {
        endDrag();
        if (GetCapture() == window_) ReleaseCapture();
        return 0;
    }
    if (messageValue == WM_CAPTURECHANGED) {
        endDrag();
        return 0;
    }
    if (messageValue == WM_PRINTCLIENT) {   // a picture of the window
        paint(reinterpret_cast<HDC>(wparam));
        return 0;
    }
    if (messageValue == WM_PAINT) {
        PAINTSTRUCT state{};
        paint(BeginPaint(window_, &state));
        EndPaint(window_, &state);
        return 0;
    }
    const LRESULT result = DefWindowProcW(window_, messageValue, wparam, lparam);
    if (messageValue == WM_NCDESTROY) window_ = nullptr;
    return result;
}

LRESULT CALLBACK VerticalSplitter::procedure(
    HWND window, UINT messageValue, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<VerticalSplitter*>(
        GetWindowLongPtrW(window, GWLP_USERDATA));
    if (messageValue == WM_NCCREATE) {
        self = static_cast<VerticalSplitter*>(
            reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    return self ? self->message(messageValue, wparam, lparam) :
        DefWindowProcW(window, messageValue, wparam, lparam);
}

}  // namespace dsl
