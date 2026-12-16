#include "dynsyslab_viewer/StatusStrip.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace dsl {
namespace {
constexpr auto kClass = L"DynSysLabStatusStrip";
constexpr auto kEventTimeMs = 7000;

std::optional<double> bounded(std::optional<double> fraction) {
    if (!fraction || !std::isfinite(*fraction)) return {};
    return std::clamp(*fraction, 0., 1.);
}

void fill(HDC dc, const RECT& bounds, COLORREF shade) {
    SetDCBrushColor(dc, shade);
    FillRect(dc, &bounds, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
}
}  // namespace

bool StatusStrip::create(HWND parent, HFONT font) {
    font_ = font;
    WNDCLASSW windowClass{};
    windowClass.hInstance = GetModuleHandleW(nullptr);
    windowClass.lpfnWndProc = procedure;
    windowClass.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    windowClass.lpszClassName = kClass;
    if (!RegisterClassW(&windowClass) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    return CreateWindowExW(0, kClass, L"", WS_CHILD | WS_VISIBLE, 0, 0, 0, 0,
        parent, nullptr, windowClass.hInstance, this) != nullptr;
}

void StatusStrip::progress(std::string_view operation, std::wstring message, std::optional<double> fraction) {
    const auto match = std::find_if(operations_.begin(), operations_.end(), [&](const auto& item) {
        return item.key == operation;
    });
    Entry entry{std::move(message), bounded(fraction)};
    if (match == operations_.end()) operations_.push_back({std::string(operation), std::move(entry)});
    else match->value = std::move(entry);
    update();
}

void StatusStrip::finish(std::string_view operation, std::wstring message) {
    operations_.erase(std::remove_if(operations_.begin(), operations_.end(), [&](const auto& item) {
        return item.key == operation;
    }), operations_.end());
    if (message.empty()) update();
    else event(std::move(message));
}

void StatusStrip::event(std::wstring message) {
    event_ = std::move(message);
    eventUntil_ = GetTickCount64() + kEventTimeMs;
    update();
}

void StatusStrip::context(std::wstring message) {
    if (context_ == message) return;
    context_ = std::move(message);
    update();
}

void StatusStrip::background(std::wstring message, std::optional<double> fraction) {
    background_ = {std::move(message), bounded(fraction)};
    update();
}

void StatusStrip::tick() {
    if (!event_.empty() && GetTickCount64() >= eventUntil_) {
        event_.clear();
        update();
    }
}

void StatusStrip::update() {
    Entry next = background_;
    if (!event_.empty()) next = {event_, {}};
    if (!context_.empty()) next = {context_, {}};
    if (!operations_.empty()) next = operations_.back().value;
    const auto nextEvent = next.message == event_ ? std::wstring{} : event_;
    if (displayed_.message == next.message && displayed_.fraction == next.fraction && displayedEvent_ == nextEvent) return;
    displayed_ = std::move(next);
    displayedEvent_ = nextEvent;
    std::wstring accessible = displayed_.message;
    if (displayed_.fraction)
        accessible += L" · " + std::to_wstring(std::lround(*displayed_.fraction * 100)) + L"%";
    if (!displayedEvent_.empty()) accessible += L" · " + displayedEvent_;
    if (!window_) return;
    SetWindowTextW(window_, accessible.c_str());
    NotifyWinEvent(EVENT_OBJECT_NAMECHANGE, window_, OBJID_CLIENT, CHILDID_SELF);
    InvalidateRect(window_, nullptr, FALSE);
}

void StatusStrip::paint(HDC dc) const {
    RECT area{};
    GetClientRect(window_, &area);
    fill(dc, area, theme::background);
    fill(dc, RECT{0, 0, area.right, 1}, theme::border);
    if (displayed_.message.empty()) return;
    const auto units = [&](int dips) { return theme::scalePixels(window_, dips); };
    const auto oldFont = SelectObject(dc, font_);
    const auto oldMode = SetBkMode(dc, TRANSPARENT);
    const auto oldColor = SetTextColor(dc, theme::text);
    const LONG margin = theme::metrics(window_).margin;
    RECT text{margin, 1, std::max(margin, area.right - margin), area.bottom};
    RECT eventBounds{};
    if (!displayedEvent_.empty() && area.right >= units(600)) {
        eventBounds = {area.right / 2, 1, area.right - margin, area.bottom};
        text.right = eventBounds.left - units(16);
    }
    const LONG messageRight = text.right;
    const auto& message = displayed_.message;
    const int count = static_cast<int>(message.size());
    const LONG trackWidth = units(96), spacer = units(10), numberWidth = units(38);
    if (displayed_.fraction && text.right - text.left > trackWidth + numberWidth + units(100)) {
        SIZE extent{};
        GetTextExtentPoint32W(dc, message.data(), count, &extent);
        const LONG trackStart = std::min(text.left + extent.cx + spacer, text.right - trackWidth - numberWidth);
        text.right = trackStart - spacer;
        const LONG trackHeight = std::max(1, units(3));
        const LONG trackTop = (area.bottom - trackHeight) / 2;
        fill(dc, RECT{trackStart, trackTop, trackStart + trackWidth, trackTop + trackHeight}, theme::border);
        const LONG length = std::lround(trackWidth * *displayed_.fraction);
        if (length > 0)
            fill(dc, RECT{trackStart, trackTop, trackStart + length, trackTop + trackHeight}, theme::accent);
        RECT percentage{trackStart + trackWidth + units(6), 1, messageRight, area.bottom};
        const auto number = std::to_wstring(std::lround(*displayed_.fraction * 100)) + L"%";
        DrawTextW(dc, number.c_str(), -1, &percentage, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_NOPREFIX);
    }
    DrawTextW(dc, message.c_str(), count, &text,
        DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
    if (eventBounds.right > eventBounds.left) {
        SetTextColor(dc, theme::muted);
        DrawTextW(dc, displayedEvent_.c_str(), -1, &eventBounds,
            DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
    }
    SetTextColor(dc, oldColor);
    SetBkMode(dc, oldMode);
    SelectObject(dc, oldFont);
}

LRESULT CALLBACK StatusStrip::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* strip = reinterpret_cast<StatusStrip*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        const auto* create = reinterpret_cast<const CREATESTRUCTW*>(lparam);
        strip = static_cast<StatusStrip*>(create->lpCreateParams);
        strip->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(strip));
    }
    if (strip) {
        if (message == WM_PAINT) {
            PAINTSTRUCT paintState{};
            const auto dc = BeginPaint(window, &paintState);
            strip->paint(dc);
            EndPaint(window, &paintState);
            return 0;
        }
        if (message == WM_PRINTCLIENT) {
            strip->paint(reinterpret_cast<HDC>(wparam));
            return 0;
        }
        if (message == WM_ERASEBKGND) return 1;
        if (message == WM_NCDESTROY) {
            strip->window_ = nullptr;
            SetWindowLongPtrW(window, GWLP_USERDATA, 0);
        }
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
