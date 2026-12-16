#include "dynsyslab_viewer/OrnamentalComboBox.hpp"

#include "dynsyslab_viewer/GdiBackBuffer.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <commctrl.h>
#include <string>
#include <uxtheme.h>

namespace dsl {
namespace {

constexpr UINT_PTR kSubclassId = 0xd51c;

struct ComboState {
    GdiBackBuffer backBuffer;
    bool hovered{};
};

int scaled(HWND window, int value) {
    const UINT dpi = GetDpiForWindow(window);
    return MulDiv(value, dpi ? static_cast<int>(dpi) : 96, 96);
}

void fill(HDC dc, const RECT& area, COLORREF color) {
    HBRUSH brush = CreateSolidBrush(color);
    FillRect(dc, &area, brush); DeleteObject(brush);
}

std::wstring selectedText(HWND combo) {
    const LRESULT selected = SendMessageW(combo, CB_GETCURSEL, 0, 0);
    if (selected == CB_ERR) return {};
    const LRESULT length = SendMessageW(combo, CB_GETLBTEXTLEN, selected, 0);
    if (length == CB_ERR) return {};
    std::wstring result(static_cast<std::size_t>(length + 1), L'\0');
    SendMessageW(combo, CB_GETLBTEXT, selected,
                 reinterpret_cast<LPARAM>(result.data()));
    result.resize(static_cast<std::size_t>(length));
    return result;
}

void paintClosed(HWND combo, ComboState& state, HDC dc) {
    RECT area{};
    GetClientRect(combo, &area);
    const auto brush = reinterpret_cast<HBRUSH>(SendMessageW(GetParent(combo), WM_CTLCOLORSTATIC,
        reinterpret_cast<WPARAM>(dc), reinterpret_cast<LPARAM>(combo)));   // it lies flat on its page
    if (brush) FillRect(dc, &area, brush);
    else fill(dc, area, theme::background);
    const bool open = SendMessageW(combo, CB_GETDROPPEDSTATE, 0, 0) != FALSE;
    drawInlineChoice(dc, area, selectedText(combo), reinterpret_cast<HFONT>(SendMessageW(combo, WM_GETFONT, 0, 0)),
        {IsWindowEnabled(combo) != FALSE, state.hovered || open, GetFocus() == combo && !open, true}, GetDpiForWindow(combo));
}

LRESULT CALLBACK comboProcedure(HWND combo, UINT message, WPARAM wparam,
                                LPARAM lparam, UINT_PTR, DWORD_PTR reference) {
    auto* state = reinterpret_cast<ComboState*>(reference);
    if (message == WM_PAINT && state) {
        PAINTSTRUCT paint{}; HDC target = BeginPaint(combo, &paint);
        RECT area{}; GetClientRect(combo, &area);
        HDC frameDc = state->backBuffer.target(target,
            static_cast<int>(area.right), static_cast<int>(area.bottom));
        paintClosed(combo, *state, frameDc);
        if (frameDc != target) state->backBuffer.present(target, paint.rcPaint);
        EndPaint(combo, &paint); return 0;
    }
    if (message == WM_PRINTCLIENT && state) {
        paintClosed(combo, *state, reinterpret_cast<HDC>(wparam)); return 0;
    }
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_MOUSEMOVE && state && !state->hovered) {
        state->hovered = true;
        TRACKMOUSEEVENT tracking{sizeof(tracking), TME_LEAVE, combo, 0};
        TrackMouseEvent(&tracking); InvalidateRect(combo, nullptr, FALSE);
    }
    if (message == WM_MOUSELEAVE && state) {
        state->hovered = false; InvalidateRect(combo, nullptr, FALSE); return 0;
    }
    if (message == WM_NCDESTROY) {
        const LRESULT result = DefSubclassProc(combo, message, wparam, lparam);
        delete state; return result;
    }
    const LRESULT result = DefSubclassProc(combo, message, wparam, lparam);
    if (message == WM_SETFOCUS || message == WM_KILLFOCUS
        || message == WM_ENABLE || message == WM_SETFONT
        || message == CB_SETCURSEL || message == CB_RESETCONTENT
        || message == CB_ADDSTRING || message == CB_SHOWDROPDOWN)
        InvalidateRect(combo, nullptr, FALSE);
    return result;
}

}  // namespace

void drawInlineChoice(HDC dc, const RECT& area, const std::wstring& text, HFONT font, InlineChoiceState state, unsigned dpi) {
    const auto px = [&](int v) { return MulDiv(v, dpi ? static_cast<int>(dpi) : 96, 96); };
    const auto color = !state.enabled ? theme::disabled : state.hot ? theme::blue : theme::text;
    SetBkMode(dc, TRANSPARENT);
    if (font) SelectObject(dc, font);
    SIZE size{};
    GetTextExtentPoint32W(dc, text.c_str(), static_cast<int>(text.size()), &size);
    const int left = area.left + px(3), room = area.right - px(3) - left, arrow = state.options ? px(14) : 0;
    const int right = left + std::clamp(static_cast<int>(size.cx) + arrow, std::min(px(34), std::max(room, 0)), std::max(room, 0));
    RECT words{left, area.top, right - arrow, area.bottom};
    SetTextColor(dc, color);
    DrawTextW(dc, text.c_str(), -1, &words, DT_LEFT | DT_SINGLELINE | DT_VCENTER | DT_END_ELLIPSIS | DT_NOPREFIX);
    const int middle = (area.top + area.bottom) / 2;
    const int under = std::min(static_cast<int>(area.bottom) - px(2), middle + static_cast<int>(size.cy) / 2 + px(2));
    const auto line = [&](COLORREF shade, int width, const POINT* points, int count) {
        const auto pen = CreatePen(PS_SOLID, width, shade);
        const auto old = SelectObject(dc, pen);
        Polyline(dc, points, count);
        SelectObject(dc, old);
        DeleteObject(pen);
    };
    const POINT rule[]{{left, under}, {right, under}};
    line(state.hot && state.enabled ? theme::blue : theme::border, 1, rule, 2);
    if (state.options) {
        const int x = right - px(9), half = px(3);
        const POINT chevron[]{{x, middle - 1}, {x + half, middle + half - 1}, {x + 2 * half + 1, middle - 2}};
        line(!state.enabled ? theme::disabled : state.hot ? theme::blue : theme::muted, std::max(1, px(1)), chevron, 3);
    }
    if (state.focused) {
        const RECT around{area.left, std::max<LONG>(area.top, middle - size.cy / 2 - px(3)), right + px(3), std::min<LONG>(area.bottom, under + px(2))};
        SetTextColor(dc, theme::text);
        DrawFocusRect(dc, &around);
    }
}

void styleOrnamentalComboBox(HWND comboBox) {
    if (!comboBox) return;
    const LONG_PTR style = GetWindowLongPtrW(comboBox, GWL_STYLE);
    if ((style & 0x3) != CBS_DROPDOWNLIST) return;
    DWORD_PTR existing = 0;
    if (GetWindowSubclass(comboBox, comboProcedure, kSubclassId, &existing)) return;

    SetWindowTheme(comboBox, L"", L"");
    const LONG_PTR extended = GetWindowLongPtrW(comboBox, GWL_EXSTYLE);
    SetWindowLongPtrW(comboBox, GWL_EXSTYLE, extended & ~WS_EX_CLIENTEDGE);
    SetWindowPos(comboBox, nullptr, 0, 0, 0, 0,
        SWP_NOMOVE | SWP_NOSIZE | SWP_NOZORDER | SWP_NOACTIVATE
        | SWP_FRAMECHANGED | SWP_NOREDRAW);
    auto* state = new ComboState;
    if (!SetWindowSubclass(comboBox, comboProcedure, kSubclassId,
                           reinterpret_cast<DWORD_PTR>(state))) {
        delete state; return;
    }
    COMBOBOXINFO info{sizeof(info)};
    if (GetComboBoxInfo(comboBox, &info) && info.hwndList)
        SetWindowTheme(info.hwndList, L"Explorer", nullptr);
    InvalidateRect(comboBox, nullptr, FALSE);
}

}  // namespace dsl
