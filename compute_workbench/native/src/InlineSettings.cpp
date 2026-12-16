#include "dynsyslab_compute/InlineSettings.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/GdiBackBuffer.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <algorithm>
#include <cmath>
#include <commctrl.h>
#include <cwchar>
#include <utility>
#include <uxtheme.h>
#include <windowsx.h>

namespace dsl::compute {
namespace {
constexpr wchar_t kClassName[] = L"DynSysLabInlineSettings";
constexpr UINT kLeft = WM_APP + 73;   // the text box lost the focus
constexpr int kNone = -1;

enum class Kind { fixed, text, choice, flag };
struct Cell {
    const InlineSetting* item;
    RECT area, value;
    std::wstring text;
    bool math, blank;
    Kind kind;
};
struct Layout {
    std::vector<Cell> cells;
    std::vector<std::pair<const InlineSettingGroup*, RECT>> titles;
    int height = 0;
};
struct State {
    const dsl::theme::Fonts* fonts = nullptr;
    std::vector<InlineSettingGroup> groups;
    HWND editor = nullptr, editing = nullptr;
    int focused = 0, hot = kNone;
    bool beside = false;
    dsl::GdiBackBuffer buffer;
};
State* stateOf(HWND window) { return reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA)); }

Kind kindOf(HWND source) {
    if (!source) return Kind::fixed;
    wchar_t name[32]{};
    GetClassNameW(source, name, 32);
    return !lstrcmpiW(name, L"ComboBox") ? Kind::choice : !lstrcmpiW(name, L"Button") ? Kind::flag : Kind::text;
}

// "1e-8" and "10000000" as powers of ten; empty: the text as it is.
std::wstring powerOfTen(const std::wstring& text) {
    wchar_t* end = nullptr;
    const double value = std::wcstod(text.c_str(), &end);
    if (text.empty() || *end || !std::isfinite(value) || value == 0) return {};
    if (text.find_first_of(L"eE") == std::wstring::npos && std::abs(value) < 1e5) return {};
    wchar_t form[40]{};
    std::swprintf(form, 40, L"%.10e", value);
    const std::wstring written = form;
    const auto split = written.find(L'e');
    auto mantissa = written.substr(0, split);
    mantissa.erase(mantissa.find_last_not_of(L'0') + 1);
    if (!mantissa.empty() && mantissa.back() == L'.') mantissa.pop_back();
    const auto power = L"10^{" + std::to_wstring(std::wcstol(written.c_str() + split + 1, nullptr, 10)) + L"}";
    return mantissa == L"1" ? power : mantissa == L"-1" ? L"-" + power : mantissa + L" \\times " + power;
}

// Words, symbols and values stand on one line of writing: the same size, the same baseline.
struct Writing {
    float pixels;
    int row, baseline;   // of a row: its height, and the baseline below its top
};
Writing writingOf(HWND window, HDC dc, HFONT font) {
    const auto old = SelectObject(dc, font);
    TEXTMETRICW metric{};
    GetTextMetricsW(dc, &metric);
    SelectObject(dc, old);
    const int row = std::max<int>(scalePixels(window, 25), metric.tmHeight + scalePixels(window, 6));
    return {float(metric.tmHeight - metric.tmInternalLeading), row, (row - metric.tmHeight) / 2 + metric.tmAscent};
}
int symbolWidth(HDC dc, const std::wstring& tex, float pixels) {
    Gdiplus::Graphics graphics(dc);
    return int(std::ceil(dsl::measureInlineMath(graphics, tex, pixels).width));
}
void writeSymbols(HDC dc, const std::wstring& tex, int x, int baseline, float pixels, COLORREF color) {
    Gdiplus::Graphics graphics(dc);
    graphics.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    dsl::drawInlineMath(graphics, tex, float(x), float(baseline), pixels, color);
}
void writeWords(HDC dc, const std::wstring& text, int x, int baseline, int right, HFONT font, COLORREF color) {
    const auto old = SelectObject(dc, font);
    TEXTMETRICW metric{};
    GetTextMetricsW(dc, &metric);
    SetTextColor(dc, color);
    RECT where{x, baseline - metric.tmAscent, right, baseline + metric.tmDescent};
    DrawTextW(dc, text.c_str(), -1, &where, DT_LEFT | DT_SINGLELINE | DT_TOP | DT_NOPREFIX | DT_END_ELLIPSIS);
    SelectObject(dc, old);
}

int plainWidth(HDC dc, const std::wstring& text, HFONT font) {
    const auto old = SelectObject(dc, font);
    SIZE size{};
    GetTextExtentPoint32W(dc, text.c_str(), int(text.size()), &size);
    SelectObject(dc, old);
    return size.cx;
}

Layout geometry(HWND window, HDC dc, const State& state, int width) {
    const auto px = [&](int v) { return scalePixels(window, v); };
    const auto writing = writingOf(window, dc, state.fonts->body);
    const int row = writing.row, title = px(21), gap = px(22), equals = px(24);
    Layout out;
    int top = 0, indent = 0;
    const auto shown = [](const InlineSetting& item) { return !item.when || checked(item.when); };
    if (state.beside) for (const auto& group : state.groups)
        if (!group.title.empty() && std::any_of(group.items.begin(), group.items.end(), shown))
            indent = std::max(indent, plainWidth(dc, group.title, state.fonts->heading) + px(18));
    if (indent > width / 2) indent = 0;
    for (const auto& group : state.groups) {
        if (std::none_of(group.items.begin(), group.items.end(), shown)) continue;
        if (!group.title.empty() && indent) out.titles.push_back({&group, {0, top, indent, top + row}});
        else if (!group.title.empty()) {
            if (top) top += px(5);
            out.titles.push_back({&group, {0, top, width, top + title}});
            top += title;
        }
        int x = indent;
        for (const auto& item : group.items) {
            if (!shown(item)) continue;
            Cell cell{&item, {}, {}, item.value, !item.source && item.math, false, kindOf(item.source)};
            if (cell.kind == Kind::choice) cell.text = dsl::wide(selectedText(item.source));
            if (cell.kind == Kind::flag) cell.text = checked(item.source) ? L"yes" : L"no";
            if (cell.kind == Kind::text) {
                const auto entered = windowText(item.source);
                wchar_t* end = nullptr;
                const bool zero = item.zeroIsBlank && std::wcstod(entered.c_str(), &end) == 0 && end != entered.c_str() && !*end;
                cell.blank = entered.empty() || zero;
                const auto power = powerOfTen(entered);
                cell.math = !cell.blank && !power.empty();
                cell.text = cell.blank ? item.blank.empty() ? L"—" : item.blank : cell.math ? power : entered;
            }
            const int label = item.math ? symbolWidth(dc, item.label, writing.pixels) : plainWidth(dc, item.label, state.fonts->body);
            const int value = std::max(px(14), cell.math ? symbolWidth(dc, cell.text, writing.pixels) : plainWidth(dc, cell.text, state.fonts->body))
                + (cell.kind == Kind::choice ? px(13) : 0);
            const int all = std::min(width - indent, label + equals + value);
            if (x > indent && x + all > width) { x = indent; top += row; }
            cell.area = {x, top, x + all, top + row};
            cell.value = {std::min(x + label + equals, x + all), top, x + all, top + row};
            out.cells.push_back(std::move(cell));
            x += all + gap;
        }
        top += row;
    }
    out.height = top;
    return out;
}

Layout current(HWND window, const State& state) {
    RECT area{};
    GetClientRect(window, &area);
    const auto dc = GetDC(window);
    auto out = geometry(window, dc, state, area.right);
    ReleaseDC(window, dc);
    return out;
}

void paint(HWND window, const State& state, HDC dc) {
    RECT area{};
    GetClientRect(window, &area);
    const auto background = CreateSolidBrush(dsl::theme::background);
    FillRect(dc, &area, background);
    DeleteObject(background);
    SetBkMode(dc, TRANSPARENT);
    const auto px = [&](int v) { return scalePixels(window, v); };
    const auto writing = writingOf(window, dc, state.fonts->body);
    const auto layout = geometry(window, dc, state, area.right);
    const bool enabled = IsWindowEnabled(window), focus = GetFocus() == window;
    for (const auto& [group, where] : layout.titles)
        writeWords(dc, group->title, where.left, where.bottom - where.top == writing.row ? where.top + writing.baseline : where.bottom - px(6), where.right, state.fonts->heading, dsl::theme::text);
    for (int k = 0; k < int(layout.cells.size()); ++k) {
        const auto& cell = layout.cells[std::size_t(k)];
        const int baseline = cell.area.top + writing.baseline;
        if (cell.item->math) writeSymbols(dc, cell.item->label, cell.area.left, baseline, writing.pixels, dsl::theme::accent);
        else writeWords(dc, cell.item->label, cell.area.left, baseline, cell.value.left - px(20), state.fonts->body, dsl::theme::muted);
        writeSymbols(dc, L"=", cell.value.left - px(20), baseline, writing.pixels, dsl::theme::muted);
        if (state.editor && cell.item->source == state.editing) continue;
        const bool hot = k == state.hot && cell.kind != Kind::fixed;
        const auto color = !enabled ? dsl::theme::disabled : hot ? dsl::theme::blue : cell.blank ? dsl::theme::muted : dsl::theme::text;
        RECT value = cell.value;
        if (cell.kind == Kind::choice) value.right -= px(13);
        if (cell.math) writeSymbols(dc, cell.text, value.left, baseline, writing.pixels, color);
        else writeWords(dc, cell.text, value.left, baseline, value.right, state.fonts->body, color);
        if (cell.kind == Kind::fixed) continue;
        const auto line = CreatePen(PS_SOLID, 1, hot ? dsl::theme::blue : dsl::theme::border);
        const auto old = SelectObject(dc, line);
        MoveToEx(dc, cell.value.left, cell.value.bottom - px(3), nullptr);
        LineTo(dc, cell.value.right, cell.value.bottom - px(3));
        SelectObject(dc, old);
        DeleteObject(line);
        if (cell.kind == Kind::choice) {   // a small arrow: a list opens
            const int x = cell.value.right - px(9), y = baseline - int(writing.pixels * .36f), half = px(3);
            const auto arrow = CreatePen(PS_SOLID, std::max(1, px(1)), hot ? dsl::theme::blue : dsl::theme::muted);
            const auto before = SelectObject(dc, arrow);
            MoveToEx(dc, x, y, nullptr);
            LineTo(dc, x + half, y + half);
            LineTo(dc, x + 2 * half + 1, y - 1);
            SelectObject(dc, before);
            DeleteObject(arrow);
        }
        if (focus && k == state.focused) {
            const RECT around{cell.value.left - px(3), cell.value.top + px(1), cell.value.right + px(3), cell.value.bottom - px(1)};
            SetTextColor(dc, dsl::theme::text);
            DrawFocusRect(dc, &around);
        }
    }
}

void notify(HWND source, int code) {
    SendMessageW(GetParent(source), WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(source), code), reinterpret_cast<LPARAM>(source));
}

void closeEditor(HWND window, State& state, bool keep) {
    const auto editor = std::exchange(state.editor, nullptr);
    const auto source = std::exchange(state.editing, nullptr);
    if (!editor) return;
    const auto entered = windowText(editor);
    DestroyWindow(editor);
    InvalidateRect(window, nullptr, FALSE);
    if (!keep || entered == windowText(source)) return;
    SetWindowTextW(source, entered.c_str());
    wchar_t name[16]{};
    GetClassNameW(source, name, 16);
    if (lstrcmpiW(name, L"Edit") != 0) notify(source, EN_CHANGE);   // an edit control has said so itself
}

void open(HWND window, State& state, int index);

LRESULT CALLBACK editorProcedure(HWND editor, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR, DWORD_PTR reference) {
    const auto window = reinterpret_cast<HWND>(reference);
    auto* state = stateOf(window);
    if (state && message == WM_KEYDOWN && (wparam == VK_RETURN || wparam == VK_ESCAPE)) {
        closeEditor(window, *state, wparam == VK_RETURN);
        SetFocus(window);
        return 0;
    }
    if (state && message == WM_KEYDOWN && wparam == VK_TAB) {   // on to the next value
        const int next = state->focused + (GetKeyState(VK_SHIFT) < 0 ? -1 : 1);
        closeEditor(window, *state, true);
        SetFocus(window);
        open(window, *state, next);
        return 0;
    }
    if (message == WM_GETDLGCODE) return DLGC_WANTALLKEYS;
    if (message == WM_CHAR && (wparam == L'\r' || wparam == L'\t' || wparam == 27)) return 0;
    if (state && message == WM_KILLFOCUS) PostMessageW(window, kLeft, reinterpret_cast<WPARAM>(editor), 0);
    return DefSubclassProc(editor, message, wparam, lparam);
}

void open(HWND window, State& state, int index) {
    closeEditor(window, state, true);
    const auto layout = current(window, state);
    if (index < 0 || index >= int(layout.cells.size())) return;
    const auto& cell = layout.cells[std::size_t(index)];
    const auto source = cell.item->source;
    state.focused = index;
    InvalidateRect(window, nullptr, FALSE);
    if (cell.kind == Kind::flag) {
        SendMessageW(source, BM_SETCHECK, checked(source) ? BST_UNCHECKED : BST_CHECKED, 0);
        notify(source, BN_CLICKED);
    } else if (cell.kind == Kind::choice) {
        const auto menu = CreatePopupMenu();
        const int count = int(SendMessageW(source, CB_GETCOUNT, 0, 0)), chosen = int(SendMessageW(source, CB_GETCURSEL, 0, 0));
        for (int k = 0; k < count; ++k) {
            std::wstring text(std::size_t(SendMessageW(source, CB_GETLBTEXTLEN, WPARAM(k), 0)) + 1, L'\0');
            SendMessageW(source, CB_GETLBTEXT, WPARAM(k), reinterpret_cast<LPARAM>(text.data()));
            AppendMenuW(menu, MF_STRING | (k == chosen ? MF_CHECKED : 0), UINT_PTR(k + 1), text.c_str());
        }
        POINT at{cell.value.left, cell.value.bottom};
        ClientToScreen(window, &at);
        const int picked = int(TrackPopupMenu(menu, TPM_RETURNCMD | TPM_LEFTALIGN | TPM_TOPALIGN, at.x, at.y, 0, window, nullptr)) - 1;
        DestroyMenu(menu);
        if (picked < 0 || picked == chosen) return;
        SendMessageW(source, CB_SETCURSEL, WPARAM(picked), 0);
        notify(source, CBN_SELCHANGE);
    } else if (cell.kind == Kind::text) {
        RECT area{};
        GetClientRect(window, &area);
        const int width = std::max<int>(scalePixels(window, 76), cell.value.right - cell.value.left + scalePixels(window, 18));
        const int left = std::max(0, std::min<int>(cell.value.left - scalePixels(window, 4), area.right - width));
        const auto dc = GetDC(window);
        const auto writing = writingOf(window, dc, state.fonts->body);
        const auto old = SelectObject(dc, state.fonts->body);
        TEXTMETRICW metric{};
        GetTextMetricsW(dc, &metric);
        SelectObject(dc, old);
        ReleaseDC(window, dc);
        state.editing = source;   // its text on the line it is written on (a border and a pixel above it)
        state.editor = CreateWindowExW(0, L"EDIT", windowText(source).c_str(), WS_CHILD | WS_VISIBLE | WS_BORDER | ES_AUTOHSCROLL,
            left, cell.value.top + writing.baseline - metric.tmAscent - 2, width, metric.tmHeight + 4, window, nullptr, GetModuleHandleW(nullptr), nullptr);
        SendMessageW(state.editor, WM_SETFONT, reinterpret_cast<WPARAM>(state.fonts->body), TRUE);
        SetWindowTheme(state.editor, L"Explorer", nullptr);
        SetWindowSubclass(state.editor, editorProcedure, 1, reinterpret_cast<DWORD_PTR>(window));
        SetFocus(state.editor);
        SendMessageW(state.editor, EM_SETSEL, 0, -1);
    }
}

// The hidden control changed, through the strip or by loading a job.
LRESULT CALLBACK sourceProcedure(HWND source, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR id, DWORD_PTR reference) {
    if (message == WM_NCDESTROY) RemoveWindowSubclass(source, sourceProcedure, id);
    const auto result = DefSubclassProc(source, message, wparam, lparam);
    if (message == WM_SETTEXT || message == CB_SETCURSEL || message == CB_SELECTSTRING || message == CB_RESETCONTENT || message == BM_SETCHECK)
        InvalidateRect(reinterpret_cast<HWND>(reference), nullptr, FALSE);
    return result;
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = stateOf(window);
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    const auto under = [&](LPARAM at) {
        const POINT point{GET_X_LPARAM(at), GET_Y_LPARAM(at)};
        const auto layout = current(window, *state);
        for (int k = 0; k < int(layout.cells.size()); ++k)
            if (layout.cells[std::size_t(k)].kind != Kind::fixed && PtInRect(&layout.cells[std::size_t(k)].area, point)) return k;
        return kNone;
    };
    switch (message) {
    case WM_LBUTTONDOWN: closeEditor(window, *state, true); return 0;
    case WM_LBUTTONUP: if (const int k = under(lparam); k != kNone) open(window, *state, k); return 0;
    case WM_MOUSEMOVE:
        if (const int k = under(lparam); k != state->hot) {
            state->hot = k;
            TRACKMOUSEEVENT track{sizeof(track), TME_LEAVE, window, 0};
            TrackMouseEvent(&track);
            InvalidateRect(window, nullptr, FALSE);
        }
        SetCursor(LoadCursorW(nullptr, state->hot == kNone ? IDC_ARROW : IDC_HAND));
        return 0;
    case WM_MOUSELEAVE: state->hot = kNone; InvalidateRect(window, nullptr, FALSE); return 0;
    case WM_SETCURSOR: if (reinterpret_cast<HWND>(wparam) == window) return TRUE; break;
    case WM_GETDLGCODE: return DLGC_WANTARROWS;
    case WM_SETFOCUS: case WM_KILLFOCUS: case WM_ENABLE: InvalidateRect(window, nullptr, FALSE); return 0;
    case WM_KEYDOWN: {
        const int count = int(current(window, *state).cells.size());
        if (wparam == VK_LEFT || wparam == VK_UP) state->focused = std::max(0, state->focused - 1);
        else if (wparam == VK_RIGHT || wparam == VK_DOWN) state->focused = std::max(0, std::min(count - 1, state->focused + 1));
        else if (wparam == VK_RETURN || wparam == VK_SPACE || wparam == VK_F2) open(window, *state, state->focused);
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    }
    case kLeft:
        if (state->editor && reinterpret_cast<HWND>(wparam) == state->editor && GetFocus() != state->editor) closeEditor(window, *state, true);
        return 0;
    case WM_SIZE: closeEditor(window, *state, true); InvalidateRect(window, nullptr, FALSE); return 0;
    case WM_PAINT: {
        PAINTSTRUCT out{};
        const auto target = BeginPaint(window, &out);
        RECT area{};
        GetClientRect(window, &area);
        const auto frame = state->buffer.target(target, area.right, area.bottom);
        paint(window, *state, frame);
        if (frame != target) state->buffer.present(target, out.rcPaint);
        EndPaint(window, &out);
        return 0;
    }
    case WM_PRINTCLIENT: paint(window, *state, reinterpret_cast<HDC>(wparam)); return 0;
    case WM_ERASEBKGND: return 1;
    case WM_NCDESTROY: SetWindowLongPtrW(window, GWLP_USERDATA, 0); delete state; return 0;
    default: break;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
}  // namespace

HWND makeInlineSettings(HWND parent, const dsl::theme::Fonts& fonts) {
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return nullptr;
    const auto window = CreateWindowExW(0, kClassName, L"Settings", WS_CHILD | WS_VISIBLE | WS_CLIPCHILDREN | WS_TABSTOP, 0, 0, 0, 0, parent, nullptr, type.hInstance, nullptr);
    if (!window) return nullptr;
    auto* state = new State;
    state->fonts = &fonts;
    SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    return window;
}

void setInlineSettings(HWND strip, std::vector<InlineSettingGroup> groups) {
    auto* state = stateOf(strip);
    if (!state) return;
    closeEditor(strip, *state, true);
    state->groups = std::move(groups);
    state->focused = 0;
    state->hot = kNone;
    for (const auto& group : state->groups) for (const auto& item : group.items) for (const auto source : {item.source, item.when})
        if (source) SetWindowSubclass(source, sourceProcedure, 7, reinterpret_cast<DWORD_PTR>(strip));
    InvalidateRect(strip, nullptr, FALSE);
}

void setTitlesBeside(HWND strip) { if (auto* state = stateOf(strip)) state->beside = true; }

int inlineSettingsHeight(HWND strip, int width) {
    const auto* state = stateOf(strip);
    if (!state) return 0;
    const auto dc = GetDC(strip);
    const int height = geometry(strip, dc, *state, std::max(1, width)).height;
    ReleaseDC(strip, dc);
    return height;
}

RECT inlineSettingArea(HWND strip, HWND source) {
    if (const auto* state = stateOf(strip)) for (const auto& cell : current(strip, *state).cells) if (cell.item->source == source) return cell.value;
    return {};
}

}  // namespace dsl::compute
