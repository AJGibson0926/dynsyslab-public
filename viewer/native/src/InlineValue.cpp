// A value that reads as text and turns into a text box when clicked (InlineValue.hpp), and a label set as mathematics.
#include "dynsyslab_viewer/InlineValue.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <commctrl.h>
#include <cwchar>
#include <cwctype>
#include <string>
#include <utility>
#include <uxtheme.h>

namespace dsl {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabInlineValue";
constexpr wchar_t kMathLabelClassName[] = L"DynSysLabMathLabel";

struct State {
    std::wstring value;
    HFONT font = nullptr;
    HWND editor = nullptr;
    int id = 0;
    InlineValueFormat format;
    bool math() const { return bool(format.tex); }
};

struct MathLabelState {
    std::wstring latex;
    HFONT body = nullptr;
};

void closeEditor(State& state) {
    HWND editor = state.editor; state.editor = nullptr;
    if (editor) DestroyWindow(editor);
}

void notifyChange(HWND window, const State& state) {
    HWND parent = GetParent(window);
    if (parent && state.id)
        SendMessageW(parent, WM_COMMAND, MAKEWPARAM(state.id, EN_CHANGE),
                     reinterpret_cast<LPARAM>(window));
}

void commit(HWND window, State& state) {
    if (!state.editor) return;
    const int length = GetWindowTextLengthW(state.editor);
    std::wstring value(static_cast<std::size_t>(length + 1), L'\0');
    GetWindowTextW(state.editor, value.data(), length + 1);
    value.resize(static_cast<std::size_t>(length));
    const auto first = value.find_first_not_of(L" \t\r\n");
    const auto last = value.find_last_not_of(L" \t\r\n");
    if (first == std::wstring::npos) value.clear();
    else value = value.substr(first, last - first + 1);
    if (state.format.accept && !state.format.accept(value)) {
        MessageBeep(MB_ICONWARNING); SetFocus(state.editor);
        SendMessageW(state.editor, EM_SETSEL, 0, -1); return;
    }
    const bool changed = value != state.value;
    state.value = std::move(value); closeEditor(state);
    InvalidateRect(window, nullptr, FALSE);
    if (changed) notifyChange(window, state);
}

LRESULT CALLBACK editorProcedure(HWND editor, UINT message, WPARAM wparam,
                                 LPARAM lparam, UINT_PTR, DWORD_PTR reference) {
    HWND valueControl = reinterpret_cast<HWND>(reference);
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(valueControl, GWLP_USERDATA));
    if (state && message == WM_KEYDOWN && wparam == VK_RETURN) {
        commit(valueControl, *state); return 0;
    }
    if (state && message == WM_KEYDOWN && wparam == VK_ESCAPE) {
        closeEditor(*state); SetFocus(valueControl);
        InvalidateRect(valueControl, nullptr, FALSE); return 0;
    }
    if (state && message == WM_KILLFOCUS
        && reinterpret_cast<HWND>(wparam) != valueControl)
        PostMessageW(valueControl, WM_APP + 72, 0, 0);
    return DefSubclassProc(editor, message, wparam, lparam);
}

void beginEdit(HWND window, State& state) {
    if (state.editor) return;
    RECT area{}; GetClientRect(window, &area);
    state.editor = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", state.value.c_str(),
        WS_CHILD | WS_VISIBLE | ES_AUTOHSCROLL
            | (state.math() ? ES_RIGHT : 0), 0, 0, area.right, area.bottom,
        window, nullptr, GetModuleHandleW(nullptr), nullptr);
    SendMessageW(state.editor, WM_SETFONT, reinterpret_cast<WPARAM>(state.font), TRUE);
    SetWindowTheme(state.editor, L"Explorer", nullptr);
    SetWindowSubclass(state.editor, editorProcedure, 1,
                      reinterpret_cast<DWORD_PTR>(window));
    SetFocus(state.editor); SendMessageW(state.editor, EM_SETSEL, 0, -1);
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        state = static_cast<State*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    }
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    if (message == WM_SETTEXT) {
        state->value = lparam ? reinterpret_cast<const wchar_t*>(lparam) : L"";
        if (state->editor) SetWindowTextW(state->editor, state->value.c_str());
        InvalidateRect(window, nullptr, FALSE); return TRUE;
    }
    if (message == WM_GETTEXTLENGTH) return static_cast<LRESULT>(state->value.size());
    if (message == WM_GETTEXT) {
        const std::size_t capacity = static_cast<std::size_t>(wparam);
        if (!capacity || !lparam) return 0;
        wchar_t* output = reinterpret_cast<wchar_t*>(lparam);
        const std::size_t copied = std::min(capacity - 1, state->value.size());
        std::wmemcpy(output, state->value.data(), copied); output[copied] = L'\0';
        return static_cast<LRESULT>(copied);
    }
    if (message == WM_LBUTTONUP || (message == WM_KEYDOWN && (wparam == VK_RETURN || wparam == VK_SPACE))) {
        beginEdit(window, *state); return 0;
    }
    if (message == WM_SETFOCUS) { InvalidateRect(window, nullptr, FALSE); return 0; }
    if (message == WM_KILLFOCUS) { InvalidateRect(window, nullptr, FALSE); return 0; }
    if (message == WM_APP + 72) {
        if (state->editor && GetFocus() != state->editor) commit(window, *state);
        return 0;
    }
    if (message == WM_SIZE && state->editor) {
        MoveWindow(state->editor, 0, 0, LOWORD(lparam), HIWORD(lparam), TRUE); return 0;
    }
    if (message == WM_SETCURSOR) { SetCursor(LoadCursorW(nullptr, IDC_IBEAM)); return TRUE; }
    if (message == WM_PAINT || message == WM_PRINTCLIENT) {
        PAINTSTRUCT paint{}; const bool painting = message == WM_PAINT;
        HDC dc = painting ? BeginPaint(window, &paint) : reinterpret_cast<HDC>(wparam);
        RECT area{}; GetClientRect(window, &area);
        HBRUSH background = CreateSolidBrush(state->math()
            ? dsl::theme::background : dsl::theme::panelRaised);
        FillRect(dc, &area, background); DeleteObject(background);
        if (!state->math()) {
            HBRUSH border = CreateSolidBrush(GetFocus() == window
                ? dsl::theme::accent : dsl::theme::border);
            FrameRect(dc, &area, border); DeleteObject(border);
        }
        SetBkMode(dc, TRANSPARENT); SetTextColor(dc, dsl::theme::text);
        SelectObject(dc, state->font);
        RECT text{area.left + (state->math() ? 2 : 8), area.top,
                  area.right - (state->math() ? 2 : 7), area.bottom};
        if (const auto tex = state->math() ? state->format.tex(state->value) : std::wstring{}; !tex.empty())
            dsl::drawMathText(dc, tex, text, state->font, dsl::theme::text, Gdiplus::StringAlignmentFar);
        else DrawTextW(dc, state->value.empty() ? L"—" : state->value.c_str(), -1, &text,
                  (state->math() ? DT_RIGHT : DT_LEFT) | DT_SINGLELINE
                  | DT_VCENTER | DT_END_ELLIPSIS | DT_NOPREFIX);
        if (painting) EndPaint(window, &paint);
        return 0;
    }
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_NCDESTROY) {
        closeEditor(*state); delete state; SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

bool registerInlineValueClass() {
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr); type.hCursor = LoadCursorW(nullptr, IDC_IBEAM);
    type.hbrBackground = CreateSolidBrush(dsl::theme::panelRaised); type.lpszClassName = kClassName;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

LRESULT CALLBACK mathLabelProcedure(HWND window, UINT message, WPARAM wparam,
                                    LPARAM lparam) {
    auto* state = reinterpret_cast<MathLabelState*>(
        GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        state = static_cast<MathLabelState*>(
            reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    }
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    if (message == WM_SETTEXT) {
        state->latex = lparam ? reinterpret_cast<const wchar_t*>(lparam) : L"";
        InvalidateRect(window, nullptr, FALSE); return TRUE;
    }
    if (message == WM_GETTEXTLENGTH)
        return static_cast<LRESULT>(state->latex.size());
    if (message == WM_GETTEXT) {
        const std::size_t capacity = static_cast<std::size_t>(wparam);
        if (!capacity || !lparam) return 0;
        wchar_t* output = reinterpret_cast<wchar_t*>(lparam);
        const std::size_t copied = std::min(capacity - 1, state->latex.size());
        std::wmemcpy(output, state->latex.data(), copied); output[copied] = L'\0';
        return static_cast<LRESULT>(copied);
    }
    if (message == WM_PAINT || message == WM_PRINTCLIENT) {
        PAINTSTRUCT paint{}; const bool painting = message == WM_PAINT;
        HDC dc = painting ? BeginPaint(window, &paint) : reinterpret_cast<HDC>(wparam);
        RECT area{}; GetClientRect(window, &area);
        HBRUSH background = CreateSolidBrush(dsl::theme::background);
        FillRect(dc, &area, background); DeleteObject(background);
        dsl::drawMathText(dc, state->latex, area, state->body, dsl::theme::accent, Gdiplus::StringAlignmentCenter);
        if (painting) EndPaint(window, &paint);
        return 0;
    }
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_NCDESTROY) {
        delete state; SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

bool registerMathLabelClass() {
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = mathLabelProcedure;
    type.hInstance = GetModuleHandleW(nullptr); type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.hbrBackground = CreateSolidBrush(dsl::theme::background);
    type.lpszClassName = kMathLabelClassName;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

}  // namespace

HWND createInlineValue(HWND parent, int id, const wchar_t* text, HFONT font, InlineValueFormat format) {
    if (!registerInlineValueClass()) return nullptr;
    auto* state = new State; state->value = text ? text : L"";
    state->font = font; state->id = id; state->format = std::move(format);
    HWND result = CreateWindowExW(0, kClassName, L"", WS_CHILD | WS_VISIBLE | WS_TABSTOP,
        0, 0, 0, 0, parent, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)),
        GetModuleHandleW(nullptr), state);
    if (!result) delete state;
    return result;
}

HWND createMathLabel(HWND parent, const wchar_t* latex, HFONT body) {
    if (!registerMathLabelClass()) return nullptr;
    auto* state = new MathLabelState; state->latex = latex ? latex : L"";
    state->body = body;
    HWND result = CreateWindowExW(0, kMathLabelClassName, L"",
        WS_CHILD | WS_VISIBLE, 0, 0, 0, 0, parent, nullptr,
        GetModuleHandleW(nullptr), state);
    if (!result) delete state;
    return result;
}

}  // namespace dsl
