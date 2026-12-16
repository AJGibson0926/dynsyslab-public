// A strip of inline settings (InlineSettings.hpp) over hidden controls: what it shows, and that a value typed in it reaches
// the control and its parent.
#include "dynsyslab_compute/InlineSettings.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"

#include <iostream>
#include <stdexcept>
#include <string>

namespace c = dsl::compute;
namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
int changed = 0, clicked = 0;
LRESULT CALLBACK parentProcedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_COMMAND && LOWORD(wparam) == 11 && HIWORD(wparam) == EN_CHANGE) ++changed;
    if (message == WM_COMMAND && LOWORD(wparam) == 12 && HIWORD(wparam) == BN_CLICKED) ++clicked;
    return DefWindowProcW(window, message, wparam, lparam);
}
void click(HWND strip, const RECT& at) {
    const auto point = MAKELPARAM((at.left + at.right) / 2, (at.top + at.bottom) / 2);
    SendMessageW(strip, WM_LBUTTONDOWN, 0, point);
    SendMessageW(strip, WM_LBUTTONUP, 0, point);
}
}  // namespace

int main() {
    try {
        const auto parent = CreateWindowExW(0, L"STATIC", L"", WS_POPUP, 0, 0, 900, 300, nullptr, nullptr, GetModuleHandleW(nullptr), nullptr);
        SetWindowLongPtrW(parent, GWLP_WNDPROC, reinterpret_cast<LONG_PTR>(parentProcedure));
        dsl::theme::Fonts fonts;
        const auto edit = CreateWindowExW(0, L"EDIT", L"1", WS_CHILD, 0, 0, 10, 10, parent, reinterpret_cast<HMENU>(INT_PTR(11)), GetModuleHandleW(nullptr), nullptr);
        const auto check = CreateWindowExW(0, L"BUTTON", L"", WS_CHILD | BS_AUTOCHECKBOX, 0, 0, 10, 10, parent, reinterpret_cast<HMENU>(INT_PTR(12)), GetModuleHandleW(nullptr), nullptr);
        const auto inner = CreateWindowExW(0, L"EDIT", L"5", WS_CHILD, 0, 0, 10, 10, parent, reinterpret_cast<HMENU>(INT_PTR(13)), GetModuleHandleW(nullptr), nullptr);
        const auto strip = c::makeInlineSettings(parent, fonts);
        require(strip != nullptr, "a strip");
        MoveWindow(strip, 0, 0, 800, 200, FALSE);
        c::InlineSetting value, flag, within;
        value.label = L"Step"; value.source = edit;
        flag.label = L"Twist"; flag.source = check;
        within.label = L"Gain"; within.source = inner; within.when = check;
        c::setInlineSettings(strip, {{L"Law", {value, flag, within}}});
        require(IsRectEmpty(&static_cast<const RECT&>(c::inlineSettingArea(strip, inner))), "a setting of a switched-off part is not shown");
        click(strip, c::inlineSettingArea(strip, edit));
        const auto editor = GetWindow(strip, GW_CHILD);
        require(editor != nullptr, "a click opens a text box");
        SetWindowTextW(editor, L"0.25");
        SendMessageW(editor, WM_KEYDOWN, VK_RETURN, 0);
        require(c::windowText(edit) == L"0.25" && changed > 0 && !GetWindow(strip, GW_CHILD), "Enter takes the value and says so");
        click(strip, c::inlineSettingArea(strip, check));
        require(c::checked(check) && clicked == 1, "a click turns a flag over");
        const auto shown = c::inlineSettingArea(strip, inner);
        require(shown.right > shown.left, "its settings appear");
        require(c::inlineSettingsHeight(strip, 60) > c::inlineSettingsHeight(strip, 800), "the strip wraps when it is narrow");
        DestroyWindow(parent);
        std::cout << "inline settings tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "inline settings tests failed: " << error.what() << "\n";
        return 1;
    }
}
