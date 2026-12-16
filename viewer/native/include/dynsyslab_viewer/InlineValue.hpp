#pragma once
#include <windows.h>
#include <functional>
#include <string>
namespace dsl {
// How an inline value reads its input and shows itself.
struct InlineValueFormat {
    std::function<bool(std::wstring&)> accept;                     // checks what was typed and may rewrite it; false keeps the box open
    std::function<std::wstring(const std::wstring&)> tex;          // the value as drawn mathematics; none: plain bordered text
};
// A value that becomes a text box when clicked and text again on Enter or when the focus leaves (Escape discards).
// A change is reported to the parent as WM_COMMAND with `id` and EN_CHANGE; the window text is the value.
HWND createInlineValue(HWND parent, int id, const wchar_t* text, HFONT font, InlineValueFormat format = {});
// A label drawn as mathematics; its window text is the TeX.
HWND createMathLabel(HWND parent, const wchar_t* latex, HFONT body);
}
