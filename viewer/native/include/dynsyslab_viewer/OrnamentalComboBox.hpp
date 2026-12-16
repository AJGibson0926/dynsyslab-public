#pragma once

#include <windows.h>

#include <string>

namespace dsl {

// A choice as a value in a line of text: the words, a small arrow after them and a thin line below. The look of every
// dropdown, and of the buttons that open a list.
struct InlineChoiceState { bool enabled = true, hot = false, focused = false, options = true; };
void drawInlineChoice(HDC dc, const RECT& area, const std::wstring& text, HFONT font, InlineChoiceState state, unsigned dpi);

// Draws a closed dropdown that way while retaining the
// native ComboBox window, popup, keyboard navigation, focus, and accessibility.
void styleOrnamentalComboBox(HWND comboBox);

}  // namespace dsl
