#pragma once
// Settings shown as compact text, "rtol = 10^{-8}", each as wide as its value, flowing over the width like the parameter
// book. A click on one turns its value into a text box, opens its list of choices, or switches it on and off.
//
// The values stay in ordinary hidden controls (an inline value or edit, a combo box, a check box): the strip reads them,
// writes them, and sends their parent the usual EN_CHANGE, CBN_SELCHANGE or BN_CLICKED, so the code that loads and saves a
// form does not change.
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <string>
#include <vector>

namespace dsl::compute {

struct InlineSetting {
    std::wstring label;        // words, or LaTeX when `math`
    bool math = false;
    HWND source = nullptr;     // the control that holds the value; none: `value` is shown (LaTeX when `math`) and cannot be changed
    std::wstring value;
    std::wstring blank;        // what an empty value means ("automatic"); also a zero, when `zeroIsBlank`
    bool zeroIsBlank = false;
    HWND when = nullptr;       // shown only while this check box is on
};
struct InlineSettingGroup {
    std::wstring title;        // empty: no heading
    std::vector<InlineSetting> items;
};

HWND makeInlineSettings(HWND parent, const dsl::theme::Fonts& fonts);
void setInlineSettings(HWND strip, std::vector<InlineSettingGroup> groups);
int inlineSettingsHeight(HWND strip, int width);
// Each group's title stands at the left of its settings, in a column of its own, instead of on a line above them.
void setTitlesBeside(HWND strip);
// Where the value of `source` is drawn, in the strip's coordinates (empty: not shown).
RECT inlineSettingArea(HWND strip, HWND source);

}  // namespace dsl::compute
