#pragma once
#include <windows.h>
namespace dsl {
// Rows of tabs alternate with their nesting: along the top, then down the left side, then along the top again. A tab
// taller than it is wide is of the second kind: it stands left of its page and its name reads upwards.
constexpr int kSideTabWidth = 28;   // logical pixels
void drawFolderTab(const DRAWITEMSTRUCT& item, bool active, HFONT font);
}
