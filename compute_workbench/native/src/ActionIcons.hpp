#pragma once
#include <windows.h>
namespace dsl::compute {

enum class ActionIcon { check, run, stop };   // a light bulb with a question mark, a screen with a curve, a square
void drawActionIcon(HDC dc, const RECT& area, ActionIcon icon, COLORREF color);

}  // namespace dsl::compute
