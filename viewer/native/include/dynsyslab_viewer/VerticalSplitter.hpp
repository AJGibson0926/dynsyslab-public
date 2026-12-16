#pragma once

#include <windows.h>

namespace dsl {

// wparam: control id, lparam: the cursor's x in the parent. Sent at most every 33 ms while dragging
// (the last position is never dropped) and once on release.
inline constexpr UINT kVerticalSplitterMovedMessage = WM_APP + 0x4d;
// wparam: control id, lparam: 1 when a drag begins, 0 when it ends (released or capture lost).
inline constexpr UINT kVerticalSplitterDragMessage = WM_APP + 0x4e;
// wparam: control id. A click (no drag) on the pull-tab in the splitter's middle: collapse or restore.
inline constexpr UINT kVerticalSplitterToggleMessage = WM_APP + 0x4f;

class VerticalSplitter {
public:
    enum class Pane { left, right };   // the pane the pull-tab shelves
    bool create(HWND parent, int controlId, Pane pane = Pane::left);
    void move(int x, int y, int width, int height);
    void show(bool visible);
    // Draws the pull-tab's chevron pointing out (collapsed) or in.
    void setCollapsed(bool collapsed);
    HWND handle() const { return window_; }
    // The pointer over a point of the splitter: a hand on the pull-tab, the resize arrows elsewhere.
    const wchar_t* cursorAt(POINT client) const;

private:
    HWND window_ = nullptr;
    bool dragging_ = false;
    bool hovered_ = false, overTab_ = false;
    Pane pane_ = Pane::left;
    bool pending_ = false;            // a position not reported yet (throttled)
    bool moved_ = false, onTab_ = false, collapsed_ = false;
    POINT down_{};
    ULONGLONG lastReport_ = 0;

    void reportPosition();
    void paint(HDC target) const;
    void endDrag();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static bool registerClass(HINSTANCE instance);
    static LRESULT CALLBACK procedure(
        HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
