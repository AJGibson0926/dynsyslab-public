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
    bool create(HWND parent, int controlId);
    void move(int x, int y, int width, int height);
    void show(bool visible);
    // Draws the pull-tab's chevron pointing out (collapsed) or in.
    void setCollapsed(bool collapsed);
    HWND handle() const { return window_; }

private:
    HWND window_ = nullptr;
    bool dragging_ = false;
    bool hovered_ = false;
    bool pending_ = false;            // a position not reported yet (throttled)
    bool moved_ = false, onTab_ = false, collapsed_ = false;
    POINT down_{};
    ULONGLONG lastReport_ = 0;

    void reportPosition();
    void endDrag();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static bool registerClass(HINSTANCE instance);
    static LRESULT CALLBACK procedure(
        HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl
