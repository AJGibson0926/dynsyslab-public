#pragma once
#include <windows.h>
namespace dsl {

// While one lives, a window and everything in it keeps the picture it has; at the end it is drawn once. For a change of
// page, which moves, shows and hides many controls one after the other. Holds may be nested.
class RedrawHold {
public:
    explicit RedrawHold(HWND window) : window_(window), holds_(depth()++ == 0 && IsWindowVisible(window)) {
        if (holds_) SendMessageW(window_, WM_SETREDRAW, FALSE, 0);
    }
    ~RedrawHold() {
        --depth();
        if (!holds_ || !IsWindow(window_)) return;
        SendMessageW(window_, WM_SETREDRAW, TRUE, 0);
        RedrawWindow(window_, nullptr, nullptr, RDW_INVALIDATE | RDW_ALLCHILDREN | RDW_UPDATENOW);
    }
    RedrawHold(const RedrawHold&) = delete;
    RedrawHold& operator=(const RedrawHold&) = delete;

private:
    static int& depth() { static int value = 0; return value; }   // the windows of one thread
    HWND window_;
    bool holds_;
};

}  // namespace dsl
