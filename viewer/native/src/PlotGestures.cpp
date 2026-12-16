#include "dynsyslab_viewer/PlotGestures.hpp"

#include "dynsyslab_viewer/Theme.hpp"

#include <algorithm>
#include <utility>

namespace dsl::gesture {
namespace {
// A pointer drawn here: a white outline below dark strokes, 32 pixels at the system's normal scale.
template <class Draw>
HCURSOR drawn(Draw draw) {
    const int side = std::max(32, GetSystemMetrics(SM_CXCURSOR));
    Gdiplus::Bitmap bitmap(side, side, PixelFormat32bppARGB);
    {
        Gdiplus::Graphics g(&bitmap);
        g.Clear(Gdiplus::Color(0, 0, 0, 0));
        g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
        g.ScaleTransform(float(side) / 32, float(side) / 32);
        Gdiplus::Pen halo(Gdiplus::Color(255, 255, 255, 255), 4.6f), line(Gdiplus::Color(255, 20, 28, 38), 2.0f);
        for (auto* pen : {&halo, &line}) { pen->SetLineJoin(Gdiplus::LineJoinRound); pen->SetStartCap(Gdiplus::LineCapRound); pen->SetEndCap(Gdiplus::LineCapRound); }
        draw(g, halo);
        draw(g, line);
    }
    HICON icon{};
    if (bitmap.GetHICON(&icon) != Gdiplus::Ok || !icon) return nullptr;
    ICONINFO info{};
    HCURSOR out{};
    if (GetIconInfo(icon, &info)) {
        info.fIcon = FALSE;
        info.xHotspot = info.yHotspot = DWORD(side / 2);
        out = CreateIconIndirect(&info);
        DeleteObject(info.hbmColor);
        DeleteObject(info.hbmMask);
    }
    DestroyIcon(icon);
    return out;
}

HCURSOR turnPointer() {
    static const HCURSOR cursor = drawn([](Gdiplus::Graphics& g, Gdiplus::Pen& pen) {
        g.DrawArc(&pen, 7.f, 7.f, 18.f, 18.f, -50.f, 290.f);
        const Gdiplus::PointF head[]{{15.2f, 6.6f}, {22.2f, 9.2f}, {20.2f, 16.f}};   // at the arc's start
        g.DrawLines(&pen, head, 3);
    });
    return cursor ? cursor : LoadCursorW(nullptr, IDC_SIZEALL);
}

HCURSOR depthPointer() {
    static const HCURSOR cursor = drawn([](Gdiplus::Graphics& g, Gdiplus::Pen& pen) {
        g.DrawLine(&pen, 11.f, 5.f, 11.f, 27.f);
        const Gdiplus::PointF up[]{{7.f, 9.5f}, {11.f, 5.f}, {15.f, 9.5f}}, down[]{{7.f, 22.5f}, {11.f, 27.f}, {15.f, 22.5f}};
        g.DrawLines(&pen, up, 3);
        g.DrawLines(&pen, down, 3);
        const Gdiplus::PointF z[]{{19.f, 12.f}, {26.f, 12.f}, {19.f, 20.f}, {26.f, 20.f}};
        g.DrawLines(&pen, z, 4);
    });
    return cursor ? cursor : LoadCursorW(nullptr, IDC_SIZENS);
}

bool inside(HWND window) {
    POINT at{};
    GetCursorPos(&at);
    return WindowFromPoint(at) == window;
}
}  // namespace

unsigned modifiers(WPARAM keys) {
    const auto held = [](int key) { return GetKeyState(key) < 0; };
    return ((keys & MK_CONTROL) || held(VK_CONTROL) ? kControl : 0u) | (held(VK_MENU) ? kAlt : 0u)
        | ((keys & MK_SHIFT) || held(VK_SHIFT) ? kShift : 0u);
}

Axis wheelAxis(unsigned keys, bool threeD) {
    const bool control = keys & kControl, alt = keys & kAlt;
    if (control && alt) return threeD ? Axis::z : Axis::all;
    return control ? Axis::x : alt ? Axis::y : Axis::all;
}

AxisFactors axisFactors(Axis axis, double f) {
    switch (axis) {
    case Axis::x: return {f, 1, 1};
    case Axis::y: return {1, f, 1};
    case Axis::z: return {1, 1, f};
    default: return {f, f, f};
    }
}

Action objectWheel(unsigned keys) {
    if (!(keys & kShift)) return Action::none;
    const bool control = keys & kControl, alt = keys & kAlt;
    return control && alt ? Action::turn : control ? Action::width : alt ? Action::height : Action::size;
}

Action objectDrag(unsigned keys) {
    const bool control = keys & kControl, alt = keys & kAlt;
    return control && alt ? Action::turn : control ? Action::width : alt ? Action::height : keys & kShift ? Action::size : Action::move;
}

Pointer pointerFor(Action action) {
    switch (action) {
    case Action::move: return Pointer::move;
    case Action::size: return Pointer::size;
    case Action::width: return Pointer::width;
    case Action::height: return Pointer::height;
    case Action::turn: return Pointer::turn;
    default: return Pointer::arrow;
    }
}

Pointer pointerFor(Axis axis) {
    return axis == Axis::x ? Pointer::width : axis == Axis::y ? Pointer::height : axis == Axis::z ? Pointer::depth : Pointer::arrow;
}

void show(Pointer pointer) {
    const auto system = [](LPCWSTR name) { SetCursor(LoadCursorW(nullptr, name)); };
    switch (pointer) {
    case Pointer::arrow: system(IDC_ARROW); break;
    case Pointer::hand: system(IDC_HAND); break;
    case Pointer::add:
    case Pointer::box: system(IDC_CROSS); break;
    case Pointer::move: system(IDC_SIZEALL); break;
    case Pointer::size: system(IDC_SIZENWSE); break;
    case Pointer::width: system(IDC_SIZEWE); break;
    case Pointer::height: system(IDC_SIZENS); break;
    case Pointer::depth: SetCursor(depthPointer()); break;
    case Pointer::turn: SetCursor(turnPointer()); break;
    }
}

void KeyWatch::watch(HWND window, UINT_PTR timer) {
    last_ = modifiers();
    SetTimer(window, timer, 80, nullptr);
}

bool KeyWatch::changed(HWND window, UINT_PTR timer) {
    if (GetCapture() != window && !inside(window)) { KillTimer(window, timer); return false; }
    // Asynchronous state: the keyboard's messages may go to another window, whose focus this one does not take.
    const auto held = [](int key) { return (GetAsyncKeyState(key) & 0x8000) != 0; };
    const unsigned now = (held(VK_CONTROL) ? kControl : 0u) | (held(VK_MENU) ? kAlt : 0u) | (held(VK_SHIFT) ? kShift : 0u);
    return std::exchange(last_, now) != now;
}

bool altAlone(UINT message, WPARAM wparam, LPARAM lparam) {
    return message == WM_SYSCOMMAND && (wparam & 0xFFF0) == SC_KEYMENU && lparam == 0;
}

}  // namespace dsl::gesture
