#include "dynsyslab_compute/WaveformPreview.hpp"

#include "dynsyslab_viewer/Json.hpp"

#include <dynsyslab/core/Text.hpp>
#include <dynsyslab/workflow/Waveform.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace dsl::compute {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabWaveformPreview";

struct State {
    HFONT body = nullptr;
    HFONT caption = nullptr;
    double start{};
    double stop{10.0};
    std::vector<double> values;  // the solver's own samples of the waveform (workflow::sampleWaveform)
    bool physical{};             // frequencies in Hz: the time axis is physical seconds
    std::wstring error;
};

void line(HDC dc, int x1, int y1, int x2, int y2) {
    MoveToEx(dc, x1, y1, nullptr); LineTo(dc, x2, y2);
}

void paint(HWND window, State& state, HDC dc) {
    RECT area{}; GetClientRect(window, &area);
    HBRUSH background = CreateSolidBrush(dsl::theme::panel);
    FillRect(dc, &area, background); DeleteObject(background);
    HBRUSH border = CreateSolidBrush(dsl::theme::border);
    FrameRect(dc, &area, border); DeleteObject(border);
    SetBkMode(dc, TRANSPARENT);
    SelectObject(dc, state.caption); SetTextColor(dc, dsl::theme::muted);
    RECT title{9, 4, area.right - 7, 23};
    const wchar_t* heading = state.physical
        ? L"PLANNED INPUT  •  physical time" : L"PLANNED INPUT  •  model time";
    DrawTextW(dc, heading, -1, &title, DT_LEFT | DT_SINGLELINE | DT_VCENTER);
    if (!state.error.empty()) {
        SelectObject(dc, state.body); SetTextColor(dc, dsl::theme::warning);
        RECT message{10, 29, area.right - 10, area.bottom - 8};
        DrawTextW(dc, state.error.c_str(), -1, &message,
                  DT_LEFT | DT_WORDBREAK | DT_NOPREFIX);
        return;
    }
    RECT plot{42, 28, std::max(48L, area.right - 12),
              std::max(35L, area.bottom - 27)};
    if (plot.right <= plot.left || plot.bottom <= plot.top) return;
    const auto& values = state.values;
    const int count = static_cast<int>(values.size());
    if (count < 2) return;
    double low = std::numeric_limits<double>::infinity();
    double high = -std::numeric_limits<double>::infinity();
    for (const double value : values) { low = std::min(low, value); high = std::max(high, value); }
    double span = high - low;
    if (!(span > 0.0)) span = std::max(1.0, std::abs(high));
    low -= 0.08 * span; high += 0.08 * span;
    HPEN grid = CreatePen(PS_SOLID, 1, dsl::theme::border);
    HGDIOBJ previous = SelectObject(dc, grid);
    for (int tick = 0; tick <= 4; ++tick) {
        const int x = plot.left + (plot.right - plot.left) * tick / 4;
        const int y = plot.top + (plot.bottom - plot.top) * tick / 4;
        line(dc, x, plot.top, x, plot.bottom); line(dc, plot.left, y, plot.right, y);
    }
    SelectObject(dc, previous); DeleteObject(grid);
    HPEN curve = CreatePen(PS_SOLID, 2, dsl::theme::accent);
    previous = SelectObject(dc, curve);
    for (int index = 0; index < count; ++index) {
        const int x = plot.left + (plot.right - plot.left) * index / (count - 1);
        const int y = plot.bottom - static_cast<int>((values[index] - low)
            / (high - low) * static_cast<double>(plot.bottom - plot.top));
        if (!index) MoveToEx(dc, x, y, nullptr); else LineTo(dc, x, y);
    }
    SelectObject(dc, previous); DeleteObject(curve);
    SelectObject(dc, state.caption); SetTextColor(dc, dsl::theme::muted);
    RECT xLabel{plot.left, plot.bottom + 2, plot.right, area.bottom - 2};
    DrawTextW(dc, state.physical ? L"time (s)" : L"model time", -1, &xLabel,
              DT_CENTER | DT_SINGLELINE | DT_VCENTER);
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        state = static_cast<State*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    }
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    if (message == WM_PAINT) {
        PAINTSTRUCT paintState{}; HDC dc = BeginPaint(window, &paintState);
        paint(window, *state, dc); EndPaint(window, &paintState); return 0;
    }
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_NCDESTROY) {
        delete state; SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

bool registerClass() {
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr); type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.hbrBackground = CreateSolidBrush(dsl::theme::panel); type.lpszClassName = kClassName;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

}  // namespace

HWND makeWaveformPreview(HWND parent, const dsl::theme::Fonts& fonts) {
    if (!registerClass()) return nullptr;
    auto* state = new State; state->body = fonts.body; state->caption = fonts.caption;
    HWND result = CreateWindowExW(0, kClassName, L"", WS_CHILD | WS_VISIBLE,
        0, 0, 0, 0, parent, nullptr, GetModuleHandleW(nullptr), state);
    if (!result) delete state;
    return result;
}

void setWaveformPreview(HWND preview, const std::string& encoded,
                        double startTime, double stopTime) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(preview, GWLP_USERDATA));
    if (!state) return;
    state->error.clear(); state->start = startTime; state->stop = stopTime;
    if (!std::isfinite(startTime) || !std::isfinite(stopTime) || stopTime <= startTime) {
        state->start = 0.0; state->stop = 10.0;
    }
    state->values.clear();
    try {
        const auto settings = dsl::json::parse(encoded.empty() ? "{}" : encoded);
        state->physical = !settings.at("frequencies_hz").isNull() || !settings.at("frequency_hz").isNull();
        state->values = dynsyslab::workflow::sampleWaveform(settings, state->start, state->stop, 400);
    } catch (const std::exception& error) {
        state->error = dynsyslab::core::wide(error.what());
    }
    InvalidateRect(preview, nullptr, FALSE);
}

}  // namespace dsl::compute
