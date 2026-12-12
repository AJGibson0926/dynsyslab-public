#include "ResolventPayload.hpp"
#include "dynsyslab_viewer/Workbench.hpp"

#include <commctrl.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cwchar>
#include <cwctype>
#include <initializer_list>
#include <optional>
#include <stdexcept>

namespace dsl {
namespace {

enum Control {
    modeList = 410, allModes, radiusMin, radiusMax, realMin, realMax, imagMin, imagMax,
    heightCap, equalAxes, heightScale, colorMap, colorScale, colorMin, colorBar,
    cameraPreset, cameraAzimuth, cameraElevation, colorMax
};
constexpr std::array<const char*, 2> scales{"linear", "log"};
constexpr std::array<const char*, 3> maps{"jet", "viridis", "gray"};
constexpr std::array<const char*, 3> cameras{"oblique", "top", "custom"};

struct State {
    json::Value document;
    ResolventSettings settings;
    const theme::Fonts& fonts;
};

class Dialog {
public:
    Dialog(HWND handle, const theme::Fonts& fonts) : window(handle), fonts(fonts) {}

    HWND control(const wchar_t* cls, const wchar_t* label, int id, DWORD style,
                 int x, int y, int width, int height, DWORD ext = 0) const {
        RECT units{x, y, x + width, y + height};
        MapDialogRect(window, &units);
        const auto child = CreateWindowExW(ext, cls, label, WS_CHILD | WS_VISIBLE | style,
            units.left, units.top, units.right - units.left, units.bottom - units.top,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
        theme::styleControl(child, fonts.body);
        return child;
    }

    void label(const wchar_t* text, int x, int y, int width) const {
        control(L"STATIC", text, -1, SS_LEFT, x, y, width, 12);
    }
    void number(const wchar_t* text, int id, int x, int y, int width, double value) const {
        label(text, x, y, width);
        wchar_t buffer[64]{};
        swprintf_s(buffer, L"%.10g", value);
        control(L"EDIT", buffer, id, WS_TABSTOP | ES_AUTOHSCROLL, x, y + 13, width, 15, WS_EX_CLIENTEDGE);
    }
    void checkbox(const wchar_t* text, int id, int x, int y, int width, bool checked) const {
        control(L"BUTTON", text, id, WS_TABSTOP | BS_AUTOCHECKBOX, x, y, width, 14);
        CheckDlgButton(window, id, checked ? BST_CHECKED : BST_UNCHECKED);
    }
    void combo(const wchar_t* text, int id, int x, int y, int width,
               std::initializer_list<const wchar_t*> entries, int selected) const {
        label(text, x, y, width);
        const auto combo = control(L"COMBOBOX", L"", id, WS_TABSTOP | CBS_DROPDOWNLIST,
                                   x, y + 13, width, 80);
        for (const auto* entry : entries) SendMessageW(combo, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(entry));
        SendMessageW(combo, CB_SETCURSEL, static_cast<WPARAM>(selected), 0);
    }

private:
    HWND window;
    const theme::Fonts& fonts;
};

template <std::size_t N>
int choice(const std::array<const char*, N>& options, const std::string& value) {
    for (std::size_t i = 0; i < N; ++i) if (value == options[i]) return static_cast<int>(i);
    return 0;
}

template <std::size_t N>
std::string selectedOption(HWND dialog, Control control, const std::array<const char*, N>& options) {
    const auto index = SendDlgItemMessageW(dialog, control, CB_GETCURSEL, 0, 0);
    if (index < 0 || static_cast<std::size_t>(index) >= N) throw std::invalid_argument("Choose a display option");
    return options[static_cast<std::size_t>(index)];
}

double enteredNumber(HWND dialog, Control control) {
    wchar_t buffer[96]{};
    GetDlgItemTextW(dialog, control, buffer, static_cast<int>(std::size(buffer)));
    wchar_t* end = nullptr;
    const double value = std::wcstod(buffer, &end);
    if (end != buffer) {
        while (std::iswspace(*end)) ++end;
        if (!*end && std::isfinite(value)) return value;
    }
    SetFocus(GetDlgItem(dialog, control));
    throw std::invalid_argument("Enter a finite number in each range or scale field");
}

std::wstring modeText(const ResolventMode& mode) {
    // Keep the exact numeric coordinates readable in the native checkbox list.
    wchar_t value[96]{};
    swprintf_s(value, L"%.9g %+.9gi", mode.value.real(), mode.value.imag());
    return mode.label.empty() ? std::wstring(value) : wide(mode.label) + L"     " + value;
}

void showCustomAngles(HWND window) {
    const bool custom = SendDlgItemMessageW(window, cameraPreset, CB_GETCURSEL, 0, 0) == 2;
    EnableWindow(GetDlgItem(window, cameraAzimuth), custom);
    EnableWindow(GetDlgItem(window, cameraElevation), custom);
}

void buildDialog(HWND window, const State& state) {
    const auto& s = state.settings;
    const Dialog draw(window, state.fonts);
    draw.control(L"BUTTON", L"Eigenvalues", -1, BS_GROUPBOX, 8, 5, 204, 269);
    const auto list = draw.control(WC_LISTVIEWW, L"", modeList,
        WS_TABSTOP | LVS_REPORT | LVS_SINGLESEL | LVS_NOCOLUMNHEADER, 15, 18, 190, 225, WS_EX_CLIENTEDGE);
    ListView_SetExtendedListViewStyle(list, LVS_EX_CHECKBOXES | LVS_EX_FULLROWSELECT | LVS_EX_DOUBLEBUFFER);
    RECT area{};
    GetClientRect(list, &area);
    LVCOLUMNW column{}; column.mask = LVCF_WIDTH; column.cx = area.right - GetSystemMetrics(SM_CXVSCROLL);
    SendMessageW(list, LVM_INSERTCOLUMNW, 0, reinterpret_cast<LPARAM>(&column));
    for (std::size_t i = 0; i < s.modes.size(); ++i) {
        auto text = modeText(s.modes[i]);
        LVITEMW row{};
        row.mask = LVIF_TEXT; row.iItem = static_cast<int>(i); row.pszText = text.data();
        SendMessageW(list, LVM_INSERTITEMW, 0, reinterpret_cast<LPARAM>(&row));
        ListView_SetCheckState(list, static_cast<int>(i), std::binary_search(s.selected.begin(), s.selected.end(), i));
    }
    draw.control(L"BUTTON", L"Select &all", allModes, WS_TABSTOP, 15, 248, 59, 16);
    draw.label(L"Used in the resolvent norm", 83, 250, 121);

    draw.control(L"BUTTON", L"Axes", -1, BS_GROUPBOX, 218, 5, 217, 115);
    draw.number(L"Inner radius", radiusMin, 226, 18, 62, s.innerRadius);
    draw.number(L"Outer radius", radiusMax, 295, 18, 62, s.outerRadius);
    draw.number(L"Gain cap", heightCap, 364, 18, 63, s.cap);
    draw.number(L"Real minimum", realMin, 226, 47, 62, s.detail.x0);
    draw.number(L"Real maximum", realMax, 295, 47, 62, s.detail.x1);
    draw.combo(L"Height scale", heightScale, 364, 47, 63, {L"Linear", L"Logarithmic"}, choice(scales, s.gainScale));
    draw.number(L"Imaginary min.", imagMin, 226, 76, 62, s.detail.y0);
    draw.number(L"Imaginary max.", imagMax, 295, 76, 62, s.detail.y1);
    draw.checkbox(L"Equal Cartesian scales", equalAxes, 226, 103, 156, s.equalHorizontalAxes);

    draw.control(L"BUTTON", L"Color", -1, BS_GROUPBOX, 218, 124, 217, 79);
    draw.combo(L"Colormap", colorMap, 226, 136, 62, {L"Jet", L"Viridis", L"Grayscale"}, choice(maps, s.colorMap));
    draw.combo(L"Color scale", colorScale, 295, 136, 62, {L"Linear", L"Logarithmic"}, choice(scales, s.colorScale));
    draw.number(L"Minimum gain", colorMin, 364, 136, 63, s.colorMinimum);
    draw.number(L"Maximum gain", colorMax, 364, 166, 63, s.colorMaximum);
    draw.checkbox(L"Show color bar", colorBar, 226, 167, 131, s.showColorbar);

    draw.control(L"BUTTON", L"Camera", -1, BS_GROUPBOX, 218, 207, 217, 51);
    draw.combo(L"View", cameraPreset, 226, 220, 62, {L"Oblique", L"Top-down", L"Custom"}, choice(cameras, s.camera));
    draw.number(L"Azimuth (°)", cameraAzimuth, 295, 220, 62, s.azimuth);
    draw.number(L"Elevation (°)", cameraElevation, 364, 220, 63, s.elevation);
    draw.control(L"BUTTON", L"&Apply", IDOK, WS_TABSTOP | BS_DEFPUSHBUTTON, 309, 264, 54, 17);
    draw.control(L"BUTTON", L"Cancel", IDCANCEL, WS_TABSTOP, 373, 264, 54, 17);
    showCustomAngles(window);
}

json::Value appliedSettings(HWND window, const State& state) {
    auto s = state.settings;
    s.selected.clear();
    const auto list = GetDlgItem(window, modeList);
    for (std::size_t i = 0; i < s.modes.size(); ++i)
        if (ListView_GetCheckState(list, static_cast<int>(i))) s.selected.push_back(i);
    s.innerRadius = enteredNumber(window, radiusMin);
    s.outerRadius = enteredNumber(window, radiusMax);
    s.detail = {enteredNumber(window, realMin), enteredNumber(window, realMax),
                enteredNumber(window, imagMin), enteredNumber(window, imagMax)};
    s.cap = enteredNumber(window, heightCap);
    s.equalHorizontalAxes = IsDlgButtonChecked(window, equalAxes) == BST_CHECKED;
    s.gainScale = selectedOption(window, heightScale, scales);
    s.colorMap = selectedOption(window, colorMap, maps);
    s.colorScale = selectedOption(window, colorScale, scales);
    s.colorMinimum = enteredNumber(window, colorMin);
    s.colorMaximum = enteredNumber(window, colorMax);
    s.showColorbar = IsDlgButtonChecked(window, colorBar) == BST_CHECKED;
    s.camera = selectedOption(window, cameraPreset, cameras);
    if (s.camera == "custom") {
        s.azimuth = enteredNumber(window, cameraAzimuth);
        s.elevation = enteredNumber(window, cameraElevation);
    }
    auto document = state.document;
    writeResolventSettings(document, s);
    (void)readResolventSettings(document);
    return document;
}

INT_PTR CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(window, DWLP_USER));
    if (message == WM_INITDIALOG) {
        state = reinterpret_cast<State*>(lparam);
        SetWindowLongPtrW(window, DWLP_USER, reinterpret_cast<LONG_PTR>(state));
        SetWindowTextW(window, L"Resolvent settings");
        buildDialog(window, *state);
        return TRUE;
    }
    if (message == WM_CLOSE || (message == WM_COMMAND && LOWORD(wparam) == IDCANCEL)) {
        EndDialog(window, IDCANCEL);
        return TRUE;
    }
    if (message != WM_COMMAND || !state) return FALSE;
    switch (LOWORD(wparam)) {
    case cameraPreset:
        if (HIWORD(wparam) == CBN_SELCHANGE) showCustomAngles(window);
        return TRUE;
    case allModes:
        for (int i = 0; i < static_cast<int>(state->settings.modes.size()); ++i)
            ListView_SetCheckState(GetDlgItem(window, modeList), i, TRUE);
        return TRUE;
    case IDOK:
        try {
            state->document = appliedSettings(window, *state);
            EndDialog(window, IDOK);
        } catch (const std::exception& failure) {
            MessageBoxW(window, wide(failure.what()).c_str(), L"Resolvent settings", MB_OK | MB_ICONINFORMATION);
        }
        return TRUE;
    default:
        return FALSE;
    }
}

bool showSettings(HWND owner, State& state) {
    #pragma pack(push, 2)
    struct Template { DLGTEMPLATE dialog; WORD menu, cls, title; };
    #pragma pack(pop)
    Template layout{};
    layout.dialog.style = DS_MODALFRAME | DS_CENTER | WS_POPUP | WS_CAPTION | WS_SYSMENU;
    layout.dialog.cx = 444; layout.dialog.cy = 290;
    return DialogBoxIndirectParamW(GetModuleHandleW(nullptr), &layout.dialog, owner, procedure,
        reinterpret_cast<LPARAM>(&state)) == IDOK;
}

}  // namespace

void Workbench::showResolventSettings() {
    if (selected_ < 0 || taskActive_ || !isResolventView(activeView_)) return;
    const auto item = catalog_.items[static_cast<std::size_t>(selected_)];
    const auto path = backend_.resolveSource(item);
    try {
        auto existing = resolventSettings_.find(item.id);
        const auto source = existing == resolventSettings_.end() ? json::load(path.wstring()) : existing->second;
        const auto& document = source.at("result").isNull() ? source : source.at("result");
        State state{document, readResolventSettings(document), fonts_};
        if (!showSettings(window_, state)) return;
        resolventSettings_.insert_or_assign(item.id, std::move(state.document));
        const auto view = activeView_;
        requestView(view);
    } catch (const std::exception& failure) {
        MessageBoxW(window_, wide(failure.what()).c_str(), L"Resolvent settings", MB_OK | MB_ICONINFORMATION);
    }
}

}  // namespace dsl
