#include "PlotSettingsWindow.hpp"

#include "dynsyslab_viewer/PlotSettings.hpp"

#include <commctrl.h>
#include <commdlg.h>

#include <algorithm>
#include <stdexcept>

namespace dsl {
namespace {
constexpr wchar_t kClass[] = L"DynSysLabPlotSettings", kOpen[] = L"DynSysLabPlotSettingsWindow";
constexpr int kFirstTab = 700, kCurve = 720, kFirstField = 740, kReset = 900, kKind = 901, kClose = 902;

std::wstring textOf(HWND window) {
    std::wstring out(std::size_t(GetWindowTextLengthW(window)) + 1, L'\0');
    out.resize(std::size_t(GetWindowTextW(window, out.data(), int(out.size()))));
    return out;
}
COLORREF colorOf(const std::string& hex) {
    const auto c = theme::parseColor(hex);
    return RGB(c.GetR(), c.GetG(), c.GetB());
}

class SettingsWindow {
public:
    SettingsWindow(PlotCanvas& canvas, const theme::Fonts& fonts) : canvas_(canvas), fonts_(fonts) {}

    HWND open() {
        static const bool registered = [] {
            WNDCLASSEXW type{sizeof(type)};
            type.lpfnWndProc = procedure;
            type.hInstance = GetModuleHandleW(nullptr);
            type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
            type.hbrBackground = CreateSolidBrush(theme::background);
            type.lpszClassName = kClass;
            return RegisterClassExW(&type) != 0;
        }();
        const auto plot = canvas_.handle(), owner = GetAncestor(plot, GA_ROOT);
        if (!registered) return nullptr;
        window_ = CreateWindowExW(WS_EX_TOOLWINDOW, kClass, L"Plot settings", WS_POPUP | WS_CAPTION | WS_SYSMENU | WS_CLIPCHILDREN, 0, 0, 10, 10,
            owner, nullptr, GetModuleHandleW(nullptr), this);
        if (!window_) return nullptr;
        theme::configureTitleBar(window_);
        tooltip_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr, WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, 0, 0, 0, 0, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
        SendMessageW(tooltip_, TTM_SETMAXTIPWIDTH, 0, px(300));
        reset_ = child(L"BUTTON", L"Undo changes", WS_TABSTOP | BS_PUSHBUTTON, kReset, fonts_.caption);
        kind_ = child(L"BUTTON", L"Keep for plots of this kind", WS_TABSTOP | BS_PUSHBUTTON, kKind, fonts_.caption);
        close_ = child(L"BUTTON", L"Close", WS_TABSTOP | BS_PUSHBUTTON, kClose, fonts_.caption);
        message_ = child(L"STATIC", L"", SS_LEFT | SS_NOPREFIX, -1, fonts_.caption);
        tip(kind_, L"Colours, grid, legend and text size then hold for every plot of this kind, now and later. Titles, ranges and single curves stay with this plot.");
        SetPropW(plot, kOpen, window_);
        SetWindowSubclass(plot, plotProcedure, 11, reinterpret_cast<DWORD_PTR>(window_));
        return window_;
    }

    void show(std::size_t figure) {
        figure_ = figure;
        section_.clear(); curve_.clear();
        rebuild();
        RECT plot{};
        GetWindowRect(canvas_.handle(), &plot);
        MONITORINFO monitor{sizeof(monitor)};
        GetMonitorInfoW(MonitorFromWindow(canvas_.handle(), MONITOR_DEFAULTTONEAREST), &monitor);
        RECT own{};
        GetWindowRect(window_, &own);
        const int width = own.right - own.left, height = own.bottom - own.top;
        // At the plot's right edge, inside the screen.
        SetWindowPos(window_, nullptr, std::clamp<int>(plot.right - width, monitor.rcWork.left, std::max<int>(monitor.rcWork.left, monitor.rcWork.right - width)),
            std::clamp<int>(plot.top, monitor.rcWork.top, std::max<int>(monitor.rcWork.top, monitor.rcWork.bottom - height)), 0, 0, SWP_NOSIZE | SWP_NOZORDER);
        ShowWindow(window_, IsWindowVisible(canvas_.handle()) ? SW_SHOWNORMAL : SW_HIDE);
    }

private:
    PlotCanvas& canvas_;
    const theme::Fonts& fonts_;
    HWND window_{}, tooltip_{}, reset_{}, kind_{}, close_{}, message_{}, curveLabel_{}, curveBox_{};
    std::size_t figure_ = 0;
    std::vector<PlotSetting> all_, shown_;
    std::vector<std::string> sections_, curves_;
    std::vector<HWND> tabs_, labels_, inputs_;
    std::string section_, curve_;
    bool filling_ = false;

    int px(int v) const { return theme::scalePixels(window_, v); }
    HWND child(const wchar_t* type, const std::wstring& label, DWORD style, int id, HFONT font, DWORD extended = 0) {
        const auto out = CreateWindowExW(extended, type, label.c_str(), WS_CHILD | WS_VISIBLE | style, 0, 0, 10, 10, window_,
            reinterpret_cast<HMENU>(INT_PTR(id)), GetModuleHandleW(nullptr), nullptr);
        theme::styleControl(out, font);
        return out;
    }
    void tip(HWND control, const std::wstring& text) {
        if (text.empty()) return;
        TTTOOLINFOW info{};
        info.cbSize = TTTOOLINFOW_V1_SIZE; info.uFlags = TTF_SUBCLASS | TTF_IDISHWND; info.hwnd = window_;
        info.uId = UINT_PTR(control); info.lpszText = const_cast<wchar_t*>(text.c_str());
        SendMessageW(tooltip_, TTM_ADDTOOLW, 0, LPARAM(&info));
    }
    static void choose(HWND box, const std::vector<std::wstring>& names, std::size_t at) {
        for (const auto& name : names) SendMessageW(box, CB_ADDSTRING, 0, LPARAM(name.c_str()));
        SendMessageW(box, CB_SETCURSEL, at, 0);
    }

    // The controls of the open section.
    void rebuild() {
        filling_ = true;
        for (auto* group : {&tabs_, &labels_, &inputs_}) { for (const auto window : *group) DestroyWindow(window); group->clear(); }
        for (auto* window : {&curveLabel_, &curveBox_}) { if (*window) DestroyWindow(*window); *window = nullptr; }
        all_ = canvas_.plotSettings(figure_);
        sections_.clear(); curves_.clear(); shown_.clear();
        for (const char* name : {"Text", "Axes", "Legend", "Colours", "Spectrum", "Curves", "Mouse"})
            if (std::any_of(all_.begin(), all_.end(), [&](const auto& s) { return s.section == name; })) sections_.push_back(name);
        if (sections_.empty()) { filling_ = false; DestroyWindow(window_); return; }
        if (std::find(sections_.begin(), sections_.end(), section_) == sections_.end()) section_ = sections_.front();
        for (const auto& s : all_) if (!s.curve.empty() && std::find(curves_.begin(), curves_.end(), s.curve) == curves_.end()) curves_.push_back(s.curve);
        if (!curves_.empty() && std::find(curves_.begin(), curves_.end(), curve_) == curves_.end()) curve_ = curves_.front();
        for (std::size_t k = 0; k < sections_.size(); ++k) {
            tabs_.push_back(child(L"BUTTON", wide(sections_[k]), WS_TABSTOP | BS_AUTORADIOBUTTON | BS_PUSHLIKE | (k ? 0 : WS_GROUP), kFirstTab + int(k), fonts_.caption));
            theme::styleToggleButton(tabs_.back(), fonts_.caption);
            SendMessageW(tabs_.back(), BM_SETCHECK, sections_[k] == section_ ? BST_CHECKED : BST_UNCHECKED, 0);
        }
        const int margin = px(12), row = px(30), width = px(400), labelWidth = px(136), inputWidth = width - 2 * margin - labelWidth;
        int x = margin, y = margin;
        const int tab = (width - 2 * margin) / int(sections_.size());
        for (const auto window : tabs_) { MoveWindow(window, x, y, tab - px(3), px(28), TRUE); x += tab; }
        y += px(40);
        const auto name = [&](const std::wstring& text) {
            const auto out = child(L"STATIC", text, SS_LEFT | SS_CENTERIMAGE | SS_ENDELLIPSIS | SS_NOPREFIX, -1, fonts_.caption);
            MoveWindow(out, margin, y, labelWidth - px(8), px(24), TRUE);
            return out;
        };
        if (section_ == "Curves") {
            curveLabel_ = name(L"Curve");
            curveBox_ = child(L"COMBOBOX", L"", WS_TABSTOP | WS_VSCROLL | CBS_DROPDOWNLIST, kCurve, fonts_.caption);
            std::vector<std::wstring> names;
            for (const auto& curve : curves_) names.push_back(wide(curve));
            choose(curveBox_, names, std::size_t(std::find(curves_.begin(), curves_.end(), curve_) - curves_.begin()));
            MoveWindow(curveBox_, margin + labelWidth, y, inputWidth, px(300), TRUE);
            y += row + px(6);
        }
        for (const auto& setting : all_) {
            if (setting.section != section_ || (!setting.curve.empty() && setting.curve != curve_)) continue;
            const int id = kFirstField + int(shown_.size());
            shown_.push_back(setting);
            labels_.push_back(name(wide(setting.label)));
            HWND input{};
            int inputHeight = px(24), wide_ = inputWidth;
            if (setting.kind == PlotSettingKind::choice) {
                input = child(L"COMBOBOX", L"", WS_TABSTOP | WS_VSCROLL | CBS_DROPDOWNLIST, id, fonts_.caption);
                std::vector<std::wstring> names;
                std::size_t at = 0;
                for (std::size_t c = 0; c < setting.choices.size(); ++c) { names.push_back(wide(setting.choices[c].second)); if (setting.choices[c].first == setting.value) at = c; }
                choose(input, names, at);
                inputHeight = px(300); wide_ = std::min(inputWidth, px(190));
            } else if (setting.kind == PlotSettingKind::flag) {
                input = child(L"BUTTON", L"", WS_TABSTOP | BS_AUTOCHECKBOX, id, fonts_.caption);
                SendMessageW(input, BM_SETCHECK, setting.value == "on" ? BST_CHECKED : BST_UNCHECKED, 0);
                wide_ = px(24);
            } else if (setting.kind == PlotSettingKind::color) {
                input = child(L"BUTTON", wide(setting.value), WS_TABSTOP | BS_OWNERDRAW, id, fonts_.caption);
                wide_ = px(74);
            } else {
                input = child(L"EDIT", wide(setting.value), WS_TABSTOP | ES_AUTOHSCROLL, id, fonts_.caption, WS_EX_CLIENTEDGE);
                SetWindowSubclass(input, editProcedure, 1, 0);
                if (setting.kind == PlotSettingKind::number) wide_ = px(74);
            }
            inputs_.push_back(input);
            tip(input, wide(setting.help));
            MoveWindow(input, margin + labelWidth, y, wide_, inputHeight, TRUE);
            y += row;
        }
        y = std::max(y, px(230));
        MoveWindow(message_, margin, y, width - 2 * margin, px(32), TRUE);
        y += px(36);
        MoveWindow(reset_, margin, y, px(104), px(28), TRUE);
        MoveWindow(kind_, margin + px(110), y, px(184), px(28), TRUE);
        MoveWindow(close_, width - margin - px(74), y, px(74), px(28), TRUE);
        RECT r{0, 0, width, y + px(28) + margin};
        AdjustWindowRectEx(&r, DWORD(GetWindowLongPtrW(window_, GWL_STYLE)), FALSE, DWORD(GetWindowLongPtrW(window_, GWL_EXSTYLE)));
        SetWindowPos(window_, nullptr, 0, 0, r.right - r.left, r.bottom - r.top, SWP_NOMOVE | SWP_NOZORDER | SWP_NOACTIVATE);
        filling_ = false;
        InvalidateRect(window_, nullptr, TRUE);
    }

    void apply(std::size_t k, const std::string& value) {
        if (k >= shown_.size() || shown_[k].value == value) return;
        try {
            canvas_.setPlotSetting(figure_, shown_[k].key, value);
            shown_[k].value = value;
            SetWindowTextW(message_, L"");
        } catch (const std::exception& error) { SetWindowTextW(message_, wide(error.what()).c_str()); }
    }

    void pickColor(std::size_t k) {
        static COLORREF custom[16]{};
        CHOOSECOLORW dialog{sizeof(dialog)};
        dialog.hwndOwner = window_;
        dialog.rgbResult = colorOf(shown_[k].value);
        dialog.lpCustColors = custom;
        dialog.Flags = CC_RGBINIT | CC_FULLOPEN;
        if (!ChooseColorW(&dialog)) return;
        char hex[8];
        std::snprintf(hex, sizeof hex, "#%02X%02X%02X", GetRValue(dialog.rgbResult), GetGValue(dialog.rgbResult), GetBValue(dialog.rgbResult));
        apply(k, hex);
        InvalidateRect(inputs_[k], nullptr, FALSE);
    }

    void command(int id, int note) {
        if (filling_) return;
        if (id == kClose || id == IDCANCEL) DestroyWindow(window_);
        else if (id == kReset) { canvas_.resetPlot(figure_); rebuild(); }
        else if (id == kKind) {
            try { canvas_.savePlotForKind(figure_); SetWindowTextW(message_, L"Kept for every plot of this kind."); }
            catch (const std::exception& error) { SetWindowTextW(message_, wide(error.what()).c_str()); }
        } else if (id >= kFirstTab && id < kFirstTab + int(sections_.size()) && note == BN_CLICKED) { section_ = sections_[std::size_t(id - kFirstTab)]; rebuild(); }
        else if (id == kCurve && note == CBN_SELCHANGE) { curve_ = curves_[std::size_t(SendMessageW(curveBox_, CB_GETCURSEL, 0, 0))]; rebuild(); }
        else if (id >= kFirstField && id < kFirstField + int(shown_.size())) {
            const auto k = std::size_t(id - kFirstField);
            const auto kind = shown_[k].kind;
            if (kind == PlotSettingKind::choice && note == CBN_SELCHANGE) {
                apply(k, shown_[k].choices[std::size_t(SendMessageW(inputs_[k], CB_GETCURSEL, 0, 0))].first);
                rebuild();   // another display has other settings
            } else if (kind == PlotSettingKind::flag && note == BN_CLICKED) apply(k, SendMessageW(inputs_[k], BM_GETCHECK, 0, 0) == BST_CHECKED ? "on" : "off");
            else if (kind == PlotSettingKind::color && note == BN_CLICKED) pickColor(k);
            else if ((kind == PlotSettingKind::text || kind == PlotSettingKind::number) && note == EN_KILLFOCUS) apply(k, narrow(textOf(inputs_[k])));
        }
    }

    static LRESULT CALLBACK editProcedure(HWND edit, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR, DWORD_PTR) {
        if (message == WM_KEYDOWN && wparam == VK_RETURN) {   // take the value now
            SendMessageW(GetParent(edit), WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(edit), EN_KILLFOCUS), LPARAM(edit));
            SendMessageW(edit, EM_SETSEL, 0, -1);
            return 0;
        }
        if (message == WM_CHAR && wparam == VK_RETURN) return 0;
        return DefSubclassProc(edit, message, wparam, lparam);
    }
    // The plot goes: so does its window.
    static LRESULT CALLBACK plotProcedure(HWND plot, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR id, DWORD_PTR window) {
        if (message == WM_DESTROY) DestroyWindow(reinterpret_cast<HWND>(window));
        if (message == WM_NCDESTROY) RemoveWindowSubclass(plot, plotProcedure, id);
        return DefSubclassProc(plot, message, wparam, lparam);
    }

    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
        if (message == WM_NCCREATE) SetWindowLongPtrW(window, GWLP_USERDATA, LONG_PTR(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams));
        auto* self = reinterpret_cast<SettingsWindow*>(GetWindowLongPtrW(window, GWLP_USERDATA));
        if (!self) return DefWindowProcW(window, message, wparam, lparam);
        switch (message) {
        case kPlotSettingsWindowFigure: self->show(std::size_t(wparam)); return 0;
        case WM_COMMAND: self->command(LOWORD(wparam), HIWORD(wparam)); return 0;
        case WM_CLOSE: DestroyWindow(window); return 0;
        case WM_CTLCOLORSTATIC: {
            static const HBRUSH brush = CreateSolidBrush(theme::background);
            SetBkMode(reinterpret_cast<HDC>(wparam), TRANSPARENT);
            SetTextColor(reinterpret_cast<HDC>(wparam), reinterpret_cast<HWND>(lparam) == self->message_ ? theme::accentStrong : theme::text);
            return LRESULT(brush);
        }
        case WM_DRAWITEM: {   // a colour
            const auto& item = *reinterpret_cast<const DRAWITEMSTRUCT*>(lparam);
            const auto k = std::size_t(item.CtlID - kFirstField);
            if (k >= self->shown_.size()) return FALSE;
            const auto fill = CreateSolidBrush(colorOf(self->shown_[k].value)), edge = CreateSolidBrush(item.itemState & ODS_FOCUS ? theme::accent : theme::borderStrong);
            FillRect(item.hDC, &item.rcItem, fill); FrameRect(item.hDC, &item.rcItem, edge);
            DeleteObject(fill); DeleteObject(edge);
            return TRUE;
        }
        case WM_NCDESTROY:
            RemovePropW(self->canvas_.handle(), kOpen);
            RemoveWindowSubclass(self->canvas_.handle(), plotProcedure, 11);
            SetWindowLongPtrW(window, GWLP_USERDATA, 0);
            delete self;
            return 0;
        default: return DefWindowProcW(window, message, wparam, lparam);
        }
    }

public:
    static constexpr UINT kPlotSettingsWindowFigure = WM_APP + 72;
};
}  // namespace

HWND showPlotSettingsWindow(PlotCanvas& canvas, std::size_t figure, const theme::Fonts& fonts) {
    auto window = static_cast<HWND>(GetPropW(canvas.handle(), kOpen));
    if (!window) {
        auto* created = new SettingsWindow(canvas, fonts);
        window = created->open();   // the window owns it from here
        if (!window) return nullptr;
    }
    SendMessageW(window, SettingsWindow::kPlotSettingsWindowFigure, WPARAM(figure), 0);
    return window;
}

}  // namespace dsl
