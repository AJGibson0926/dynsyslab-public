#include "ControllerWindow.hpp"

#include "ControllerJob.hpp"
#include "LoopAlongTargetPayload.hpp"
#include "PhaseContext.hpp"
#include "dynsyslab_viewer/PlotCanvas.hpp"

#include <commctrl.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <future>
#include <memory>
#include <stdexcept>

namespace dsl {
namespace {

constexpr wchar_t kWindowClass[] = L"DynSysLabControllerWindow";
constexpr int kFirstChoice = 800, kFirstField = 820, kFirstView = 900, kCompute = 950, kSave = 951, kSimulate = 952, kPrevious = 953, kNext = 954;
constexpr UINT_PTR kPoll = 1;
constexpr UINT kRecompute = WM_APP + 71;

struct View { const char* id; const wchar_t* label; };
constexpr View kViews[]{{"loop_margins", L"Margins"}, {"loop_poles", L"Poles"}, {"nyquist_surface", L"Nyquist"}, {"nyquist", L"Nyquist curves"},
    {"loop_bode_surface", L"Bode"}, {"loop_bode", L"Bode curves"}, {"sensitivity_surface", L"Sensitivity"}, {"sensitivity", L"Sensitivity curves"}};

const ControllerKind& kindOf(const std::string& id) {
    for (const auto& kind : controllerKinds()) if (kind.id == id) return kind;
    throw std::invalid_argument("unknown controller " + id);
}

std::wstring windowText(HWND window) {
    std::wstring out(std::size_t(GetWindowTextLengthW(window)) + 1, L'\0');
    out.resize(std::size_t(GetWindowTextW(window, out.data(), int(out.size()))));
    return out;
}

// ---- The choice of law.

struct Chooser { const theme::Fonts* fonts; std::wstring krom; std::optional<std::string> chosen; };

void drawChoice(const DRAWITEMSTRUCT& item, const Chooser& state) {
    const auto& kind = controllerKinds().at(item.CtlID - kFirstChoice);
    const bool pressed = item.itemState & ODS_SELECTED, focused = item.itemState & ODS_FOCUS;
    RECT r = item.rcItem;
    const auto fill = CreateSolidBrush(pressed ? theme::selection : theme::panelRaised), edge = CreateSolidBrush(focused ? theme::accent : theme::border);
    FillRect(item.hDC, &r, fill); FrameRect(item.hDC, &r, edge);
    DeleteObject(fill); DeleteObject(edge);
    const int pad = theme::scalePixels(item.hwndItem, 12);
    SetBkMode(item.hDC, TRANSPARENT);
    RECT line{r.left + pad, r.top + pad / 2, r.right - pad, r.bottom};
    SetTextColor(item.hDC, theme::accentStrong);
    SelectObject(item.hDC, state.fonts->heading);
    const int height = DrawTextW(item.hDC, wide(kind.title).c_str(), -1, &line, DT_LEFT | DT_SINGLELINE | DT_NOPREFIX);
    line.top += height;
    SetTextColor(item.hDC, theme::muted);
    SelectObject(item.hDC, state.fonts->caption);
    DrawTextW(item.hDC, wide(kind.summary).c_str(), -1, &line, DT_LEFT | DT_WORDBREAK | DT_NOPREFIX);
}

INT_PTR CALLBACK chooserProcedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<Chooser*>(GetWindowLongPtrW(window, DWLP_USER));
    switch (message) {
    case WM_INITDIALOG: {
        state = reinterpret_cast<Chooser*>(lparam);
        SetWindowLongPtrW(window, DWLP_USER, lparam);
        SetWindowTextW(window, L"Build controller");
        theme::configureTitleBar(window);
        const auto px = [&](int v) { return theme::scalePixels(window, v); };
        const int width = px(560), row = px(66), gap = px(8), margin = px(16), top = px(48);
        const auto heading = CreateWindowExW(0, L"STATIC", (L"Koopman controller for " + state->krom).c_str(), WS_CHILD | WS_VISIBLE | SS_LEFT | SS_ENDELLIPSIS | SS_NOPREFIX,
            margin, px(14), width - 2 * margin, px(24), window, nullptr, GetModuleHandleW(nullptr), nullptr);
        SendMessageW(heading, WM_SETFONT, WPARAM(state->fonts->body), TRUE);
        const int count = int(controllerKinds().size());
        for (int k = 0; k < count; ++k) {
            const auto button = CreateWindowExW(0, L"BUTTON", wide(controllerKinds()[std::size_t(k)].title).c_str(), WS_CHILD | WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW,
                margin, top + k * (row + gap), width - 2 * margin, row, window, reinterpret_cast<HMENU>(INT_PTR(kFirstChoice + k)), GetModuleHandleW(nullptr), nullptr);
            if (!k) SetFocus(button);
        }
        RECT r{0, 0, width, top + count * (row + gap) + margin - gap}, owner{};
        AdjustWindowRectEx(&r, DWORD(GetWindowLongPtrW(window, GWL_STYLE)), FALSE, DWORD(GetWindowLongPtrW(window, GWL_EXSTYLE)));
        GetWindowRect(GetParent(window), &owner);
        const int w = r.right - r.left, h = r.bottom - r.top;
        SetWindowPos(window, nullptr, (owner.left + owner.right - w) / 2, (owner.top + owner.bottom - h) / 2, w, h, SWP_NOZORDER);
        return FALSE;
    }
    case WM_CTLCOLORDLG: case WM_CTLCOLORSTATIC: {
        static const HBRUSH brush = CreateSolidBrush(theme::background);
        SetBkMode(reinterpret_cast<HDC>(wparam), TRANSPARENT);
        return INT_PTR(brush);
    }
    case WM_DRAWITEM:
        drawChoice(*reinterpret_cast<const DRAWITEMSTRUCT*>(lparam), *state);
        return TRUE;
    case WM_COMMAND:
        if (LOWORD(wparam) == IDCANCEL) { EndDialog(window, 0); return TRUE; }
        if (const std::size_t k = std::size_t(LOWORD(wparam) - kFirstChoice); HIWORD(wparam) == BN_CLICKED && k < controllerKinds().size()) {
            state->chosen = controllerKinds()[k].id;
            EndDialog(window, 1);
            return TRUE;
        }
        return FALSE;
    }
    return FALSE;
}

// ---- The configuration window.

struct Preview { std::shared_ptr<dynsyslab::core::NpzRecord> record; json::Value metadata; };
struct Outcome { std::optional<Preview> preview; std::filesystem::path saved; std::wstring error, what; };

std::filesystem::path previewFolder() {
    static std::atomic<unsigned> count{0};
    return std::filesystem::temp_directory_path() / (L"dynsyslab-controller-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(++count));
}

std::filesystem::path firstArchive(const json::Value& result) {
    const auto& archives = result.at("archives").array();
    if (archives.empty()) throw std::runtime_error("The job wrote no archive");
    return std::filesystem::u8path(archives.front().string());
}

class ControllerWindow {
public:
    ControllerWindow(const theme::Fonts& fonts, std::string kind, ControllerPlant plant, std::filesystem::path archives,
                     std::function<void(const std::filesystem::path&)> saved)
        : fonts_(fonts), kind_(std::move(kind)), plant_(std::move(plant)), archives_(std::move(archives)), saved_(std::move(saved)),
          fields_(controllerFields(kind_, plant_)) {}
    ~ControllerWindow() { cancelled_ = true; if (task_.valid()) task_.wait(); }

    void open(HWND owner) {
        static const bool registered = [] {
            WNDCLASSEXW type{sizeof(type)};
            type.lpfnWndProc = procedure;
            type.hInstance = GetModuleHandleW(nullptr);
            type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
            type.hbrBackground = CreateSolidBrush(theme::background);
            type.lpszClassName = kWindowClass;
            return RegisterClassExW(&type) != 0;
        }();
        if (!registered) throw std::runtime_error("Cannot open the controller window");
        MONITORINFO monitor{sizeof(monitor)};
        GetMonitorInfoW(MonitorFromWindow(owner, MONITOR_DEFAULTTONEAREST), &monitor);
        const auto& area = monitor.rcWork;
        const int width = std::min<int>(theme::scalePixels(owner, 1440), (area.right - area.left) * 96 / 100);
        const int height = std::min<int>(theme::scalePixels(owner, 900), (area.bottom - area.top) * 96 / 100);
        const auto title = wide(kindOf(kind_).title + " on " + plant_.krom.stem().u8string());
        window_ = CreateWindowExW(0, kWindowClass, title.c_str(), WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN,
            area.left + (area.right - area.left - width) / 2, area.top + (area.bottom - area.top - height) / 2, width, height, owner, nullptr, GetModuleHandleW(nullptr), this);
        if (!window_) throw std::runtime_error("Cannot open the controller window");
        theme::configureTitleBar(window_);
        ShowWindow(window_, SW_SHOWNORMAL);
        compute();
    }

private:
    const theme::Fonts& fonts_;
    std::string kind_;
    ControllerPlant plant_;
    std::filesystem::path archives_;
    std::function<void(const std::filesystem::path&)> saved_;
    std::vector<ControllerField> fields_;
    HWND window_{}, status_{}, compute_{}, save_{}, simulate_{}, previous_{}, next_{}, page_{}, tooltip_{};
    std::vector<HWND> labels_, inputs_, headings_, views_;
    std::vector<std::string> sections_;
    PlotCanvas plots_;
    std::string view_ = kViews[0].id;
    std::optional<Preview> preview_;
    std::future<Outcome> task_;
    std::atomic_bool cancelled_{false};

    int px(int v) const { return theme::scalePixels(window_, v); }

    HWND child(const wchar_t* type, const std::wstring& label, DWORD style, int id, HFONT font, DWORD extended = 0) {
        const auto result = CreateWindowExW(extended, type, label.c_str(), WS_CHILD | WS_VISIBLE | style, 0, 0, 10, 10, window_,
            reinterpret_cast<HMENU>(INT_PTR(id)), GetModuleHandleW(nullptr), nullptr);
        theme::styleControl(result, font);
        return result;
    }

    void create() {
        tooltip_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr, WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, 0, 0, 0, 0, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
        SendMessageW(tooltip_, TTM_SETMAXTIPWIDTH, 0, px(340));
        for (std::size_t k = 0; k < fields_.size(); ++k) {
            const auto& field = fields_[k];
            if (sections_.empty() || sections_.back() != field.section) {
                sections_.push_back(field.section);
                headings_.push_back(child(L"STATIC", wide(field.section), SS_LEFT | SS_NOPREFIX, -1, fonts_.heading));
            }
            labels_.push_back(child(L"STATIC", wide(field.label), SS_LEFT | SS_CENTERIMAGE | SS_ENDELLIPSIS | SS_NOPREFIX, -1, fonts_.caption));
            const int id = kFirstField + int(k);
            if (field.choices.empty()) {
                inputs_.push_back(child(L"EDIT", wide(field.value), WS_TABSTOP | ES_AUTOHSCROLL, id, fonts_.caption, WS_EX_CLIENTEDGE));
                SetWindowSubclass(inputs_.back(), editProcedure, 1, 0);
            } else {
                inputs_.push_back(child(L"COMBOBOX", L"", WS_TABSTOP | WS_VSCROLL | CBS_DROPDOWNLIST, id, fonts_.caption));
                for (const auto& choice : field.choices) SendMessageW(inputs_.back(), CB_ADDSTRING, 0, LPARAM(wide(choice).c_str()));
                const auto chosen = std::find(field.choices.begin(), field.choices.end(), field.value);
                SendMessageW(inputs_.back(), CB_SETCURSEL, WPARAM(chosen == field.choices.end() ? 0 : chosen - field.choices.begin()), 0);
            }
            const auto help = wide(field.help);
            TTTOOLINFOW info{};
            info.cbSize = TTTOOLINFOW_V1_SIZE; info.uFlags = TTF_SUBCLASS | TTF_IDISHWND; info.hwnd = window_;
            info.uId = UINT_PTR(inputs_.back()); info.lpszText = const_cast<wchar_t*>(help.c_str());
            SendMessageW(tooltip_, TTM_ADDTOOLW, 0, LPARAM(&info));
        }
        compute_ = child(L"BUTTON", L"Compute", WS_TABSTOP | BS_PUSHBUTTON, kCompute, fonts_.body);
        simulate_ = child(L"BUTTON", L"Simulate", WS_TABSTOP | BS_PUSHBUTTON, kSimulate, fonts_.body);
        save_ = child(L"BUTTON", L"Save analysis", WS_TABSTOP | BS_PUSHBUTTON, kSave, fonts_.body);
        for (std::size_t k = 0; k < std::size(kViews); ++k) {
            views_.push_back(child(L"BUTTON", kViews[k].label, WS_TABSTOP | BS_AUTORADIOBUTTON | BS_PUSHLIKE | (k ? 0 : WS_GROUP), kFirstView + int(k), fonts_.caption));
            theme::styleToggleButton(views_.back(), fonts_.caption);
        }
        SendMessageW(views_.front(), BM_SETCHECK, BST_CHECKED, 0);
        previous_ = child(L"BUTTON", L"‹", BS_PUSHBUTTON, kPrevious, fonts_.heading);
        page_ = child(L"STATIC", L"", SS_CENTER | SS_CENTERIMAGE | SS_NOPREFIX, -1, fonts_.caption);
        next_ = child(L"BUTTON", L"›", BS_PUSHBUTTON, kNext, fonts_.heading);
        status_ = child(L"STATIC", L"", SS_LEFT | SS_NOPREFIX, -1, fonts_.caption);
        if (!plots_.create(window_, fonts_)) throw std::runtime_error("Cannot create the plots of the controller window");
        SetTimer(window_, kPoll, 80, nullptr);
    }

    ControllerValues values() const {
        ControllerValues out;
        for (std::size_t k = 0; k < fields_.size(); ++k) out[fields_[k].key] = narrow(windowText(inputs_[k]));
        return out;
    }

    void layout() {
        if (!status_) return;
        RECT area{};
        GetClientRect(window_, &area);
        const int margin = px(12), left = px(330), row = px(24), labelWidth = px(158), bottom = area.bottom - margin;
        const auto current = values();
        // The rows share the height when the window is short.
        int shown = 0;
        for (const auto& field : fields_) shown += controllerFieldShown(field, current) ? 1 : 0;
        const int buttons = px(32), space = bottom - margin - buttons - px(10), sections = int(headings_.size());
        const int pitch = std::clamp((space - sections * px(26)) / std::max(shown, 1), row - px(2), row + px(5));
        int y = margin;
        std::size_t section = 0;
        std::string at;
        for (std::size_t k = 0; k < fields_.size(); ++k) {
            if (fields_[k].section != at) {
                at = fields_[k].section;
                MoveWindow(headings_[section++], margin, y + px(2), left - margin, px(22), TRUE);
                y += px(26);
            }
            const bool visible = controllerFieldShown(fields_[k], current);
            ShowWindow(labels_[k], visible ? SW_SHOWNA : SW_HIDE);
            ShowWindow(inputs_[k], visible ? SW_SHOWNA : SW_HIDE);
            if (!visible) continue;
            MoveWindow(labels_[k], margin, y, labelWidth - px(6), row - px(2), TRUE);
            MoveWindow(inputs_[k], margin + labelWidth, y, left - labelWidth, fields_[k].choices.empty() ? row - px(2) : px(260), TRUE);
            y += pitch;
        }
        const int buttonWidth = (left - 2 * px(6)) / 3, buttonY = std::min<int>(y + px(8), bottom - buttons);
        int x = margin;
        for (const auto button : {compute_, simulate_, save_}) { MoveWindow(button, x, buttonY, buttonWidth, buttons, TRUE); x += buttonWidth + px(6); }
        const int plotX = margin + left + px(14), plotWidth = std::max<int>(1, area.right - margin - plotX), tabs = px(30), status = px(38);
        const bool pages = plots_.pageCount() > 1;
        const int pageWidth = pages ? px(190) : 0, tab = std::min(px(122), (plotWidth - pageWidth - px(8)) / int(views_.size()));
        x = plotX;
        for (const auto view : views_) { MoveWindow(view, x, margin, tab - px(4), tabs, TRUE); x += tab; }
        for (const auto item : {previous_, page_, next_}) ShowWindow(item, pages ? SW_SHOWNA : SW_HIDE);
        if (pages) {
            const int start = plotX + plotWidth - pageWidth, arrow = px(28);
            MoveWindow(previous_, start, margin, arrow, tabs, TRUE);
            MoveWindow(page_, start + arrow, margin, pageWidth - 2 * arrow, tabs, TRUE);
            MoveWindow(next_, start + pageWidth - arrow, margin, arrow, tabs, TRUE);
            SetWindowTextW(page_, plots_.pageLabel(plots_.page()).c_str());
        }
        const int plotY = margin + tabs + px(6);
        MoveWindow(status_, plotX, bottom - status, plotWidth, status, TRUE);
        MoveWindow(plots_.handle(), plotX, plotY, plotWidth, std::max<int>(1, bottom - status - px(6) - plotY), TRUE);
        InvalidateRect(window_, nullptr, TRUE);
    }

    void showView() {
        if (!preview_) return;
        try {
            plots_.setPayload(std::make_shared<Payload>(buildAlongTargetPayload(plant_.krom, view_, *preview_->record, preview_->metadata)));
        } catch (const std::exception& error) { plots_.setMessage(L"This view cannot be drawn", wide(error.what())); }
        layout();
    }

    void status(const std::wstring& text) { SetWindowTextW(status_, text.c_str()); }

    // One job at a time, in the background; pollTask picks it up.
    void start(const std::wstring& message, const json::Value& job, bool keep, const std::wstring& what) {
        status(message);
        for (const auto button : {compute_, simulate_, save_}) EnableWindow(button, FALSE);
        task_ = std::async(std::launch::async, [this, job, keep, what] {
            Outcome out;
            out.what = what;
            const auto folder = keep ? archives_ : previewFolder();
            try {
                const auto archive = firstArchive(callWorkflowJob(job, folder, &cancelled_));
                if (keep) out.saved = archive;
                else {
                    auto record = std::make_shared<dynsyslab::core::NpzRecord>(dynsyslab::core::readNpz(archive));
                    auto metadata = json::parse(record->metadataJson());
                    out.preview = Preview{std::move(record), std::move(metadata)};
                }
            } catch (const std::exception& error) { out.error = wide(error.what()); }
            std::error_code ignored;
            if (!keep) std::filesystem::remove_all(folder, ignored);   // a preview leaves nothing behind
            return out;
        });
    }

    void run(int id) {
        if (task_.valid()) return;
        try {
            const auto current = values();
            if (id == kCompute) start(L"Linearising the loop along the target…", controllerLoopsJob(kind_, plant_, current), false, L"");
            else if (id == kSave) start(L"Saving the analysis…", controllerLoopsJob(kind_, plant_, current), true, L"Analysis saved: ");
            else start(L"Simulating the controlled system…", controllerRunJob(kind_, plant_, current), true, L"Run saved and opened in the Viewer: ");
        } catch (const std::exception& error) { status(wide(error.what())); }
    }
    void compute() { run(kCompute); }

    void poll() {
        if (!task_.valid() || task_.wait_for(std::chrono::milliseconds(0)) != std::future_status::ready) return;
        auto outcome = task_.get();
        for (const auto button : {compute_, simulate_, save_}) EnableWindow(button, TRUE);
        if (!outcome.error.empty()) { status(L"Not computed: " + outcome.error); if (!preview_) plots_.setMessage(L"No analysis yet", outcome.error); return; }
        if (outcome.preview) {
            preview_ = std::move(outcome.preview);
            status(wide(loopSummary(preview_->metadata)));
            showView();
        } else {
            status(outcome.what + outcome.saved.filename().wstring());
            if (saved_) saved_(outcome.saved);
        }
    }

    void command(int id, int code) {
        if (id == kCompute || id == kSave || id == kSimulate) { run(id); return; }
        if (id == kPrevious || id == kNext) { if (id == kNext) plots_.nextPage(); else plots_.previousPage(); layout(); return; }
        if (id >= kFirstView && id < kFirstView + int(std::size(kViews)) && code == BN_CLICKED) { view_ = kViews[id - kFirstView].id; showView(); return; }
        if (code == CBN_SELCHANGE && id >= kFirstField && id < kFirstField + int(fields_.size())) layout();
    }

    // Enter computes, Tab moves on.
    static LRESULT CALLBACK editProcedure(HWND edit, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR id, DWORD_PTR) {
        if (message == WM_KEYDOWN && wparam == VK_RETURN) { PostMessageW(GetParent(edit), kRecompute, 0, 0); return 0; }
        if (message == WM_KEYDOWN && wparam == VK_TAB) {
            if (const auto next = GetNextDlgTabItem(GetParent(edit), edit, GetKeyState(VK_SHIFT) < 0)) { SetFocus(next); SendMessageW(next, EM_SETSEL, 0, -1); }
            return 0;
        }
        if (message == WM_CHAR && (wparam == L'\r' || wparam == L'\t')) return 0;
        if (message == WM_NCDESTROY) RemoveWindowSubclass(edit, editProcedure, id);
        return DefSubclassProc(edit, message, wparam, lparam);
    }

    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
        auto* self = reinterpret_cast<ControllerWindow*>(GetWindowLongPtrW(window, GWLP_USERDATA));
        if (message == WM_NCCREATE) {
            self = static_cast<ControllerWindow*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
            self->window_ = window;
            SetWindowLongPtrW(window, GWLP_USERDATA, LONG_PTR(self));
        }
        if (!self) return DefWindowProcW(window, message, wparam, lparam);
        switch (message) {
        case WM_CREATE: try { self->create(); } catch (const std::exception&) { return -1; } return 0;
        case WM_SIZE: self->layout(); return 0;
        case WM_TIMER: if (wparam == kPoll) self->poll(); return 0;
        case WM_COMMAND: self->command(LOWORD(wparam), HIWORD(wparam)); return 0;
        case kRecompute: self->compute(); return 0;
        case kPlotPageChangedMessage: self->layout(); return 0;
        case WM_CTLCOLORSTATIC: {
            static const HBRUSH brush = CreateSolidBrush(theme::background);
            SetBkMode(reinterpret_cast<HDC>(wparam), TRANSPARENT);
            SetTextColor(reinterpret_cast<HDC>(wparam), theme::text);
            return LRESULT(brush);
        }
        case WM_GETMINMAXINFO:
            reinterpret_cast<MINMAXINFO*>(lparam)->ptMinTrackSize = {theme::scalePixels(window, 900), theme::scalePixels(window, 560)};
            return 0;
        case WM_NCDESTROY:
            SetWindowLongPtrW(window, GWLP_USERDATA, 0);
            delete self;
            return DefWindowProcW(window, message, wparam, lparam);
        default: return DefWindowProcW(window, message, wparam, lparam);
        }
    }
};

}  // namespace

std::optional<std::string> chooseController(HWND owner, const theme::Fonts& fonts, const std::wstring& krom) {
    #pragma pack(push, 2)
    struct Template { DLGTEMPLATE dialog; WORD menu, cls, title; };
    #pragma pack(pop)
    Template layout{};
    layout.dialog.style = DS_MODALFRAME | WS_POPUP | WS_CAPTION | WS_SYSMENU;
    layout.dialog.cx = 300; layout.dialog.cy = 200;
    Chooser state{&fonts, krom, {}};
    DialogBoxIndirectParamW(GetModuleHandleW(nullptr), &layout.dialog, owner, chooserProcedure, LPARAM(&state));
    return state.chosen;
}

void openControllerWindow(HWND owner, const theme::Fonts& fonts, const std::string& kind, const std::filesystem::path& krom,
                          const std::filesystem::path& archives, std::function<void(const std::filesystem::path&)> saved) {
    // From the moment its window exists the object belongs to it (WM_NCDESTROY frees it).
    auto window = std::make_unique<ControllerWindow>(fonts, kind, controllerPlant(krom), archives, std::move(saved));
    window.release()->open(owner);
}

}  // namespace dsl
