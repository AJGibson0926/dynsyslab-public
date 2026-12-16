#include "dynsyslab_viewer/LoopPanel.hpp"

#include "PhaseContext.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/RedrawHold.hpp"

#include <dynsyslab/core/Archive.hpp>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <utility>

namespace dsl {
namespace {
constexpr wchar_t kClassName[] = L"DynSysLabLoopPanel";
constexpr UINT_PTR kPollTimer = 1;
constexpr int kFirstTab = 90, kStyle = 89;
constexpr const wchar_t* kTabNames[] = {L"Overview", L"Margins", L"Bode", L"Nyquist", L"Poles", L"Sensitivity"};
int pixels(HWND window, int v) { return MulDiv(v, int(GetDpiForWindow(window)), 96); }

std::filesystem::path temporaryFolder() {
    static std::atomic<unsigned> count{0};
    return std::filesystem::temp_directory_path() / (L"dynsyslab-loop-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(++count));
}
}  // namespace

LoopPanel::~LoopPanel() { cancelled_ = true; }

bool LoopPanel::create(HWND parent, const theme::Fonts& fonts) {
    const auto instance = GetModuleHandleW(nullptr);
    fonts_ = &fonts;
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    if (!PlotCanvas::registerClass(instance)) return false;
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Loop stability", WS_CHILD | WS_CLIPCHILDREN | WS_CLIPSIBLINGS,
                              0, 0, 0, 0, parent, nullptr, instance, this);
    if (!window_ || !canvas_.create(window_, fonts)) return false;
    for (std::size_t k = 0; k < tabs_.size(); ++k) {
        tabs_[k] = CreateWindowExW(0, L"BUTTON", kTabNames[k], WS_CHILD | WS_VISIBLE | WS_TABSTOP | BS_OWNERDRAW, 0, 0, 0, 0, window_,
                                   reinterpret_cast<HMENU>(INT_PTR(kFirstTab + int(k))), instance, nullptr);
        if (!tabs_[k]) return false;
    }
    style_ = CreateWindowExW(0, L"BUTTON", L"", WS_CHILD | WS_TABSTOP | BS_OWNERDRAW, 0, 0, 0, 0, window_, reinterpret_cast<HMENU>(INT_PTR(kStyle)), instance, nullptr);
    return style_ != nullptr;
}

void LoopPanel::setMessage(const std::wstring& title, const std::wstring& text) {
    key_.clear();
    next_.reset();
    result_ = {};
    summary_.clear();
    canvas_.setMessage(title, text);
    InvalidateRect(window_, nullptr, FALSE);
}

void LoopPanel::show(const json::Value& job) {
    const auto key = json::dump(job);
    if (key == key_) return;
    key_ = key;
    if (!result_.record) canvas_.setMessage(L"Stability of the loop", L"Linearising the controlled system\x2026");
    summary_ = L"Computing\x2026";
    InvalidateRect(window_, nullptr, FALSE);
    if (task_.valid()) { next_ = job; return; }
    start(job);
}

void LoopPanel::start(const json::Value& job) {
    task_ = std::async(std::launch::async, [job, key = json::dump(job), stop = &cancelled_] {
        Result out;
        out.key = key;
        const auto folder = temporaryFolder();
        try {
            const auto done = callWorkflowJob(job, folder, stop);
            const auto& written = done.at("archives").array();
            if (written.empty()) throw std::runtime_error("The analysis wrote no archive");
            out.record = std::make_shared<dynsyslab::core::NpzRecord>(dynsyslab::core::readNpz(std::filesystem::u8path(written.front().string())));
            out.metadata = json::parse(out.record->metadataJson());
        } catch (const std::exception& error) { out.record.reset(); out.error = error.what(); }
        std::error_code ignored;
        std::filesystem::remove_all(folder, ignored);
        return out;
    });
    SetTimer(window_, kPollTimer, 40, nullptr);
}

void LoopPanel::poll() {
    if (!task_.valid() || task_.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return;
    KillTimer(window_, kPollTimer);
    auto result = task_.get();
    if (next_) { const auto job = std::move(*next_); next_.reset(); start(job); return; }
    if (result.key != key_) return;
    result_ = std::move(result);
    if (result_.record) {
        summary_ = wide(loopMarginsText(result_.metadata));
        draw();
    } else {
        summary_.clear();
        canvas_.setMessage(L"This loop cannot be analysed", wide(result_.error));
    }
    InvalidateRect(window_, nullptr, FALSE);
}

void LoopPanel::draw() {
    const bool choice = result_.record && loopTabHasSurface(result_.metadata, tab_);
    SetWindowTextW(style_, surface_ ? L"Surface \x25BE" : L"Curves \x25BE");
    ShowWindow(style_, choice ? SW_SHOWNA : SW_HIDE);
    InvalidateRect(window_, nullptr, FALSE);
    if (!result_.record) return;
    try { canvas_.setPayload(std::make_shared<Payload>(loopTabPayload(*result_.record, result_.metadata, tab_, surface_))); }
    catch (const std::exception& error) { canvas_.setMessage(L"This plot cannot be drawn", wide(error.what())); }
}

void LoopPanel::select(LoopTab tab) {
    if (tab == tab_) return;
    const RedrawHold hold(window_);
    tab_ = tab;
    draw();
    for (const HWND button : tabs_) InvalidateRect(button, nullptr, FALSE);
}

void LoopPanel::showSurface(bool surface) {
    if (surface == surface_) return;
    surface_ = surface;
    draw();
    InvalidateRect(style_, nullptr, FALSE);
}

RECT LoopPanel::summaryArea() const {
    RECT area{};
    GetClientRect(window_, &area);
    const bool choice = (GetWindowLongPtrW(style_, GWL_STYLE) & WS_VISIBLE) != 0;
    return {choice ? pixels(window_, 92) : 0, std::max(0L, area.bottom - pixels(window_, 38)), area.right, area.bottom};
}

void LoopPanel::layout() {
    RECT area{};
    GetClientRect(window_, &area);
    const int tall = pixels(window_, 27), gap = pixels(window_, 3), words = summaryArea().top;
    const int wide = std::min(pixels(window_, 104), int(area.right + gap) / int(tabs_.size()) - gap);
    for (std::size_t k = 0; k < tabs_.size(); ++k) MoveWindow(tabs_[k], int(k) * (wide + gap), 0, std::max(1, wide), tall, TRUE);
    const int y = tall + pixels(window_, 4);
    MoveWindow(canvas_.handle(), 0, y, area.right, std::max(0, words - pixels(window_, 4) - y), TRUE);
    MoveWindow(style_, 0, words, pixels(window_, 84), pixels(window_, 20), TRUE);   // what it says stands beside it
}

void LoopPanel::paint(HDC dc) {
    RECT area{};
    GetClientRect(window_, &area);
    const auto brush = CreateSolidBrush(theme::background);
    FillRect(dc, &area, brush);
    DeleteObject(brush);
    RECT words = summaryArea();
    const auto old = SelectObject(dc, fonts_->body);
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, summary_.rfind(L"Unstable", 0) == 0 ? RGB(0xB4, 0x23, 0x18) : theme::text);
    DrawTextW(dc, summary_.c_str(), -1, &words, DT_LEFT | DT_TOP | DT_WORDBREAK | DT_NOPREFIX | DT_END_ELLIPSIS);
    SelectObject(dc, old);
}

LRESULT LoopPanel::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    switch (messageValue) {
    case WM_SIZE: if (canvas_.handle() && tabs_.back()) layout(); return 0;
    case WM_TIMER: if (wparam == kPollTimer) { poll(); return 0; } break;
    case WM_COMMAND:
        if (const int tab = LOWORD(wparam) - kFirstTab; tab >= 0 && tab < int(tabs_.size()) && HIWORD(wparam) == BN_CLICKED) {
            select(LoopTab(tab));
            return 0;
        }
        if (LOWORD(wparam) == kStyle && HIWORD(wparam) == BN_CLICKED) {
            const auto menu = CreatePopupMenu();
            AppendMenuW(menu, MF_STRING | (surface_ ? MF_CHECKED : 0), 1, L"Surface over frequency and time");
            AppendMenuW(menu, MF_STRING | (surface_ ? 0 : MF_CHECKED), 2, L"One curve for each time");
            RECT at{};
            GetWindowRect(style_, &at);
            const int picked = int(TrackPopupMenu(menu, TPM_RETURNCMD | TPM_LEFTALIGN | TPM_BOTTOMALIGN, at.left, at.top, 0, window_, nullptr));
            DestroyMenu(menu);
            if (picked) showSurface(picked == 1);
            return 0;
        }
        break;
    case WM_DRAWITEM: {
        const auto& item = *reinterpret_cast<const DRAWITEMSTRUCT*>(lparam);
        if (item.CtlID == UINT(kStyle)) {   // a text dropdown
            SetDCBrushColor(item.hDC, theme::background);
            FillRect(item.hDC, &item.rcItem, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
            SetBkMode(item.hDC, TRANSPARENT);
            SetTextColor(item.hDC, item.itemState & (ODS_SELECTED | ODS_FOCUS) ? theme::accentStrong : theme::accent);
            SelectObject(item.hDC, fonts_->body);
            RECT where = item.rcItem;
            DrawTextW(item.hDC, surface_ ? L"Surface \x25BE" : L"Curves \x25BE", -1, &where, DT_LEFT | DT_TOP | DT_SINGLELINE | DT_NOPREFIX);
            return TRUE;
        }
        drawFolderTab(item, int(item.CtlID) - kFirstTab == int(tab_), fonts_->body);
        return TRUE;
    }
    case WM_PAINT: {
        PAINTSTRUCT out{};
        paint(BeginPaint(window_, &out));
        EndPaint(window_, &out);
        return 0;
    }
    case WM_PRINTCLIENT: paint(reinterpret_cast<HDC>(wparam)); return 0;
    case WM_ERASEBKGND: return 1;
    default: break;
    }
    return DefWindowProcW(window_, messageValue, wparam, lparam);
}

LRESULT CALLBACK LoopPanel::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<LoopPanel*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<LoopPanel*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (message == WM_NCDESTROY) SetWindowLongPtrW(window, GWLP_USERDATA, 0);
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
