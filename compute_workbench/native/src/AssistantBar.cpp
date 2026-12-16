// The Assistant's message box and bottom bar: growing input, icon buttons with tooltips, the model, effort and permission
// menus, and the usage ring with its popup.
#include "AssistantWindowImpl.hpp"

namespace dsl::compute {
namespace {
constexpr int kMaxLines = 12, kPopupWidth = 340, kPopupHeight = 392;
constexpr wchar_t kUsageClass[] = L"DynSysLabAssistantUsage";
const std::pair<const char*, const wchar_t*> kModels[] = {{"claude-opus-5-5", L"Opus 5.5"}, {"claude-fable-5-2", L"Fable 5.2"},
                                                         {"claude-sonnet-5-5", L"Sonnet 5.5"}, {"claude-haiku-5-5", L"Haiku 5.5"}};
const std::pair<const char*, const wchar_t*> kEfforts[] = {{"low", L"Low"}, {"medium", L"Medium"}, {"high", L"High"}, {"xhigh", L"Extra"},
                                                          {"max", L"Max"}};
template <std::size_t N>
std::wstring titleOf(const std::pair<const char*, const wchar_t*> (&table)[N], const std::string& id) {
    for (const auto& entry : table) if (id == entry.first) return entry.second;
    return std::wstring(id.begin(), id.end());
}
void ring(HDC dc, int cx, int cy, int radius, int width, double share) {
    HPEN back = CreatePen(PS_SOLID, width, RGB(212, 215, 220));
    HPEN used = CreatePen(PS_SOLID, width, share > 0.8 ? RGB(190, 40, 48) : RGB(31, 95, 191));
    HGDIOBJ pen = SelectObject(dc, back), brush = SelectObject(dc, GetStockObject(NULL_BRUSH));
    Ellipse(dc, cx - radius, cy - radius, cx + radius, cy + radius);
    if (share > 0.005) {
        SelectObject(dc, used); MoveToEx(dc, cx, cy - radius, nullptr); SetArcDirection(dc, AD_CLOCKWISE);
        AngleArc(dc, cx, cy, radius, 90.0f, float(-360.0 * std::min(1.0, share)));
    }
    SelectObject(dc, pen); SelectObject(dc, brush); DeleteObject(back); DeleteObject(used);
}
void check(HMENU menu, UINT id, const std::wstring& text, bool on) { AppendMenuW(menu, MF_STRING | (on ? MF_CHECKED : 0), id, text.c_str()); }
int popupAbove(HWND owner, HWND anchor, HMENU menu) {
    RECT r{}; GetWindowRect(anchor, &r);
    const int chosen = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_RIGHTALIGN | TPM_BOTTOMALIGN, r.right, r.top - 4, 0, owner, nullptr);
    DestroyMenu(menu);
    return chosen;
}
}  // namespace

void AssistantWindow::createBar() {
    icons_ = CreateFontW(-px(16), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe MDL2 Assets");
    input_ = CreateWindowExW(0, L"EDIT", L"", WS_CHILD | WS_VISIBLE | WS_TABSTOP | ES_MULTILINE | ES_AUTOVSCROLL, 0, 0, 10, 10, window,
                             reinterpret_cast<HMENU>(static_cast<INT_PTR>(kInputId)), GetModuleHandleW(nullptr), nullptr);
    SendMessageW(input_, WM_SETFONT, reinterpret_cast<WPARAM>(body_), TRUE);
    SetWindowLongPtrW(input_, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(this));
    inputProcedure_ = reinterpret_cast<WNDPROC>(SetWindowLongPtrW(input_, GWLP_WNDPROC, reinterpret_cast<LONG_PTR>(inputHook)));
    attach_ = makeButton(window, kAttachId, L"\xE710", icons_);
    send_ = makeButton(window, kSendId, L"\xE751", icons_);
    mic_ = makeButton(window, kMicId, L"\xE720", icons_);
    speak_ = makeButton(window, kSpeakId, L"\xE74F", icons_);
    more_ = makeButton(window, kMoreId, L"\xE712", icons_);
    model_ = makeButton(window, kModelId, L"Model", small_);
    mode_ = makeButton(window, kModeId, L"Ask", small_);
    ring_ = makeButton(window, kRingId, L"", small_);
    tip_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr, WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, 0, 0, 0, 0, window, nullptr,
                           GetModuleHandleW(nullptr), nullptr);
    for (HWND control : {attach_, send_, mic_, speak_, more_, model_, mode_, ring_}) {
        TOOLINFOW info{TTTOOLINFOW_V2_SIZE, TTF_IDISHWND | TTF_SUBCLASS, window, reinterpret_cast<UINT_PTR>(control)};
        info.lpszText = LPSTR_TEXTCALLBACKW;
        SendMessageW(tip_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&info));
    }
    SendMessageW(tip_, TTM_SETMAXTIPWIDTH, 0, px(360));
    for (HWND control : {attach_, send_, mic_, speak_, more_, model_, mode_, ring_})
        SetWindowSubclass(control, hoverHook, 1, reinterpret_cast<DWORD_PTR>(this));
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = usageProcedure; type.hInstance = GetModuleHandleW(nullptr);
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW); type.hbrBackground = GetSysColorBrush(COLOR_WINDOW); type.lpszClassName = kUsageClass;
    type.style = CS_DROPSHADOW;
    RegisterClassExW(&type);
    usage_ = CreateWindowExW(WS_EX_TOOLWINDOW, kUsageClass, L"", WS_POPUP | WS_BORDER, 0, 0, px(kPopupWidth), px(kPopupHeight), window,
                             nullptr, GetModuleHandleW(nullptr), this);
    const auto field = [&](int id, int y) {
        HWND edit = CreateWindowExW(0, L"EDIT", L"", WS_CHILD | WS_VISIBLE | WS_BORDER | ES_RIGHT | ES_AUTOHSCROLL, px(kPopupWidth - 108),
                                    px(y), px(90), px(22), usage_, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)),
                                    GetModuleHandleW(nullptr), nullptr);
        SendMessageW(edit, WM_SETFONT, reinterpret_cast<WPARAM>(small_), TRUE);
        return edit;
    };
    cap_ = field(kCapId, 264); month_ = field(kMonthId, 290); credits_ = field(kCreditsId, 316);
    updateLabels();
}

// The message box grows with its text, up to kMaxLines, then scrolls.
int AssistantWindow::inputHeight(int) {
    HDC dc = GetDC(input_); HGDIOBJ old = SelectObject(dc, body_); TEXTMETRICW metrics{}; GetTextMetricsW(dc, &metrics);
    SelectObject(dc, old); ReleaseDC(input_, dc);
    const int lines = int(SendMessageW(input_, EM_GETLINECOUNT, 0, 0));
    const bool scrolls = lines > kMaxLines;   // asking again redraws the frame
    if (scrolls != ((GetWindowLongPtrW(input_, GWL_STYLE) & WS_VSCROLL) != 0)) ShowScrollBar(input_, SB_VERT, scrolls);
    return std::clamp(lines, 1, kMaxLines) * int(metrics.tmHeight) + px(2);
}

// [ + | text ... | send  mic  speaker ] and beneath it, right-aligned: model and effort, permissions, usage ring.
void AssistantWindow::layoutBar(int width, int top, int height) {
    const int m = px(12), icon = px(30);
    box_ = RECT{m, top, width - m, top + height};
    const int iconY = box_.bottom - icon - px(6);
    MoveWindow(attach_, box_.left + px(6), iconY, icon, icon, TRUE);
    MoveWindow(speak_, box_.right - px(6) - icon, iconY, icon, icon, TRUE);
    MoveWindow(mic_, box_.right - px(6) - 2 * icon - px(2), iconY, icon, icon, TRUE);
    MoveWindow(send_, box_.right - px(6) - 3 * icon - px(4), iconY, icon, icon, TRUE);
    const int textLeft = box_.left + px(44), textRight = box_.right - 3 * icon - px(18);
    MoveWindow(input_, textLeft, box_.top + px(9), textRight - textLeft, height - px(18), TRUE);
    SendMessageW(input_, EM_SCROLLCARET, 0, 0);
    int x = width - m - px(28);
    const int y = box_.bottom + px(4);
    MoveWindow(ring_, x, y, px(28), px(26), TRUE);
    x -= px(70); MoveWindow(mode_, x, y, px(66), px(26), TRUE);
    x -= px(164); MoveWindow(model_, x, y, px(160), px(26), TRUE);
    MoveWindow(more_, width - m - icon, px(12), icon, icon, TRUE);
    if (usage_) ShowWindow(usage_, SW_HIDE);
}

// The button under the pointer is shaded.
LRESULT CALLBACK AssistantWindow::hoverHook(HWND button, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR id, DWORD_PTR data) {
    auto* self = reinterpret_cast<AssistantWindow*>(data);
    if (message == WM_MOUSEMOVE && self->hot_ != button) {
        const HWND previous = self->hot_;
        self->hot_ = button;
        TRACKMOUSEEVENT track{sizeof(track), TME_LEAVE, button, 0};
        TrackMouseEvent(&track);
        if (previous) InvalidateRect(previous, nullptr, FALSE);
        InvalidateRect(button, nullptr, FALSE);
    }
    if (message == WM_MOUSELEAVE && self->hot_ == button) { self->hot_ = nullptr; InvalidateRect(button, nullptr, FALSE); }
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_NCDESTROY) RemoveWindowSubclass(button, hoverHook, id);
    return DefSubclassProc(button, message, wparam, lparam);
}

// Only what changed is repainted, so typing and streaming do not make the bar flash.
void AssistantWindow::updateLabels() {
    const auto set = [](HWND control, const std::wstring& text) { if (windowText(control) != text) SetWindowTextW(control, text.c_str()); };
    set(model_, titleOf(kModels, modelName_) + L"   " + titleOf(kEfforts, effortName_));
    set(mode_, admin_ ? L"Admin" : auto_ ? L"Auto" : L"Ask");
    set(speak_, speakOn_ ? L"\xE767" : L"\xE74F");
    set(send_, stopShown() ? L"stop" : L"\xE751");
    static double shown = -1;
    if (shown != context_) { shown = context_; InvalidateRect(ring_, nullptr, FALSE); }
    if (usage_ && IsWindowVisible(usage_)) InvalidateRect(usage_, nullptr, TRUE);
}

void AssistantWindow::drawButton(const DRAWITEMSTRUCT& item) {
    const bool pressed = (item.itemState & ODS_SELECTED) != 0, hover = item.hwndItem == hot_;
    const COLORREF behind = item.hwndItem == more_ ? RGB(243, 245, 248) : RGB(255, 255, 255);
    HBRUSH back = CreateSolidBrush(behind); FillRect(item.hDC, &item.rcItem, back); DeleteObject(back);
    if (pressed || hover) {
        HBRUSH shade = CreateSolidBrush(pressed ? RGB(214, 217, 222) : RGB(229, 231, 235));
        HGDIOBJ brush = SelectObject(item.hDC, shade), pen = SelectObject(item.hDC, GetStockObject(NULL_PEN));
        RoundRect(item.hDC, item.rcItem.left, item.rcItem.top, item.rcItem.right + 1, item.rcItem.bottom + 1, px(10), px(10));
        SelectObject(item.hDC, brush); SelectObject(item.hDC, pen); DeleteObject(shade);
    }
    const int cx = (item.rcItem.left + item.rcItem.right) / 2, cy = (item.rcItem.top + item.rcItem.bottom) / 2;
    if (item.hwndItem == ring_) { ring(item.hDC, cx, cy, px(8), px(3), context_ / 100.0); return; }
    if (item.hwndItem == send_ && stopShown()) {   // a black disc with a white square
        HBRUSH black = CreateSolidBrush(RGB(26, 26, 28));
        HGDIOBJ brush = SelectObject(item.hDC, black), pen = SelectObject(item.hDC, GetStockObject(NULL_PEN));
        Ellipse(item.hDC, cx - px(14), cy - px(14), cx + px(15), cy + px(15));
        SelectObject(item.hDC, GetStockObject(WHITE_BRUSH));
        RoundRect(item.hDC, cx - px(5), cy - px(5), cx + px(6), cy + px(6), px(3), px(3));
        SelectObject(item.hDC, brush); SelectObject(item.hDC, pen); DeleteObject(black);
        return;
    }
    if (item.hwndItem == connect_) FrameRect(item.hDC, &item.rcItem, GetSysColorBrush(COLOR_BTNSHADOW));
    SetBkMode(item.hDC, TRANSPARENT);
    SetTextColor(item.hDC, (item.itemState & ODS_DISABLED) ? RGB(170, 174, 180)
                           : item.hwndItem == mode_ && (auto_ || admin_) ? RGB(150, 90, 0) : RGB(50, 54, 62));
    const auto text = windowText(item.hwndItem);
    RECT r = item.rcItem;
    DrawTextW(item.hDC, text.c_str(), -1, &r, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
}

std::wstring AssistantWindow::tipFor(HWND control) const {
    if (control == attach_) return L"Attach a file or image (Ctrl+V pastes an image)";
    if (control == send_) return busy_ ? L"Stop (Esc). Type and press Enter to send while it works."
                                       : L"Send (Enter). Shift+Enter starts a new line.";
    if (control == mic_) return L"Dictate with Windows voice typing (Win+H)";
    if (control == speak_) return speakOn_ ? L"Reading replies aloud: click to mute" : L"Read replies aloud";
    if (control == more_) return L"New chat, history, transcripts, pipeline update";
    if (control == model_) return L"Model and reasoning effort for the next message";
    if (control == mode_) return L"Mode   Ctrl+Shift+M";
    wchar_t text[240];
    swprintf_s(text, L"Context: %.0f%% used\nSession: %ls of %ls\nThis month: %ls\nClick for API usage", context_, dollars(session_).c_str(),
               dollars(budget_).c_str(), dollars(monthSpent_).c_str());
    return text;
}

void AssistantWindow::modelMenu() {
    HMENU menu = CreatePopupMenu(), effort = CreatePopupMenu();
    for (UINT i = 0; i < 4; ++i) check(menu, 1 + i, kModels[i].second, modelName_ == kModels[i].first);
    for (UINT i = 0; i < 5; ++i) check(effort, 11 + i, kEfforts[i].second, effortName_ == kEfforts[i].first);
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, MF_POPUP, reinterpret_cast<UINT_PTR>(effort), (L"Effort:  " + titleOf(kEfforts, effortName_)).c_str());
    const int chosen = popupAbove(window, model_, menu);
    if (chosen >= 1 && chosen <= 4) { modelName_ = kModels[chosen - 1].first; sendSettings("\"model\":\"" + modelName_ + "\""); }
    if (chosen >= 11 && chosen <= 15) { effortName_ = kEfforts[chosen - 11].first; sendSettings("\"effort\":\"" + effortName_ + "\""); }
    updateLabels();
}

void AssistantWindow::modeMenu() {
    HMENU menu = CreatePopupMenu();
    check(menu, 1, L"Ask before commands", !auto_);
    check(menu, 2, L"Auto-approve", auto_);
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    if (adminAvailable_) check(menu, 3, L"Admin mode (source checkout and pipeline)", admin_);
    else AppendMenuW(menu, MF_STRING | MF_GRAYED, 3, L"Admin mode (needs admin.json)");
    const int chosen = popupAbove(window, mode_, menu);
    if (chosen == 1) sendSettings("\"auto\":false");
    if (chosen == 2 && !auto_ && MessageBoxW(window, L"Auto-approve lets the agent run shell commands on this computer without asking.\n"
                                                     L"Turn it on?", L"DynSysLab Assistant", MB_YESNO | MB_ICONWARNING) == IDYES)
        sendSettings("\"auto\":true");
    if (chosen == 3 && busy_) MessageBoxW(window, L"Stop the current answer (Esc) before changing Admin mode.", L"DynSysLab Assistant", MB_OK);
    if (chosen == 3 && !busy_) {
        if (!admin_ && MessageBoxW(window, L"Admin mode lets the agent change the DynSysLab source checkout, build it and commit.\n"
                                           L"Pushing and publishing still ask each time. It starts a new conversation. Turn it on?",
                                   L"DynSysLab Assistant", MB_YESNO | MB_ICONWARNING) != IDYES) return;
        transcript_.clear(); context_ = contextTokens_ = 0;
        transcript_.add({AssistantEntry::Kind::notice, admin_ ? L"Admin mode is off. New conversation in the workspace."
                                                             : L"Admin mode is on. New conversation in the source checkout.", {}});
        sendSettings(std::string("\"admin\":") + (admin_ ? "false" : "true"));
    }
}

void AssistantWindow::moreMenu() {
    HMENU menu = CreatePopupMenu(), history = CreatePopupMenu();
    for (std::size_t i = 0; i < sessions_.size(); ++i) AppendMenuW(history, MF_STRING, 100 + i, sessions_[i].second.c_str());
    if (sessions_.empty()) AppendMenuW(history, MF_STRING | MF_GRAYED, 99, L"No earlier conversations yet");
    AppendMenuW(menu, MF_STRING | (busy_ ? MF_GRAYED : 0), 1, L"New chat");
    AppendMenuW(menu, MF_POPUP | (busy_ ? MF_GRAYED : 0), reinterpret_cast<UINT_PTR>(history), L"History");
    const auto saved = recentTranscripts(transcripts_);
    HMENU read = CreatePopupMenu();
    for (std::size_t i = 0; i < saved.size(); ++i) AppendMenuW(read, MF_STRING, 200 + i, saved[i].second.c_str());
    if (saved.empty()) AppendMenuW(read, MF_STRING | MF_GRAYED, 99, L"No transcripts yet");
    AppendMenuW(menu, MF_POPUP, reinterpret_cast<UINT_PTR>(read), L"Read a transcript");
    AppendMenuW(menu, MF_STRING, 2, L"Open transcripts folder");
    AppendMenuW(menu, MF_STRING | (busy_ ? MF_GRAYED : 0), 3, L"Update pipeline");
    RECT r{}; GetWindowRect(more_, &r);
    const int chosen = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_RIGHTALIGN, r.right, r.bottom, 0, window, nullptr);
    DestroyMenu(menu);
    if (chosen == 1) newChat();
    if (chosen == 2 && !transcripts_.empty()) ShellExecuteW(window, L"open", transcripts_.c_str(), nullptr, nullptr, SW_SHOWNORMAL);
    if (chosen == 3) updatePipeline();
    if (chosen >= 200) { readTranscript(saved[chosen - 200].first); return; }
    if (chosen >= 100) {
        transcript_.clear(); context_ = contextTokens_ = 0;
        agent_.send("{\"type\":\"resume\",\"id\":\"" + sessions_[chosen - 100].first + "\"}");
    }
}

void AssistantWindow::toggleUsage() {
    if (IsWindowVisible(usage_)) { ShowWindow(usage_, SW_HIDE); return; }
    const auto put = [](HWND edit, double value) { wchar_t v[32]; swprintf_s(v, L"%.2f", value); SetWindowTextW(edit, v); };
    put(cap_, budget_); put(month_, monthLimit_); put(credits_, creditTotal_);
    RECT r{}; GetWindowRect(ring_, &r);
    SetWindowPos(usage_, HWND_TOP, r.right - px(kPopupWidth), r.top - px(kPopupHeight) - px(6), px(kPopupWidth), px(kPopupHeight),
                 SWP_SHOWWINDOW);
    SetForegroundWindow(usage_);
    InvalidateRect(usage_, nullptr, TRUE);
}

void AssistantWindow::commitLimits() {
    const auto value = [](HWND edit) { return std::to_string(_wtof(windowText(edit).c_str())); };
    sendSettings("\"budget_usd\":" + value(cap_) + ",\"month_limit_usd\":" + value(month_) + ",\"credits_usd\":" + value(credits_));
}

void AssistantWindow::paintUsage(HDC dc) {
    SetBkMode(dc, TRANSPARENT);
    HGDIOBJ old = SelectObject(dc, small_);
    const int left = px(16), right = px(kPopupWidth - 18);
    int y = px(14);
    const auto line = [&](const std::wstring& name, const std::wstring& value) {
        RECT r{left, y, right, y + px(18)};
        SetTextColor(dc, RGB(31, 35, 40));
        DrawTextW(dc, name.c_str(), -1, &r, DT_LEFT | DT_SINGLELINE);
        SetTextColor(dc, RGB(110, 116, 126));
        DrawTextW(dc, value.c_str(), -1, &r, DT_RIGHT | DT_SINGLELINE);
        y += px(20);
    };
    const auto bar = [&](double share) {
        RECT track{left, y, right, y + px(6)};
        HBRUSH back = CreateSolidBrush(RGB(228, 231, 236)); FillRect(dc, &track, back); DeleteObject(back);
        RECT used = track; used.right = used.left + LONG(double(track.right - track.left) * std::clamp(share, 0.0, 1.0));
        HBRUSH ink = CreateSolidBrush(share > 0.8 ? RGB(190, 40, 48) : RGB(31, 95, 191)); FillRect(dc, &used, ink); DeleteObject(ink);
        y += px(16);
    };
    wchar_t percent[96];
    swprintf_s(percent, L"%ls / %ls (%.0f%%)", thousands(contextTokens_).c_str(),
               contextMax_ > 0 ? thousands(contextMax_).c_str() : L"?", context_);
    line(L"Context window", percent); bar(context_ / 100.0);
    y += px(6);
    line(L"API usage", L"");
    line(L"This session", dollars(session_) + L" / " + dollars(budget_)); bar(budget_ > 0 ? session_ / budget_ : 0);
    line(L"This month", dollars(monthSpent_) + (monthLimit_ > 0 ? L" / " + dollars(monthLimit_) : L" (no limit)"));
    bar(monthLimit_ > 0 ? monthSpent_ / monthLimit_ : 0);
    line(L"Credits left (estimate)", creditTotal_ > 0 ? dollars(remaining_) + L" of " + dollars(creditTotal_) : L"enter balance below");
    bar(creditTotal_ > 0 ? 1.0 - remaining_ / creditTotal_ : 0);
    line(L"Last request / all sessions", dollars(last_) + L" / " + dollars(total_));
    y = px(266); line(L"Session cap $", L"");
    y = px(292); line(L"Monthly limit $", L"");
    y = px(318); line(L"Console balance $", L"");
    SetTextColor(dc, RGB(130, 136, 146));
    RECT note{left, px(346), right, px(kPopupHeight - 4)};
    DrawTextW(dc, L"The API reports no balance. These count only what the Assistant spends.", -1, &note, DT_LEFT | DT_WORDBREAK);
    SelectObject(dc, old);
}

LRESULT CALLBACK AssistantWindow::usageProcedure(HWND popup, UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_NCCREATE)
        SetWindowLongPtrW(popup, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams));
    auto* self = reinterpret_cast<AssistantWindow*>(GetWindowLongPtrW(popup, GWLP_USERDATA));
    if (self && message == WM_PAINT) { PAINTSTRUCT ps; HDC dc = BeginPaint(popup, &ps); self->paintUsage(dc); EndPaint(popup, &ps); return 0; }
    if (self && message == WM_ACTIVATE && LOWORD(wparam) == WA_INACTIVE && IsWindowVisible(popup)) {
        self->commitLimits(); ShowWindow(popup, SW_HIDE); return 0;
    }
    if (message == WM_CLOSE) { ShowWindow(popup, SW_HIDE); return 0; }
    return DefWindowProcW(popup, message, wparam, lparam);
}

}  // namespace dsl::compute
