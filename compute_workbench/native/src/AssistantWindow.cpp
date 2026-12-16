// The Assistant: its layout, the conversation and the agent's protocol (the parts: AssistantWindowImpl.hpp).
#include "AssistantWindow.hpp"
#include "AssistantWindowImpl.hpp"

#include "dynsyslab_resource.h"

namespace dsl::compute {

std::wstring dollars(double v) { wchar_t s[32]; swprintf_s(s, v > 0 && v < 0.1 ? L"$%.4f" : L"$%.2f", v); return s; }
std::wstring thousands(double v) {
    wchar_t s[32];
    swprintf_s(s, v >= 1e6 ? L"%.1fM" : v >= 1000 ? L"%.1fk" : L"%.0f", v >= 1e6 ? v / 1e6 : v >= 1000 ? v / 1000 : v);
    return s;
}

namespace {
constexpr wchar_t kClass[] = L"DynSysLabAssistant";
std::unique_ptr<AssistantWindow> instanceWindow;
}  // namespace

void AssistantWindow::open(HWND parent, int controlId, bool startsAgent, std::function<void(const std::filesystem::path&)> openArchive) {
    startsAgent_ = startsAgent;
    openArchive_ = std::move(openArchive);
    CreateWindowExW(0, kClass, L"DynSysLab Assistant", WS_CHILD | WS_CLIPCHILDREN, 0, 0, 980, 860, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(controlId)), GetModuleHandleW(nullptr), this);
}

void AssistantWindow::create() {
    body_ = CreateFontW(-px(15), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
    small_ = CreateFontW(-px(13), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
    transcript_.create(window, kTranscriptId);
    keyLabel_ = makeLabel(window, L"Anthropic API key (Console > Settings > API keys):", small_);
    key_ = makeEdit(window, kKeyId, L"", body_);
    SetWindowLongPtrW(key_, GWL_STYLE, GetWindowLongPtrW(key_, GWL_STYLE) | ES_PASSWORD);
    SendMessageW(key_, EM_SETPASSWORDCHAR, L'\x25CF', 0);
    workspaceLabel_ = makeLabel(window, L"Workspace ID, only for an organization-level key (wrkspc_...):", small_);
    workspace_ = makeEdit(window, kWorkspaceId, L"", body_);
    save_ = makeCheck(window, kSaveId, L"Save in Windows Credential Manager", small_, true);
    connect_ = makeButton(window, kConnectId, L"Connect", body_);
    createBar();
    showSetup(false);
    CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);   // for the speech voice; already initialised is fine
    if (startsAgent_) startAgent();
}

void AssistantWindow::showSetup(bool show) {
    setup_ = show;
    for (HWND h : {keyLabel_, key_, workspaceLabel_, workspace_, save_, connect_}) ShowWindow(h, show ? SW_SHOW : SW_HIDE);
    layout();
}

void AssistantWindow::layout() {
    if (!input_) return;
    RECT r{}; GetClientRect(window, &r);
    const int w = r.right, h = r.bottom, m = px(12), header = px(kHeader);
    const int textHeight = inputHeight(std::max(px(100), w - 2 * m - px(152)));
    const int boxHeight = std::max(px(44), textHeight + px(18));
    const int boxTop = h - px(kBottom) - boxHeight;
    layoutBar(w, boxTop, boxHeight);
    activityRect_ = RECT{m, boxTop - px(kActivity), w - m, boxTop - px(3)};
    int top = header;
    if (setup_) {
        const int rowH = px(28), labelH = px(18);
        int y = header + m;
        MoveWindow(keyLabel_, m, y, w - 2 * m, labelH, TRUE); y += labelH;
        MoveWindow(key_, m, y, w - 2 * m, rowH, TRUE); y += rowH + px(6);
        MoveWindow(workspaceLabel_, m, y, w - 2 * m, labelH, TRUE); y += labelH;
        MoveWindow(workspace_, m, y, w / 2, rowH, TRUE);
        MoveWindow(save_, m + w / 2 + m, y, px(280), rowH, TRUE); y += rowH + px(6);
        MoveWindow(connect_, m, y, px(86), rowH, TRUE); y += rowH + m;
        top = y;
    }
    MoveWindow(transcript_.handle(), 0, top, w, std::max(0, boxTop - px(kActivity) - top), TRUE);
    InvalidateRect(window, nullptr, TRUE);
}

void AssistantWindow::paint(HDC target) {
    RECT r{}; GetClientRect(window, &r);
    HDC dc = CreateCompatibleDC(target);
    HBITMAP buffer = CreateCompatibleBitmap(target, std::max(1L, r.right), std::max(1L, r.bottom));
    HGDIOBJ oldBitmap = SelectObject(dc, buffer);
    FillRect(dc, &r, GetSysColorBrush(COLOR_WINDOW));
    RECT band{0, 0, r.right, px(kHeader)};
    HBRUSH fill = CreateSolidBrush(RGB(243, 245, 248)); FillRect(dc, &band, fill); DeleteObject(fill);
    SetBkMode(dc, TRANSPARENT);
    const int m = px(14);
    HGDIOBJ old = SelectObject(dc, body_);
    SetTextColor(dc, RGB(31, 35, 40));
    RECT title{m, px(8), r.right - px(60), px(30)};
    DrawTextW(dc, admin_ ? L"DynSysLab Assistant  -  Admin" : L"DynSysLab Assistant", -1, &title, DT_LEFT | DT_SINGLELINE);
    SelectObject(dc, small_);
    SetTextColor(dc, RGB(110, 116, 126));
    RECT status{m, px(31), r.right - px(60), px(52)};
    DrawTextW(dc, status_.c_str(), -1, &status, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS);
    RECT line = activityRect_;
    DrawTextW(dc, activity_.c_str(), -1, &line, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
    HPEN border = CreatePen(PS_SOLID, 1, RGB(200, 204, 212));
    HGDIOBJ pen = SelectObject(dc, border), brush = SelectObject(dc, GetStockObject(WHITE_BRUSH));
    RoundRect(dc, box_.left, box_.top, box_.right, box_.bottom, px(16), px(16));
    SelectObject(dc, pen); SelectObject(dc, brush); DeleteObject(border);
    SelectObject(dc, old);
    BitBlt(target, 0, 0, r.right, r.bottom, dc, 0, 0, SRCCOPY);
    SelectObject(dc, oldBitmap); DeleteObject(buffer); DeleteDC(dc);
}

void AssistantWindow::refresh() {
    RECT r{0, 0, 10000, px(kHeader)}; InvalidateRect(window, &r, FALSE);
    if (!busy_) { KillTimer(window, kTick); showActivity(L""); }
    updateLabels();
}

void AssistantWindow::showActivity(const std::wstring& line) {
    if (line == activity_) return;
    activity_ = line;
    InvalidateRect(window, &activityRect_, FALSE);
}

void AssistantWindow::working() {
    if (busy_) return;
    busy_ = true; doing_.clear(); started_ = GetTickCount64(); SetTimer(window, kTick, 250, nullptr); tick();
    refresh();
}

void AssistantWindow::tick() {
    static const wchar_t* spin[] = {L"\x2736", L"\x2738", L"\x2739", L"\x273A", L"\x2739", L"\x2737"};
    const auto seconds = (GetTickCount64() - started_) / 1000;
    showActivity(std::wstring(spin[frame_++ % 6]) + L"  " + (doing_.empty() ? std::wstring(L"Thinking...") : doing_)
                 + L"   (" + std::to_wstring(seconds) + L" s, Esc stops)");
}

void AssistantWindow::newChat() {
    context_ = contextTokens_ = 0;
    agent_.send("{\"type\":\"new_session\"}");
    transcript_.clear(); session_ = last_ = 0; refresh();
}

void AssistantWindow::handle(const std::string& line) {
    json::Value item;
    try { item = json::parse(line); } catch (const std::exception&) { return; }
    const auto type = item.at("type").string();
    using K = AssistantEntry::Kind;
    const auto text = [&](const char* key) { return wide(item.at(key).string()); };
    // The agent can start working on its own (a background command finished, or a request sent while it was busy).
    if (type == "tool" || type == "usage") working();
    if (type == "ready") {
        ready_ = true; budget_ = item.at("budget_usd").number(budget_);
        workspaceFolder_ = text("workspace");
        status_ = L"Connected  ·  " + text("model") + L"  ·  pipeline " + text("pipeline")
                + (item.at("verified").boolean(true) ? L" (verified)" : L" (MODIFIED)");
        showSetup(false);
    } else if (type == "setup") {
        setupReason_ = text("reason");
        status_ = L"Needs an API key: " + setupReason_;
        transcript_.add({K::notice, L"Enter your Anthropic API key above (" + setupReason_ + L"). It is checked for free before anything is billed.", {}});
        showSetup(true);
    } else if (type == "context") {
        context_ = item.at("percent").number(); contextTokens_ = item.at("tokens").number(); contextMax_ = item.at("max").number();
    } else if (type == "text") { say(text("text")); doing_.clear(); transcript_.add({K::assistant, text("text"), {}}); }
    else if (type == "tool") {   // shown on the activity line, kept in the transcript file
        auto detail = text("detail");
        std::replace(detail.begin(), detail.end(), L'\n', L' ');
        doing_ = text("name") + (detail.empty() ? L"" : L"   " + detail);
        tick();
    } else if (type == "settings") {
        modelName_ = item.at("model").string(); effortName_ = item.at("effort").string();
        budget_ = item.at("budget_usd").number(budget_); creditTotal_ = item.at("credits_usd").number();
        total_ = item.at("total_usd").number(); session_ = item.at("session_usd").number(session_);
        transcripts_ = text("transcripts");
        monthSpent_ = item.at("month_usd").number(); monthLimit_ = item.at("month_limit_usd").number(); remaining_ = item.at("remaining_usd").number();
        adminAvailable_ = item.at("admin_available").boolean(false); admin_ = item.at("admin").boolean(false);
        auto_ = item.at("auto").boolean(false);
        sessions_.clear();
        for (const auto& entry : item.at("history").array())
            sessions_.push_back({entry.at("id").string(), wide(entry.at("date").string()) + L"   " + wide(entry.at("title").string())});
    } else if (type == "image") transcript_.add({K::image, {}, std::filesystem::path(text("path"))});
    else if (type == "open_viewer") { openArchive_(std::filesystem::path(text("path"))); transcript_.add({K::notice, L"Opened in the Viewer: " + text("path"), {}}); }
    else if (type == "permission") {
        const std::wstring question = L"The agent wants to use " + text("tool") + L":\n\n" + text("detail") + L"\n\nAllow it?";
        const bool allow = MessageBoxW(window, question.c_str(), L"DynSysLab Assistant", MB_YESNO | MB_ICONQUESTION) == IDYES;
        agent_.send("{\"type\":\"permission_reply\",\"id\":" + std::to_string(int(item.at("id").number())) + ",\"allow\":" + (allow ? "true" : "false") + "}");
        if (!allow) transcript_.add({K::tool, L"✖  declined " + text("tool"), {}});
    } else if (type == "turn_end") {
        busy_ = false;
        last_ = item.at("turn_usd").number(); session_ = item.at("session_usd").number(session_); budget_ = item.at("budget_usd").number(budget_);
        transcript_.add({K::cost, L"This request " + dollars(last_) + L"   ·   session " + dollars(session_)
                                  + (budget_ > 0 ? L" of " + dollars(budget_) : L""), {}});
        const auto stopped = item.at("stopped").string();
        if (stopped == "budget") transcript_.add({K::error, L"The session reached its budget cap; nothing more is billed in this session.", {}});
        else if (stopped == "credits") transcript_.add({K::error, L"The API key's credit balance or spend limit is used up. Nothing more is billed.", {}});
        else if (stopped == "key") { transcript_.add({K::error, L"The API refused the key.", {}}); showSetup(true); }
    } else if (type == "notice") transcript_.add({K::notice, text("text"), {}});
    else if (type == "error") transcript_.add({K::error, text("text"), {}});
    refresh();
}

void AssistantWindow::sendMessage() {
    const auto request = utf8Text(input_);
    if (!ready_ || request.find_first_not_of(" \t\r\n") == std::string::npos) return;
    transcript_.add({AssistantEntry::Kind::user, windowText(input_), {}});
    agent_.send("{\"type\":\"message\",\"text\":\"" + jsonEscape(request) + "\"}");
    SetWindowTextW(input_, L"");
    layout();
    working();   // while it is already working the agent takes this up between its steps
}

void AssistantWindow::connect() {
    const auto key = utf8Text(key_), workspace = utf8Text(workspace_);
    if (key.find_first_not_of(" \t") == std::string::npos) return;
    agent_.send("{\"type\":\"set_key\",\"key\":\"" + jsonEscape(key) + "\",\"workspace\":\"" + jsonEscape(workspace) + "\",\"save\":"
                + (checked(save_) ? "true" : "false") + "}");
    SetWindowTextW(key_, L"");   // the key is not kept in the window
    status_ = L"Checking the key...";
    refresh();
}

LRESULT CALLBACK AssistantWindow::inputHook(HWND edit, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<AssistantWindow*>(GetWindowLongPtrW(edit, GWLP_USERDATA));
    if (message == WM_PASTE && self->pasteImage()) return 0;
    if (message == WM_KEYDOWN && wparam == 'M' && (GetKeyState(VK_CONTROL) & 0x8000) && (GetKeyState(VK_SHIFT) & 0x8000)) {
        self->modeMenu(); return 0;
    }
    if (message == WM_KEYDOWN && wparam == VK_ESCAPE) { self->stopAnswer(); return 0; }
    if (message == WM_KEYDOWN && wparam == VK_RETURN && !(GetKeyState(VK_SHIFT) & 0x8000)) { self->sendMessage(); return 0; }
    if (message == WM_CHAR && ((wparam == L'\r' && !(GetKeyState(VK_SHIFT) & 0x8000)) || wparam == VK_ESCAPE)) return 0;
    if (message == WM_ERASEBKGND) return 1;   // paintInput fills the box
    if (message == WM_PAINT) { self->paintInput(); return 0; }
    // An edit control erases and draws its lines on the screen as it goes. While a message changes the text or the
    // selection it draws nothing; the result is then painted once.
    const bool changes = message == WM_CHAR || message == WM_KEYDOWN || message == WM_SETTEXT || message == WM_PASTE || message == WM_CUT
        || message == WM_CLEAR || message == WM_UNDO || message == EM_REPLACESEL || message == WM_LBUTTONDOWN || message == WM_LBUTTONDBLCLK
        || (message == WM_MOUSEMOVE && (wparam & MK_LBUTTON)) || message == WM_MOUSEWHEEL || message == WM_VSCROLL
        || message == WM_SETFOCUS || message == WM_KILLFOCUS || message == WM_IME_COMPOSITION || message == WM_IME_CHAR;
    if (!changes || !(GetWindowLongPtrW(edit, GWL_STYLE) & WS_VISIBLE))
        return CallWindowProcW(self->inputProcedure_, edit, message, wparam, lparam);
    CallWindowProcW(self->inputProcedure_, edit, WM_SETREDRAW, FALSE, 0);
    const LRESULT result = CallWindowProcW(self->inputProcedure_, edit, message, wparam, lparam);
    if (!IsWindow(edit)) return result;
    CallWindowProcW(self->inputProcedure_, edit, WM_SETREDRAW, TRUE, 0);
    InvalidateRect(edit, nullptr, FALSE);
    return result;
}

// The box is drawn off the screen, its hint included, and copied there in one step.
void AssistantWindow::paintInput() {
    PAINTSTRUCT ps;
    HDC target = BeginPaint(input_, &ps);
    RECT r{}; GetClientRect(input_, &r);
    HDC dc = CreateCompatibleDC(target);
    HBITMAP buffer = CreateCompatibleBitmap(target, std::max(1L, r.right), std::max(1L, r.bottom));
    HGDIOBJ oldBitmap = SelectObject(dc, buffer), oldFont = SelectObject(dc, body_);
    FillRect(dc, &r, GetSysColorBrush(COLOR_WINDOW));
    CallWindowProcW(inputProcedure_, input_, WM_PRINTCLIENT, reinterpret_cast<WPARAM>(dc), PRF_CLIENT);
    if (GetWindowTextLengthW(input_) == 0) {   // multiline edits have no cue banner of their own
        SetBkMode(dc, TRANSPARENT); SetTextColor(dc, RGB(150, 155, 164));
        RECT hint = r; hint.left += 4;
        SelectObject(dc, body_);
        DrawTextW(dc, L"Ask the DynSysLab Agent...", -1, &hint, DT_LEFT | DT_SINGLELINE);
    }
    BitBlt(target, 0, 0, r.right, r.bottom, dc, 0, 0, SRCCOPY);
    SelectObject(dc, oldFont); SelectObject(dc, oldBitmap); DeleteObject(buffer); DeleteDC(dc);
    EndPaint(input_, &ps);
}

LRESULT AssistantWindow::message(UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE: create(); return 0;
    case WM_SIZE: layout(); return 0;
    case WM_MOVE: if (usage_) ShowWindow(usage_, SW_HIDE); return 0;
    case WM_SHOWWINDOW:
        if (!wparam && usage_) ShowWindow(usage_, SW_HIDE);
        if (wparam && std::exchange(stopped_, false)) { agent_.stop(); startAgent(); }
        return 0;
    case WM_SETFOCUS: SetFocus(setup_ ? key_ : input_); return 0;
    case WM_ERASEBKGND: return 1;
    case WM_PAINT: { PAINTSTRUCT ps; HDC dc = BeginPaint(window, &ps); paint(dc); EndPaint(window, &ps); return 0; }
    case WM_CTLCOLORSTATIC: { SetBkMode(HDC(wparam), TRANSPARENT); return reinterpret_cast<LRESULT>(GetSysColorBrush(COLOR_WINDOW)); }
    case WM_DRAWITEM: drawButton(*reinterpret_cast<DRAWITEMSTRUCT*>(lparam)); return TRUE;
    case WM_COMMAND:
        switch (LOWORD(wparam)) {
        case kInputId:
            if (HIWORD(wparam) == EN_CHANGE) {   // grow or shrink with the text
                RECT text{}; GetWindowRect(input_, &text);
                // Only a change in height moves anything: resizing the box while typing makes the text flash.
                if (std::max(px(44), inputHeight(text.right - text.left) + px(18)) != box_.bottom - box_.top) layout();
                else updateLabels();
            }
            return 0;
        case kSendId: if (stopShown()) stopAnswer(); else sendMessage(); SetFocus(input_); return 0;
        case kConnectId: connect(); return 0;
        case kAttachId: attachImage(); return 0;
        case kMicId: dictate(); return 0;
        case kSpeakId: speakOn_ = !speakOn_; say(L""); updateLabels(); SetFocus(input_); return 0;
        case kModelId: modelMenu(); return 0;
        case kModeId: modeMenu(); return 0;
        case kRingId: toggleUsage(); return 0;
        case kMoreId: moreMenu(); return 0;
        }
        break;
    case kUpdated:
        updating_ = false;
        transcript_.add({wparam ? AssistantEntry::Kind::error : AssistantEntry::Kind::notice,
                         wparam ? L"The update failed. Close every DynSysLab app that runs from the installed folder, then try again."
                                : L"The latest pipeline release is installed.", {}});
        startAgent(); return 0;
    case WM_NOTIFY: {
        auto* header = reinterpret_cast<NMHDR*>(lparam);
        if (header->hwndFrom == tip_ && header->code == TTN_GETDISPINFOW) {
            auto* info = reinterpret_cast<NMTTDISPINFOW*>(lparam);
            tipText_ = tipFor(reinterpret_cast<HWND>(header->idFrom));
            info->lpszText = tipText_.data();
            return 0;
        }
        break;
    }
    case WM_TIMER: if (wparam == kTick) tick(); return 0;
    case kAgentLine:
        if (!lparam) {
            ready_ = busy_ = false; status_ = L"The agent stopped";
            transcript_.add({AssistantEntry::Kind::error, L"The agent stopped. Its log: %LOCALAPPDATA%\\DynSysLab\\agent\\assistant.log. "
                                                          L"Go to another tab and come back to start it again.", {}});
            stopped_ = true;
            refresh();
        } else {
            std::unique_ptr<std::string> line(reinterpret_cast<std::string*>(lparam));
            handle(*line);
        }
        return 0;
    case kMayClose:
        if (updating_) MessageBoxW(window, L"The pipeline is still installing.", L"DynSysLab Assistant", MB_OK);
        return !updating_;
    case WM_DESTROY:
        if (voice_) { voice_->Release(); voice_ = nullptr; }
        agent_.stop();
        for (HFONT font : {body_, small_, icons_}) if (font) DeleteObject(font);
        return 0;
    case WM_NCDESTROY: {
        LRESULT result = DefWindowProcW(window, message, wparam, lparam);
        instanceWindow.reset();   // deletes this
        return result;
    }
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

namespace {
LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_NCCREATE) {
        auto* self = static_cast<AssistantWindow*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    auto* self = reinterpret_cast<AssistantWindow*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}
}  // namespace

bool registerAssistantClasses(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = procedure; type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW); type.hbrBackground = GetSysColorBrush(COLOR_WINDOW); type.lpszClassName = kClass;
    type.hIcon = LoadIconW(instance, MAKEINTRESOURCEW(IDI_DYNSYSLAB_APP));
    return (RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS) && AssistantTranscript::registerClass(instance);
}

HWND createAssistantPane(HWND parent, int controlId, bool startAgent,
    std::function<void(const std::filesystem::path&)> openArchive) {
    instanceWindow = std::make_unique<AssistantWindow>();
    instanceWindow->open(parent, controlId, startAgent, std::move(openArchive));
    return instanceWindow ? instanceWindow->window : nullptr;
}

bool assistantMayClose(HWND pane) { return SendMessageW(pane, kMayClose, 0, 0) != 0; }

}  // namespace dsl::compute
