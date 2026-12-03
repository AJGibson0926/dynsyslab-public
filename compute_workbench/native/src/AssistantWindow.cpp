#include "AssistantWindow.hpp"

#include "AssistantAgent.hpp"
#include "AssistantTranscript.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include "dynsyslab_resource.h"

#include <objidl.h>
#include <gdiplus.h>
#include <shellapi.h>
#include <commctrl.h>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <string>

namespace dsl::compute {
namespace {
constexpr wchar_t kClass[] = L"DynSysLabAssistant";
constexpr UINT kAgentLine = WM_APP + 20;
constexpr int kTranscriptId = 7001, kInputId = 7002, kSendId = 7003, kStopId = 7004, kKeyId = 7005, kWorkspaceId = 7006,
              kSaveId = 7007, kConnectId = 7008;

std::wstring dollars(double v) { wchar_t s[32]; swprintf_s(s, v < 0.1 ? L"$%.4f" : L"$%.2f", v); return s; }
std::wstring thousands(double v) { wchar_t s[32]; swprintf_s(s, v >= 1000 ? L"%.1fk" : L"%.0f", v >= 1000 ? v / 1000 : v); return s; }

class AssistantWindow {
public:
    HWND window = nullptr;
    void open(HINSTANCE instance) {
        window = CreateWindowExW(0, kClass, L"DynSysLab Assistant", WS_OVERLAPPEDWINDOW, CW_USEDEFAULT, CW_USEDEFAULT, 980, 860,
                                 nullptr, nullptr, instance, this);
        ShowWindow(window, SW_SHOW);
    }
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);

private:
    AssistantAgent agent_;
    AssistantTranscript transcript_;
    HFONT body_ = nullptr, small_ = nullptr;
    HWND input_ = nullptr, send_ = nullptr, stop_ = nullptr, key_ = nullptr, workspace_ = nullptr, save_ = nullptr, connect_ = nullptr,
         keyLabel_ = nullptr, workspaceLabel_ = nullptr;
    std::wstring status_ = L"Starting the agent…", setupReason_;
    bool busy_ = false, setup_ = false, ready_ = false;
    double session_ = 0, last_ = 0, budget_ = 0, tokensIn_ = 0, tokensOut_ = 0;
    WNDPROC inputProcedure_ = nullptr;

    int px(int v) const { return MulDiv(v, int(GetDpiForWindow(window)), 96); }
    void create();
    void layout();
    void paintHeader(HDC dc);
    void handle(const std::string& line);
    void sendMessage();
    void connect();
    void showSetup(bool show);
    void refresh() { RECT r{0, 0, 10000, px(64)}; InvalidateRect(window, &r, TRUE); EnableWindow(send_, ready_ && !busy_); EnableWindow(stop_, busy_); }
    void openViewer(const std::wstring& path);
    static LRESULT CALLBACK inputHook(HWND edit, UINT message, WPARAM wparam, LPARAM lparam);
};

std::unique_ptr<AssistantWindow> instanceWindow;

void AssistantWindow::create() {
    body_ = CreateFontW(-px(15), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
    small_ = CreateFontW(-px(13), 0, 0, 0, FW_NORMAL, FALSE, FALSE, FALSE, DEFAULT_CHARSET, 0, 0, CLEARTYPE_QUALITY, 0, L"Segoe UI");
    transcript_.create(window, kTranscriptId);
    input_ = makeEdit(window, kInputId, L"", body_, true);
    SetWindowLongPtrW(input_, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(this));
    inputProcedure_ = reinterpret_cast<WNDPROC>(SetWindowLongPtrW(input_, GWLP_WNDPROC, reinterpret_cast<LONG_PTR>(inputHook)));
    SendMessageW(input_, EM_SETCUEBANNER, TRUE, reinterpret_cast<LPARAM>(L"Ask the DynSysLab Agent…  (Enter sends, Shift+Enter starts a new line)"));
    send_ = makeButton(window, kSendId, L"Send", body_);
    stop_ = makeButton(window, kStopId, L"Stop", body_);
    keyLabel_ = makeLabel(window, L"Anthropic API key (Console > Settings > API keys):", small_);
    key_ = makeEdit(window, kKeyId, L"", body_);
    SetWindowLongPtrW(key_, GWL_STYLE, GetWindowLongPtrW(key_, GWL_STYLE) | ES_PASSWORD);
    SendMessageW(key_, EM_SETPASSWORDCHAR, L'●', 0);
    workspaceLabel_ = makeLabel(window, L"Workspace ID, only for an organization-level key (wrkspc_...):", small_);
    workspace_ = makeEdit(window, kWorkspaceId, L"", body_);
    save_ = makeCheck(window, kSaveId, L"Save in Windows Credential Manager", small_, true);
    connect_ = makeButton(window, kConnectId, L"Connect", body_);
    showSetup(false);
    std::wstring error;
    if (!agent_.start(window, kAgentLine, error)) {
        status_ = L"The agent could not start";
        transcript_.add({AssistantEntry::Kind::error, error, {}});
    } else {
        transcript_.add({AssistantEntry::Kind::notice, L"The Assistant runs the DynSysLab pipeline through the DynSysLab Agent, on your own API key. "
                                                       L"Figures it makes appear here; click one to open it.", {}});
    }
    refresh();
}

void AssistantWindow::showSetup(bool show) {
    setup_ = show;
    for (HWND h : {keyLabel_, key_, workspaceLabel_, workspace_, save_, connect_}) ShowWindow(h, show ? SW_SHOW : SW_HIDE);
    layout();
}

void AssistantWindow::layout() {
    RECT r{}; GetClientRect(window, &r);
    const int w = r.right, h = r.bottom, m = px(12), header = px(64), button = px(86), inputH = px(84);
    int bottom = h - m - inputH;
    if (setup_) {
        const int rowH = px(28), labelH = px(18);
        int y = header + m;
        MoveWindow(keyLabel_, m, y, w - 2 * m, labelH, TRUE); y += labelH;
        MoveWindow(key_, m, y, w - 2 * m, rowH, TRUE); y += rowH + px(6);
        MoveWindow(workspaceLabel_, m, y, w - 2 * m, labelH, TRUE); y += labelH;
        MoveWindow(workspace_, m, y, w / 2, rowH, TRUE);
        MoveWindow(save_, m + w / 2 + m, y, px(280), rowH, TRUE); y += rowH + px(6);
        MoveWindow(connect_, m, y, button, rowH, TRUE); y += rowH + m;
        MoveWindow(transcript_.handle(), 0, y, w, std::max(0, bottom - m - y), TRUE);
    } else {
        MoveWindow(transcript_.handle(), 0, header, w, std::max(0, bottom - m - header), TRUE);
    }
    MoveWindow(input_, m, bottom, w - 3 * m - button, inputH, TRUE);
    MoveWindow(send_, w - m - button, bottom, button, inputH / 2 - px(3), TRUE);
    MoveWindow(stop_, w - m - button, bottom + inputH / 2 + px(3), button, inputH / 2 - px(3), TRUE);
}

void AssistantWindow::paintHeader(HDC dc) {
    RECT r{}; GetClientRect(window, &r);
    RECT band{0, 0, r.right, px(64)};
    HBRUSH fill = CreateSolidBrush(RGB(243, 245, 248)); FillRect(dc, &band, fill); DeleteObject(fill);
    SetBkMode(dc, TRANSPARENT);
    const int m = px(14);
    HGDIOBJ old = SelectObject(dc, body_);
    SetTextColor(dc, RGB(31, 35, 40));
    RECT title{m, px(8), r.right / 2, px(32)};
    DrawTextW(dc, L"DynSysLab Assistant", -1, &title, DT_LEFT | DT_SINGLELINE);
    SelectObject(dc, small_);
    SetTextColor(dc, RGB(110, 116, 126));
    RECT status{m, px(34), r.right / 2, px(58)};
    const std::wstring state = busy_ ? L"Working…  " + status_ : status_;
    DrawTextW(dc, state.c_str(), -1, &status, DT_LEFT | DT_SINGLELINE | DT_END_ELLIPSIS);
    // The cost meter: the session against its cap, the last request, and the request in progress.
    SelectObject(dc, body_);
    SetTextColor(dc, session_ > 0.8 * budget_ && budget_ > 0 ? RGB(176, 32, 40) : RGB(31, 35, 40));
    const std::wstring spent = L"Session " + dollars(session_) + (budget_ > 0 ? L" of " + dollars(budget_) : L"");
    RECT right{r.right / 2, px(8), r.right - m, px(32)};
    DrawTextW(dc, spent.c_str(), -1, &right, DT_RIGHT | DT_SINGLELINE);
    SelectObject(dc, small_);
    SetTextColor(dc, RGB(110, 116, 126));
    const std::wstring detail = L"Last request " + dollars(last_) + L"   ·   this request: " + thousands(tokensIn_) + L" in, "
                              + thousands(tokensOut_) + L" out tokens";
    RECT lower{r.right / 2 - px(120), px(34), r.right - m, px(58)};
    DrawTextW(dc, detail.c_str(), -1, &lower, DT_RIGHT | DT_SINGLELINE);
    if (budget_ > 0) {   // a thin bar: the share of the session's cap spent
        RECT track{r.right - m - px(220), px(58), r.right - m, px(61)};
        HBRUSH back = CreateSolidBrush(RGB(222, 226, 232)); FillRect(dc, &track, back); DeleteObject(back);
        RECT used = track; used.right = used.left + LONG(double(track.right - track.left) * std::min(1.0, session_ / budget_));
        HBRUSH bar = CreateSolidBrush(session_ > 0.8 * budget_ ? RGB(176, 32, 40) : RGB(31, 95, 191)); FillRect(dc, &used, bar); DeleteObject(bar);
    }
    SelectObject(dc, old);
}

void AssistantWindow::openViewer(const std::wstring& path) {
    wchar_t self[MAX_PATH]{}; GetModuleFileNameW(nullptr, self, MAX_PATH);
    const auto viewer = std::filesystem::path(self).parent_path() / L"DynSysLabViewer.exe";
    const std::wstring arguments = L"--archive-focus \"" + path + L"\"";
    ShellExecuteW(window, L"open", viewer.c_str(), arguments.c_str(), viewer.parent_path().c_str(), SW_SHOWNORMAL);
}

void AssistantWindow::handle(const std::string& line) {
    json::Value item;
    try { item = json::parse(line); } catch (const std::exception&) { return; }
    const auto type = item.at("type").string();
    using K = AssistantEntry::Kind;
    const auto text = [&](const char* key) { return wide(item.at(key).string()); };
    if (type == "ready") {
        ready_ = true; budget_ = item.at("budget_usd").number(budget_);
        status_ = L"Connected  ·  " + text("model") + L"  ·  pipeline " + text("pipeline")
                + (item.at("verified").boolean(true) ? L" (verified)" : L" (MODIFIED)");
        showSetup(false);
    } else if (type == "setup") {
        setupReason_ = text("reason");
        status_ = L"Needs an API key: " + setupReason_;
        transcript_.add({K::notice, L"Enter your Anthropic API key above (" + setupReason_ + L"). It is checked for free before anything is billed.", {}});
        showSetup(true);
    } else if (type == "text") transcript_.add({K::assistant, text("text"), {}});
    else if (type == "tool") {
        const auto detail = text("detail");
        transcript_.add({K::tool, L"⚙  " + text("name") + (detail.empty() ? L"" : L"   " + detail), {}});
    } else if (type == "image") transcript_.add({K::image, {}, std::filesystem::path(text("path"))});
    else if (type == "open_viewer") { openViewer(text("path")); transcript_.add({K::notice, L"Opened in the Viewer: " + text("path"), {}}); }
    else if (type == "permission") {
        const std::wstring question = L"The agent wants to use " + text("tool") + L":\n\n" + text("detail") + L"\n\nAllow it?";
        const bool allow = MessageBoxW(window, question.c_str(), L"DynSysLab Assistant", MB_YESNO | MB_ICONQUESTION) == IDYES;
        agent_.send("{\"type\":\"permission_reply\",\"id\":" + std::to_string(int(item.at("id").number())) + ",\"allow\":" + (allow ? "true" : "false") + "}");
        transcript_.add({K::tool, (allow ? L"✔  allowed " : L"✖  declined ") + text("tool"), {}});
    } else if (type == "usage") {
        tokensIn_ += item.at("input_tokens").number() + item.at("cache_read_tokens").number() + item.at("cache_write_tokens").number();
        tokensOut_ += item.at("output_tokens").number();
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
    if (!ready_ || busy_ || request.find_first_not_of(" \t\r\n") == std::string::npos) return;
    transcript_.add({AssistantEntry::Kind::user, windowText(input_), {}});
    agent_.send("{\"type\":\"message\",\"text\":\"" + jsonEscape(request) + "\"}");
    SetWindowTextW(input_, L"");
    busy_ = true; tokensIn_ = tokensOut_ = 0;
    refresh();
}

void AssistantWindow::connect() {
    const auto key = utf8Text(key_), workspace = utf8Text(workspace_);
    if (key.find_first_not_of(" \t") == std::string::npos) return;
    agent_.send("{\"type\":\"set_key\",\"key\":\"" + jsonEscape(key) + "\",\"workspace\":\"" + jsonEscape(workspace) + "\",\"save\":"
                + (checked(save_) ? "true" : "false") + "}");
    SetWindowTextW(key_, L"");   // the key is not kept in the window
    status_ = L"Checking the key…";
    refresh();
}

LRESULT CALLBACK AssistantWindow::inputHook(HWND edit, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<AssistantWindow*>(GetWindowLongPtrW(edit, GWLP_USERDATA));
    if (message == WM_KEYDOWN && wparam == VK_RETURN && !(GetKeyState(VK_SHIFT) & 0x8000)) { self->sendMessage(); return 0; }
    if (message == WM_CHAR && wparam == L'\r' && !(GetKeyState(VK_SHIFT) & 0x8000)) return 0;
    return CallWindowProcW(self->inputProcedure_, edit, message, wparam, lparam);
}

LRESULT AssistantWindow::message(UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE: create(); return 0;
    case WM_SIZE: layout(); InvalidateRect(window, nullptr, TRUE); return 0;
    case WM_PAINT: { PAINTSTRUCT ps; HDC dc = BeginPaint(window, &ps); paintHeader(dc); EndPaint(window, &ps); return 0; }
    case WM_CTLCOLORSTATIC: { SetBkMode(HDC(wparam), TRANSPARENT); return reinterpret_cast<LRESULT>(GetSysColorBrush(COLOR_WINDOW)); }
    case WM_COMMAND:
        switch (LOWORD(wparam)) {
        case kSendId: sendMessage(); return 0;
        case kStopId: if (busy_) agent_.send("{\"type\":\"interrupt\"}"); return 0;
        case kConnectId: connect(); return 0;
        }
        break;
    case kAgentLine:
        if (!lparam) {
            ready_ = busy_ = false; status_ = L"The agent stopped";
            transcript_.add({AssistantEntry::Kind::error, L"The agent stopped. Its log: %LOCALAPPDATA%\\DynSysLab\\agent\\assistant.log. "
                                                          L"Close and reopen the Assistant to start again.", {}});
            refresh();
        } else {
            std::unique_ptr<std::string> line(reinterpret_cast<std::string*>(lparam));
            handle(*line);
        }
        return 0;
    case WM_CLOSE: agent_.stop(); DestroyWindow(window); return 0;
    case WM_DESTROY:
        if (body_) DeleteObject(body_);
        if (small_) DeleteObject(small_);
        return 0;
    case WM_NCDESTROY: {
        LRESULT result = DefWindowProcW(window, message, wparam, lparam);
        instanceWindow.reset();   // deletes this
        return result;
    }
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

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

void showAssistant(HINSTANCE instance) {
    if (instanceWindow && instanceWindow->window) {
        if (IsIconic(instanceWindow->window)) ShowWindow(instanceWindow->window, SW_RESTORE);
        SetForegroundWindow(instanceWindow->window);
        return;
    }
    instanceWindow = std::make_unique<AssistantWindow>();
    instanceWindow->open(instance);
}

}  // namespace dsl::compute
