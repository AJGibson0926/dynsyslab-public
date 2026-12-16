#pragma once
// The Assistant window's class, shared by its parts: AssistantWindow.cpp (conversation and agent protocol), AssistantBar.cpp
// (the message box, bottom bar, menus, tooltips and usage popup) and AssistantDevices.cpp (clipboard images, voice, update).
#include "AssistantAgent.hpp"
#include "AssistantTranscript.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Model.hpp"

#include <objidl.h>
#include <gdiplus.h>
#include <shellapi.h>
#include <commctrl.h>
#include <sapi.h>
#include <windowsx.h>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace dsl::compute {

constexpr UINT kAgentLine = WM_APP + 20, kUpdated = WM_APP + 21, kMayClose = WM_APP + 22;
constexpr int kTranscriptId = 7001, kInputId = 7002, kSendId = 7003, kKeyId = 7005, kWorkspaceId = 7006, kSaveId = 7007,
              kConnectId = 7008, kCapId = 7011, kCreditsId = 7012, kMicId = 7016, kSpeakId = 7017, kMonthId = 7019,
              kAttachId = 7022, kModelId = 7023, kModeId = 7024, kRingId = 7025, kMoreId = 7026;
constexpr UINT_PTR kTick = 1;
constexpr int kHeader = 56, kActivity = 22, kBottom = 34;

std::wstring dollars(double v);
std::wstring thousands(double v);
// AssistantReader.cpp: saved conversations (<workspace>/transcripts/*.jsonl), shown as they appeared in the chat.
std::vector<std::pair<std::filesystem::path, std::wstring>> recentTranscripts(const std::filesystem::path& folder);
void readTranscript(const std::filesystem::path& file);

class AssistantWindow {
public:
    HWND window = nullptr;
    void open(HWND parent, int controlId, bool startsAgent, std::function<void(const std::filesystem::path&)> openArchive);
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);

private:
    std::function<void(const std::filesystem::path&)> openArchive_;
    bool startsAgent_ = true;
    bool stopped_ = false;   // the agent ended by itself; the next visit to the tab starts it again
    AssistantAgent agent_;
    AssistantTranscript transcript_;
    HFONT body_ = nullptr, small_ = nullptr, icons_ = nullptr;
    HWND input_ = nullptr, send_ = nullptr, mic_ = nullptr, speak_ = nullptr, attach_ = nullptr, model_ = nullptr, mode_ = nullptr,
         ring_ = nullptr, more_ = nullptr, hot_ = nullptr, tip_ = nullptr, usage_ = nullptr, cap_ = nullptr, month_ = nullptr,
         credits_ = nullptr;
    HWND key_ = nullptr, workspace_ = nullptr, save_ = nullptr, connect_ = nullptr, keyLabel_ = nullptr, workspaceLabel_ = nullptr;
    WNDPROC inputProcedure_ = nullptr;
    RECT box_{}, activityRect_{};
    std::wstring activity_;
    ISpVoice* voice_ = nullptr;
    std::wstring status_ = L"Starting the agent…", setupReason_, doing_, transcripts_, workspaceFolder_, tipText_;
    std::string modelName_ = "claude-opus-5-5", effortName_ = "high";
    std::vector<std::pair<std::string, std::wstring>> sessions_;
    bool busy_ = false, setup_ = false, ready_ = false, updating_ = false, auto_ = false, admin_ = false, adminAvailable_ = false,
         speakOn_ = false;
    double session_ = 0, last_ = 0, budget_ = 0, total_ = 0, creditTotal_ = 0, monthSpent_ = 0, monthLimit_ = 0, remaining_ = 0,
           context_ = 0, contextTokens_ = 0, contextMax_ = 0;
    ULONGLONG started_ = 0;
    int frame_ = 0;

    int px(int v) const { return MulDiv(v, int(GetDpiForWindow(window)), 96); }
    void sendSettings(const std::string& fields) { agent_.send("{\"type\":\"settings\"," + fields + "}"); }
    void create();
    void layout();
    void paint(HDC dc);
    void handle(const std::string& line);
    void sendMessage();
    void connect();
    void showSetup(bool show);
    void refresh();
    void tick();
    void working();
    void showActivity(const std::wstring& line);
    bool stopShown() const { return busy_ && GetWindowTextLengthW(input_) == 0; }
    static LRESULT CALLBACK hoverHook(HWND button, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR id, DWORD_PTR self);
    void stopAnswer() { if (busy_) agent_.send("{\"type\":\"interrupt\"}"); }
    void newChat();
    static LRESULT CALLBACK inputHook(HWND edit, UINT message, WPARAM wparam, LPARAM lparam);
    // AssistantBar.cpp
    void createBar();
    int inputHeight(int width);
    void layoutBar(int width, int top, int height);
    void paintInput();
    void drawButton(const DRAWITEMSTRUCT& item);
    std::wstring tipFor(HWND control) const;
    void modelMenu();
    void modeMenu();
    void moreMenu();
    void toggleUsage();
    void paintUsage(HDC dc);
    void commitLimits();
    void updateLabels();
    static LRESULT CALLBACK usageProcedure(HWND popup, UINT message, WPARAM wparam, LPARAM lparam);
    // AssistantDevices.cpp
    bool pasteImage();
    void attachImage();
    void dictate();
    void say(const std::wstring& text);
    void updatePipeline();
    void startAgent();
};

}  // namespace dsl::compute
