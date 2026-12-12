#pragma once
// The Assistant's conversation, shown in a WebView2 control (assistant/transcript.html): the user's requests, the agent's
// answers as Markdown with LaTeX typeset by KaTeX, figures (a click opens the file) and the cost of each request.
// KaTeX (https://katex.org) and marked (https://marked.js.org) are bundled with the release; no network is used.
#include <windows.h>

#include <wrl.h>
#include <WebView2.h>

#include <filesystem>
#include <string>
#include <vector>

namespace dsl::compute {

struct AssistantEntry {
    enum class Kind { user, assistant, tool, image, notice, error, cost };
    Kind kind{Kind::assistant};
    std::wstring text;
    std::filesystem::path image;
};

class AssistantTranscript {
public:
    static bool registerClass(HINSTANCE instance);
    HWND create(HWND parent, int id);
    HWND handle() const { return window_; }
    void add(AssistantEntry entry);
    void clear();
    void showStart();   // for reading a finished conversation from its beginning

private:
    HWND window_ = nullptr;
    Microsoft::WRL::ComPtr<ICoreWebView2Controller> controller_;
    Microsoft::WRL::ComPtr<ICoreWebView2> view_;
    std::vector<std::wstring> pending_;   // messages waiting for the page to load
    bool loaded_ = false;
    std::wstring problem_;
    void start();
    void post(const std::wstring& message);
    void resize();
    LRESULT message(UINT message, WPARAM wparam, LPARAM lparam);
    static LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam);
};

}  // namespace dsl::compute
