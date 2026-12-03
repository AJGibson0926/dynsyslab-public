#pragma once
// The Assistant's backend: the DynSysLab Agent run as `DynSysLabAgent.exe --serve`, a child process that speaks one JSON object
// per line on stdin/stdout (tools/dynsyslab_agent/serve.py). Lines it writes are posted to a window as messages; the window owns
// the session (and the user's key never passes through here except once, when typed into the setup panel).
#include <windows.h>

#include <atomic>
#include <filesystem>
#include <string>
#include <thread>

namespace dsl::compute {

class AssistantAgent {
public:
    AssistantAgent() = default;
    AssistantAgent(const AssistantAgent&) = delete;
    AssistantAgent& operator=(const AssistantAgent&) = delete;
    ~AssistantAgent();

    // Where the agent is installed: DYNSYSLAB_AGENT, beside the workbench (agent\DynSysLabAgent\), the user's install, or a
    // development checkout's dist\agent\DynSysLabAgent\. Empty when none is found.
    static std::filesystem::path locate();

    // Start the agent; each line it prints is posted to `window` as `message` with lParam = new std::string (the window deletes
    // it), and lParam = 0 when the agent exits.
    bool start(HWND window, UINT message, std::wstring& error);
    void send(const std::string& line);
    void stop();
    bool running() const { return running_; }

private:
    HANDLE process_ = nullptr, input_ = nullptr, output_ = nullptr;
    std::thread reader_;
    std::atomic_bool running_{false};
};

}  // namespace dsl::compute
