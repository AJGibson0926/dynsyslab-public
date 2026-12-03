#include "AssistantAgent.hpp"

#include <cstdlib>
#include <vector>

namespace dsl::compute {
namespace fs = std::filesystem;
namespace {

fs::path executableFolder() {
    std::wstring path(MAX_PATH, L'\0');
    const DWORD size = GetModuleFileNameW(nullptr, path.data(), DWORD(path.size()));
    path.resize(size);
    return fs::path(path).parent_path();
}

std::wstring environment(const wchar_t* name) {
    wchar_t* value = nullptr; std::size_t size = 0;
    if (_wdupenv_s(&value, &size, name) != 0 || !value) return {};
    std::wstring out(value); free(value); return out;
}

}  // namespace

fs::path AssistantAgent::locate() {
    std::vector<fs::path> candidates;
    if (const auto explicitPath = environment(L"DYNSYSLAB_AGENT"); !explicitPath.empty()) candidates.emplace_back(explicitPath);
    const auto here = executableFolder();
    const fs::path relative = fs::path(L"agent") / L"DynSysLabAgent" / L"DynSysLabAgent.exe";
    candidates.push_back(here / relative);
    candidates.push_back(here.parent_path() / relative);
    if (const auto local = environment(L"LOCALAPPDATA"); !local.empty()) {
        candidates.push_back(fs::path(local) / L"Programs" / L"DynSysLab" / relative);
        candidates.push_back(fs::path(local) / L"Programs" / L"DynSysLabAgent" / L"DynSysLabAgent.exe");
    }
    for (auto folder = here; !folder.empty() && folder != folder.root_path(); folder = folder.parent_path())   // a checkout's dist
        if (fs::exists(folder / L"dist" / relative.parent_path().parent_path() / L"DynSysLabAgent" / L"DynSysLabAgent.exe")) {
            candidates.push_back(folder / L"dist" / relative); break;
        }
    for (const auto& candidate : candidates) {
        std::error_code ignored;
        if (fs::is_regular_file(candidate, ignored)) return candidate;
    }
    return {};
}

bool AssistantAgent::start(HWND window, UINT message, std::wstring& error) {
    const auto agent = locate();
    if (agent.empty()) {
        error = L"The DynSysLab Agent is not installed. Set DYNSYSLAB_AGENT to DynSysLabAgent.exe, or put its folder in "
                L"agent\\DynSysLabAgent beside DynSysLab.exe (tools/dynsyslab_agent/README.md).";
        return false;
    }
    SECURITY_ATTRIBUTES inherit{sizeof(inherit), nullptr, TRUE};
    HANDLE childInput = nullptr, childOutput = nullptr;
    if (!CreatePipe(&childInput, &input_, &inherit, 0) || !CreatePipe(&output_, &childOutput, &inherit, 0)) {
        error = L"Could not create the pipes to the agent."; return false;
    }
    SetHandleInformation(input_, HANDLE_FLAG_INHERIT, 0);
    SetHandleInformation(output_, HANDLE_FLAG_INHERIT, 0);
    // The agent's diagnostics go to a log beside its state, not to the window.
    fs::path log = fs::path(environment(L"LOCALAPPDATA")) / L"DynSysLab" / L"agent";
    std::error_code ignored; fs::create_directories(log, ignored);
    log /= L"assistant.log";
    HANDLE logFile = CreateFileW(log.c_str(), GENERIC_WRITE, FILE_SHARE_READ, &inherit, CREATE_ALWAYS, FILE_ATTRIBUTE_NORMAL, nullptr);
    STARTUPINFOW startup{sizeof(startup)};
    startup.dwFlags = STARTF_USESTDHANDLES;
    startup.hStdInput = childInput; startup.hStdOutput = childOutput;
    startup.hStdError = logFile != INVALID_HANDLE_VALUE ? logFile : childOutput;
    std::wstring command = L"\"" + agent.wstring() + L"\" --serve";
    PROCESS_INFORMATION info{};
    const BOOL ok = CreateProcessW(nullptr, command.data(), nullptr, nullptr, TRUE, CREATE_NO_WINDOW, nullptr,
                                   agent.parent_path().c_str(), &startup, &info);
    CloseHandle(childInput); CloseHandle(childOutput);
    if (logFile != INVALID_HANDLE_VALUE) CloseHandle(logFile);
    if (!ok) { error = L"Could not start " + agent.wstring(); return false; }
    CloseHandle(info.hThread);
    process_ = info.hProcess;
    running_ = true;
    reader_ = std::thread([this, window, message] {
        std::string pending; char buffer[4096]; DWORD read = 0;
        while (ReadFile(output_, buffer, sizeof buffer, &read, nullptr) && read > 0) {
            pending.append(buffer, read);
            for (std::size_t end; (end = pending.find('\n')) != std::string::npos;) {
                auto line = pending.substr(0, end);
                pending.erase(0, end + 1);
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (!line.empty()) PostMessageW(window, message, 0, reinterpret_cast<LPARAM>(new std::string(std::move(line))));
            }
        }
        running_ = false;
        PostMessageW(window, message, 0, 0);
    });
    return true;
}

void AssistantAgent::send(const std::string& line) {
    if (!running_ || !input_) return;
    const std::string text = line + "\n";
    DWORD written = 0;
    WriteFile(input_, text.data(), DWORD(text.size()), &written, nullptr);
}

void AssistantAgent::stop() {
    if (input_) { CloseHandle(input_); input_ = nullptr; }   // end of input: the agent finishes and exits
    if (process_) {
        if (WaitForSingleObject(process_, 3000) == WAIT_TIMEOUT) TerminateProcess(process_, 1);
        CloseHandle(process_); process_ = nullptr;
    }
    if (reader_.joinable()) reader_.join();
    if (output_) { CloseHandle(output_); output_ = nullptr; }
    running_ = false;
}

AssistantAgent::~AssistantAgent() { stop(); }

}  // namespace dsl::compute
