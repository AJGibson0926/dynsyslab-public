// The Assistant's devices: clipboard images and attachments, voice typing and reading aloud, the pipeline update.
#include "AssistantWindowImpl.hpp"

#include <commdlg.h>

#pragma comment(lib, "sapi.lib")
#pragma comment(lib, "ole32.lib")

namespace dsl::compute {

void AssistantWindow::startAgent() {
    std::wstring error;
    if (!agent_.start(window, kAgentLine, error)) {
        status_ = L"The agent could not start";
        transcript_.add({AssistantEntry::Kind::error, error, {}});
    } else {
        transcript_.add({AssistantEntry::Kind::notice, L"The Assistant runs the DynSysLab pipeline through the DynSysLab Agent, on your own API key. "
                                                       L"Paste images with Ctrl+V. Figures it makes appear here; click one to open it.", {}});
    }
    refresh();
}

// An image on the clipboard is saved in the workspace and referred to in the message; the agent reads it from there.
bool AssistantWindow::pasteImage() {
    if (workspaceFolder_.empty() || !IsClipboardFormatAvailable(CF_BITMAP) || !OpenClipboard(window)) return false;
    bool saved = false;
    std::filesystem::path file;
    if (const auto bitmap = static_cast<HBITMAP>(GetClipboardData(CF_BITMAP))) {
        const auto folder = std::filesystem::path(workspaceFolder_) / L"pasted";
        std::error_code ignored; std::filesystem::create_directories(folder, ignored);
        SYSTEMTIME t; GetLocalTime(&t);
        wchar_t name[64]; swprintf_s(name, L"%04u%02u%02u-%02u%02u%02u-%03u.png", t.wYear, t.wMonth, t.wDay, t.wHour, t.wMinute, t.wSecond, t.wMilliseconds);
        file = folder / name;
        const CLSID png{0x557cf406, 0x1a04, 0x11d3, {0x9a, 0x73, 0x00, 0x00, 0xf8, 0x1e, 0xf3, 0x2e}};
        std::unique_ptr<Gdiplus::Bitmap> image(Gdiplus::Bitmap::FromHBITMAP(bitmap, nullptr));
        saved = image && image->Save(file.c_str(), &png, nullptr) == Gdiplus::Ok;
    }
    CloseClipboard();
    if (!saved) return false;
    const std::wstring reference = L"[image: " + file.wstring() + L"] ";
    SendMessageW(input_, EM_REPLACESEL, TRUE, reinterpret_cast<LPARAM>(reference.c_str()));
    transcript_.add({AssistantEntry::Kind::image, {}, file});
    return true;
}

// Windows voice typing (Win+H) writes what is said into the message box.
void AssistantWindow::dictate() {
    SetFocus(input_);
    INPUT keys[4]{};
    for (auto& k : keys) k.type = INPUT_KEYBOARD;
    keys[0].ki.wVk = VK_LWIN; keys[1].ki.wVk = 'H';
    keys[2].ki.wVk = 'H'; keys[2].ki.dwFlags = KEYEVENTF_KEYUP;
    keys[3].ki.wVk = VK_LWIN; keys[3].ki.dwFlags = KEYEVENTF_KEYUP;
    SendInput(4, keys, sizeof(INPUT));
}

void AssistantWindow::say(const std::wstring& text) {
    if (!speakOn_) { if (voice_) voice_->Speak(L"", SPF_ASYNC | SPF_PURGEBEFORESPEAK, nullptr); return; }
    if (!voice_ && FAILED(CoCreateInstance(CLSID_SpVoice, nullptr, CLSCTX_ALL, IID_ISpVoice, reinterpret_cast<void**>(&voice_)))) return;
    voice_->Speak(text.c_str(), SPF_ASYNC | SPF_IS_NOT_XML, nullptr);
}

// The installer cannot replace a running dynsyslab-cli, which the agent keeps open: stop the agent, install, start it again.
void AssistantWindow::updatePipeline() {
    if (busy_ || updating_) return;
    const auto agent = AssistantAgent::locate();
    if (agent.empty()) return;
    updating_ = true; ready_ = false; status_ = L"Installing the latest pipeline release…";
    agent_.stop();
    transcript_.add({AssistantEntry::Kind::notice, L"Installing the latest pipeline release. Close other DynSysLab apps from the installed folder. "
                                                   L"Your workspace is not touched.", {}});
    refresh();
    std::thread([agent, target = window] {
        std::wstring command = L"\"" + agent.wstring() + L"\" --install-latest";
        STARTUPINFOW startup{sizeof(startup)}; PROCESS_INFORMATION info{};
        DWORD code = 1;
        if (CreateProcessW(nullptr, command.data(), nullptr, nullptr, FALSE, CREATE_NO_WINDOW, nullptr, nullptr, &startup, &info)) {
            WaitForSingleObject(info.hProcess, INFINITE); GetExitCodeProcess(info.hProcess, &code);
            CloseHandle(info.hProcess); CloseHandle(info.hThread);
        }
        PostMessageW(target, kUpdated, WPARAM(code), 0);
    }).detach();
}

// The + button: pick a file and refer to it in the message.
void AssistantWindow::attachImage() {
    wchar_t file[MAX_PATH]{};
    OPENFILENAMEW pick{sizeof(pick)};
    pick.hwndOwner = window; pick.lpstrFile = file; pick.nMaxFile = MAX_PATH;
    pick.lpstrFilter = L"Images and documents\0*.png;*.jpg;*.jpeg;*.pdf;*.md;*.txt;*.json;*.py\0All files\0*.*\0";
    pick.Flags = OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR;
    if (!GetOpenFileNameW(&pick)) return;
    const std::wstring reference = L"[file: " + std::wstring(file) + L"] ";
    SendMessageW(input_, EM_REPLACESEL, TRUE, reinterpret_cast<LPARAM>(reference.c_str()));
    SetFocus(input_);
}

}  // namespace dsl::compute
