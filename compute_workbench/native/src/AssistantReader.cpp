// Reading a saved conversation: the agent's transcript (<workspace>/transcripts/<time>.jsonl, one JSON object per line)
// shown in the same view as the chat, so math is typeset and figures appear where they did.
#include "AssistantWindowImpl.hpp"

#include "dynsyslab_resource.h"

#include <fstream>

namespace dsl::compute {
namespace {
namespace fs = std::filesystem;
constexpr wchar_t kClass[] = L"DynSysLabTranscriptReader";

struct Reader { AssistantTranscript view; };

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* reader = reinterpret_cast<Reader*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_SIZE && reader && reader->view.handle())
        MoveWindow(reader->view.handle(), 0, 0, LOWORD(lparam), HIWORD(lparam), TRUE);
    if (message == WM_NCDESTROY) {
        const LRESULT result = DefWindowProcW(window, message, wparam, lparam);
        delete reader;
        return result;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

// The files named "[image: path]" or "[file: path]" in a request.
std::vector<fs::path> pictures(const std::wstring& text) {
    std::vector<fs::path> out;
    for (const wchar_t* tag : {L"[image: ", L"[file: "})
        for (auto at = text.find(tag); at != std::wstring::npos; at = text.find(tag, at + 1)) {
            const auto start = at + wcslen(tag), end = text.find(L']', start);
            if (end == std::wstring::npos) break;
            const fs::path file = text.substr(start, end - start);
            const auto extension = file.extension().wstring();
            if (extension == L".png" || extension == L".jpg" || extension == L".jpeg" || extension == L".svg") out.push_back(file);
        }
    return out;
}

void load(const fs::path& file, AssistantTranscript& view) {
    using K = AssistantEntry::Kind;
    std::ifstream in(file, std::ios::binary);
    for (std::string line; std::getline(in, line);) {
        json::Value item;
        try { item = json::parse(line); } catch (const std::exception&) { continue; }
        const auto type = item.at("type").string();
        const auto text = [&](const char* key) { return wide(item.at(key).string()); };
        if (type == "user") {
            view.add({K::user, text("text"), {}});
            for (const auto& picture : pictures(text("text"))) view.add({K::image, {}, picture});
        } else if (type == "text") view.add({K::assistant, text("text"), {}});
        else if (type == "image") view.add({K::image, {}, fs::path(text("path"))});
        else if (type == "notice") view.add({K::notice, text("text"), {}});
        else if (type == "error") view.add({K::error, text("text"), {}});
        else if (type == "turn_end")
            view.add({K::cost, L"This request " + dollars(item.at("turn_usd").number()) + L"   session "
                                   + dollars(item.at("session_usd").number()), {}});
    }
    view.showStart();
}
}  // namespace

std::vector<std::pair<fs::path, std::wstring>> recentTranscripts(const fs::path& folder) {
    std::vector<fs::path> files;
    std::error_code ignored;
    for (const auto& entry : fs::directory_iterator(folder, ignored))
        if (entry.path().extension() == L".jsonl") files.push_back(entry.path());
    std::sort(files.rbegin(), files.rend());   // the names are their start times
    if (files.size() > 20) files.resize(20);
    std::vector<std::pair<fs::path, std::wstring>> out;
    for (const auto& file : files) {
        std::ifstream in(file, std::ios::binary);
        std::wstring title;
        for (std::string line; title.empty() && std::getline(in, line);) {
            try {
                const auto item = json::parse(line);
                if (item.at("type").string() == "user") title = wide(item.at("text").string());
            } catch (const std::exception&) {}
        }
        std::replace(title.begin(), title.end(), L'\n', L' ');
        std::replace(title.begin(), title.end(), L'&', L'+');   // '&' marks a shortcut letter in menus
        if (title.size() > 70) title = title.substr(0, 70) + L"...";
        auto stamp = file.stem().wstring();   // yyyymmdd-hhmmss
        if (stamp.size() >= 13)
            stamp = stamp.substr(4, 2) + L"/" + stamp.substr(6, 2) + L" " + stamp.substr(9, 2) + L":" + stamp.substr(11, 2);
        out.push_back({file, stamp + L"   " + title});
    }
    return out;
}

void readTranscript(const fs::path& file) {
    const HINSTANCE instance = GetModuleHandleW(nullptr);
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure; type.hInstance = instance; type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.hbrBackground = GetSysColorBrush(COLOR_WINDOW); type.lpszClassName = kClass;
    type.hIcon = LoadIconW(instance, MAKEINTRESOURCEW(IDI_DYNSYSLAB_APP));
    RegisterClassExW(&type);
    const std::wstring title = L"Transcript " + file.stem().wstring();
    HWND window = CreateWindowExW(0, kClass, title.c_str(), WS_OVERLAPPEDWINDOW | WS_CLIPCHILDREN, CW_USEDEFAULT, CW_USEDEFAULT,
                                  980, 860, nullptr, nullptr, instance, nullptr);
    if (!window) return;
    auto* reader = new Reader;
    SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(reader));
    reader->view.create(window, 1);
    RECT client{}; GetClientRect(window, &client);
    MoveWindow(reader->view.handle(), 0, 0, client.right, client.bottom, TRUE);
    load(file, reader->view);
    ShowWindow(window, SW_SHOW);
}

}  // namespace dsl::compute
