#include "AssistantTranscript.hpp"

#include <shellapi.h>
#include <shlwapi.h>
#include <wincrypt.h>

#include <fstream>
#include <iterator>

#pragma comment(lib, "crypt32.lib")
#pragma comment(lib, "shlwapi.lib")
#pragma comment(lib, "version.lib")

namespace dsl::compute {
namespace {
namespace fs = std::filesystem;
using Microsoft::WRL::Callback;
using Microsoft::WRL::ComPtr;
constexpr wchar_t kClass[] = L"DynSysLabAssistantTranscript";
constexpr wchar_t kHost[] = L"dsl.assets";

std::wstring jsonString(const std::wstring& s) {   // a JSON string
    std::wstring out = L"\"";
    for (const wchar_t c : s) {
        if (c == L'"' || c == L'\\') { out += L'\\'; out += c; }
        else if (c == L'\n') out += L"\\n";
        else if (c < 32) { wchar_t u[8]; swprintf_s(u, L"\\u%04x", unsigned(c)); out += u; }
        else out += c;
    }
    return out + L"\"";
}

// The figure as a data URI, so the page needs no access to the user's folders.
std::wstring dataUri(const fs::path& file) {
    std::ifstream in(file, std::ios::binary);
    const std::vector<char> bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (bytes.empty() || bytes.size() > 24u * 1024 * 1024) return {};
    DWORD size = 0;
    const auto* data = reinterpret_cast<const BYTE*>(bytes.data());
    CryptBinaryToStringW(data, DWORD(bytes.size()), CRYPT_STRING_BASE64 | CRYPT_STRING_NOCRLF, nullptr, &size);
    std::wstring base64(size, L'\0');
    CryptBinaryToStringW(data, DWORD(bytes.size()), CRYPT_STRING_BASE64 | CRYPT_STRING_NOCRLF, base64.data(), &size);
    base64.resize(size);
    const auto extension = file.extension().wstring();
    const wchar_t* type = extension == L".svg" ? L"svg+xml" : extension == L".jpg" || extension == L".jpeg" ? L"jpeg" : L"png";
    return std::wstring(L"data:image/") + type + L";base64," + base64;
}

fs::path assets() {
    wchar_t self[MAX_PATH]{};
    GetModuleFileNameW(nullptr, self, MAX_PATH);
    return fs::path(self).parent_path().parent_path() / L"resources" / L"assistant";
}
}  // namespace

bool AssistantTranscript::registerClass(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1);
    type.lpszClassName = kClass;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

HWND AssistantTranscript::create(HWND parent, int id) {
    window_ = CreateWindowExW(0, kClass, L"", WS_CHILD | WS_VISIBLE | WS_CLIPCHILDREN, 0, 0, 10, 10, parent,
                              reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), this);
    CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
    start();
    return window_;
}

void AssistantTranscript::start() {
    wchar_t local[MAX_PATH]{};
    GetEnvironmentVariableW(L"LOCALAPPDATA", local, MAX_PATH);
    const auto profile = fs::path(local) / L"DynSysLab" / L"agent" / L"webview";
    const auto failed = [this](const wchar_t* what) {
        problem_ = what;
        InvalidateRect(window_, nullptr, TRUE);
    };
    const HWND host = window_;
    const HRESULT result = CreateCoreWebView2EnvironmentWithOptions(
        nullptr, profile.c_str(), nullptr,
        Callback<ICoreWebView2CreateCoreWebView2EnvironmentCompletedHandler>([this, host, failed](HRESULT status, ICoreWebView2Environment* environment) {
            if (!IsWindow(host)) return S_OK;
            if (FAILED(status) || !environment) { failed(L"The chat view needs the Microsoft Edge WebView2 Runtime."); return S_OK; }
            return environment->CreateCoreWebView2Controller(
                host, Callback<ICoreWebView2CreateCoreWebView2ControllerCompletedHandler>([this, host, failed](HRESULT made, ICoreWebView2Controller* controller) {
                    if (!IsWindow(host)) return S_OK;
                    if (FAILED(made) || !controller) { failed(L"The chat view could not be created."); return S_OK; }
                    controller_ = controller;
                    controller_->get_CoreWebView2(&view_);
                    ComPtr<ICoreWebView2_3> mapped;
                    if (FAILED(view_.As(&mapped))) { failed(L"The WebView2 Runtime is too old for the chat view."); return S_OK; }
                    mapped->SetVirtualHostNameToFolderMapping(kHost, assets().c_str(), COREWEBVIEW2_HOST_RESOURCE_ACCESS_KIND_ALLOW);
                    EventRegistrationToken token{};
                    // The page posts "" once it is ready, and a figure's path when it is clicked.
                    view_->add_WebMessageReceived(Callback<ICoreWebView2WebMessageReceivedEventHandler>(
                        [this](ICoreWebView2*, ICoreWebView2WebMessageReceivedEventArgs* args) {
                            LPWSTR text = nullptr;
                            if (FAILED(args->TryGetWebMessageAsString(&text)) || !text) return S_OK;
                            if (!*text) {
                                loaded_ = true;
                                for (const auto& waiting : pending_) view_->PostWebMessageAsJson(waiting.c_str());
                                pending_.clear();
                            } else if (PathFileExistsW(text)) {
                                ShellExecuteW(window_, L"open", text, nullptr, nullptr, SW_SHOWNORMAL);
                            }
                            CoTaskMemFree(text);
                            return S_OK;
                        }).Get(), &token);
                    // Only the bundled page is ever loaded.
                    view_->add_NavigationStarting(Callback<ICoreWebView2NavigationStartingEventHandler>(
                        [](ICoreWebView2*, ICoreWebView2NavigationStartingEventArgs* args) {
                            LPWSTR uri = nullptr;
                            args->get_Uri(&uri);
                            if (uri && std::wstring(uri).rfind(L"https://dsl.assets/", 0) != 0) args->put_Cancel(TRUE);
                            CoTaskMemFree(uri);
                            return S_OK;
                        }).Get(), &token);
                    view_->add_NewWindowRequested(Callback<ICoreWebView2NewWindowRequestedEventHandler>(
                        [](ICoreWebView2*, ICoreWebView2NewWindowRequestedEventArgs* args) { args->put_Handled(TRUE); return S_OK; }).Get(), &token);
                    resize();
                    view_->Navigate(L"https://dsl.assets/transcript.html");
                    return S_OK;
                }).Get());
        }).Get());
    if (FAILED(result)) failed(L"The chat view needs the Microsoft Edge WebView2 Runtime.");
}

void AssistantTranscript::post(const std::wstring& message) {
    if (loaded_ && view_) view_->PostWebMessageAsJson(message.c_str());
    else pending_.push_back(message);
}

void AssistantTranscript::add(AssistantEntry entry) {
    using K = AssistantEntry::Kind;
    const wchar_t* names[] = {L"user", L"assistant", L"tool", L"image", L"notice", L"error", L"cost"};
    if (entry.kind == K::image) {
        const auto data = dataUri(entry.image);
        if (data.empty()) return;
        post(L"{\"kind\":\"image\",\"path\":" + jsonString(entry.image.wstring()) + L",\"data\":" + jsonString(data) + L"}");
    } else {
        post(std::wstring(L"{\"kind\":\"") + names[int(entry.kind)] + L"\",\"text\":" + jsonString(entry.text) + L"}");
    }
}

void AssistantTranscript::clear() { post(L"{\"kind\":\"clear\"}"); }

void AssistantTranscript::showStart() { post(L"{\"kind\":\"top\"}"); }

void AssistantTranscript::resize() {
    if (!controller_) return;
    RECT client{};
    GetClientRect(window_, &client);
    controller_->put_Bounds(client);
}

LRESULT AssistantTranscript::message(UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_SIZE: resize(); return 0;
    case WM_PAINT: {
        PAINTSTRUCT paint;
        HDC dc = BeginPaint(window_, &paint);
        RECT client{};
        GetClientRect(window_, &client);
        InflateRect(&client, -16, -16);
        DrawTextW(dc, problem_.c_str(), -1, &client, DT_WORDBREAK);
        EndPaint(window_, &paint);
        return 0;
    }
    case WM_DESTROY:
        if (controller_) controller_->Close();
        controller_.Reset();
        view_.Reset();
        loaded_ = false;
        return 0;
    }
    return DefWindowProcW(window_, message, wparam, lparam);
}

LRESULT CALLBACK AssistantTranscript::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_NCCREATE) {
        auto* self = static_cast<AssistantTranscript*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    auto* self = reinterpret_cast<AssistantTranscript*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl::compute
