#include "dynsyslab_viewer/ArchiveView.hpp"

#include "dynsyslab_viewer/Model.hpp"

#include <dynsyslab/core/ArchiveLinks.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/StorageLocations.hpp>

#include <algorithm>
#include <atomic>
#include <fstream>
#include <shobjidl.h>

namespace dsl {
namespace {

std::atomic_bool localOnly{false};
std::atomic_uint generation{0};
std::filesystem::path& settingFile() { static std::filesystem::path file; return file; }

}  // namespace

std::filesystem::path chooseFolder(HWND owner, const wchar_t* title) {
    std::filesystem::path chosen;
    const bool started = SUCCEEDED(CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED | COINIT_DISABLE_OLE1DDE));
    IFileOpenDialog* dialog = nullptr;
    if (SUCCEEDED(CoCreateInstance(CLSID_FileOpenDialog, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&dialog)))) {
        FILEOPENDIALOGOPTIONS options{};
        dialog->GetOptions(&options);
        dialog->SetOptions(options | FOS_PICKFOLDERS | FOS_FORCEFILESYSTEM | FOS_NOCHANGEDIR);
        dialog->SetTitle(title);
        IShellItem* item = nullptr;
        if (SUCCEEDED(dialog->Show(owner)) && SUCCEEDED(dialog->GetResult(&item))) {
            PWSTR path = nullptr;
            if (SUCCEEDED(item->GetDisplayName(SIGDN_FILESYSPATH, &path))) { chosen = path; CoTaskMemFree(path); }
            item->Release();
        }
        dialog->Release();
    }
    if (started) CoUninitialize();
    return chosen;
}

static void changed() { ++generation; }

bool localArchivesOnly() { return localOnly; }
unsigned archiveViewGeneration() { return generation; }

void setLocalArchivesOnly(bool value) {
    if (localOnly.exchange(value) == value) return;
    changed();
    const auto& file = settingFile();
    if (file.empty()) return;
    try {
        namespace json = dynsyslab::core::json;
        std::filesystem::create_directories(file.parent_path());
        std::ofstream(file, std::ios::binary | std::ios::trunc) << json::dump(json::Value(json::Value::Object{
            {"schema", "dynsyslab.archive-view/v1"}, {"local_only", value}}));
    } catch (const std::exception&) {}
}

void useArchiveViewFile(const std::filesystem::path& file) {
    settingFile() = file;
    bool value = true;
    std::error_code error;
    if (!file.empty() && std::filesystem::exists(file, error))
        try { value = dynsyslab::core::json::load(file.wstring()).at("local_only").boolean(true); } catch (const std::exception&) {}
    localOnly = value;
}

bool StorageStrip::create(HWND parent, const theme::Fonts& fonts, std::filesystem::path archiveRoot) {
    parent_ = parent;
    archiveRoot_ = std::move(archiveRoot);
    const auto make = [&](const wchar_t* type, const wchar_t* text, DWORD style, int id) {
        const auto control = CreateWindowExW(0, type, text, WS_CHILD | style, 0, 0, 0, 0, parent,
            reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
        theme::styleControl(control, fonts.caption);
        return control;
    };
    local_ = make(L"BUTTON", L"Local data only", BS_AUTOCHECKBOX | WS_TABSTOP, kLocalOnlyId);
    add_ = make(L"BUTTON", L"Add remote storage\u2026", BS_OWNERDRAW | WS_TABSTOP, kAddStorageId);
    places_ = make(L"STATIC", L"", SS_LEFTNOWORDWRAP | SS_NOPREFIX, 0);
    if (!local_ || !add_ || !places_) return false;
    refresh();
    return true;
}

void StorageStrip::refresh() {
    SendMessageW(local_, BM_SETCHECK, localArchivesOnly() ? BST_CHECKED : BST_UNCHECKED, 0);
    std::wstring text;
    lines_ = 0;
    try {
        for (const auto& place : dynsyslab::core::remoteStorage(archiveRoot_)) {
            if (lines_) text += L"\r\n";
            text += std::filesystem::path(place.root).make_preferred().wstring();
            ++lines_;
        }
    } catch (const std::exception&) {}   // a damaged register: no list
    if (!lines_) { text = L"No remote storage"; lines_ = 1; }
    SetWindowTextW(places_, text.c_str());
}

bool StorageStrip::twoRows(int width) const { return width < theme::scalePixels(parent_, 246); }

int StorageStrip::height(int width) const {
    return theme::scalePixels(parent_, 26 * (twoRows(width) ? 2 : 1) + 16 * std::min(lines_, 4) + 6);
}

std::vector<std::pair<HWND, RECT>> StorageStrip::rows(int x, int y, int width) const {
    const auto px = [&](int v) { return theme::scalePixels(parent_, v); };
    const bool two = twoRows(width);
    const int button = std::min(width, px(136)), second = y + (two ? px(26) : 0), list = second + px(28);
    const int check = two ? width : std::max(1, width - button - px(6));
    return {{local_, {x, y, x + check, y + px(22)}}, {add_, {two ? x : x + width - button, second, two ? x + button : x + width, second + px(23)}},
        {places_, {x, list, x + width, list + px(16) * std::min(lines_, 4)}}};
}

bool StorageStrip::command(int id, int notification) {
    if (id != kLocalOnlyId && id != kAddStorageId) return false;
    if (notification != BN_CLICKED) return true;
    if (id == kLocalOnlyId) {
        setLocalArchivesOnly(SendMessageW(local_, BM_GETCHECK, 0, 0) == BST_CHECKED);
        return true;
    }
    const auto folder = chooseFolder(GetAncestor(parent_, GA_ROOT), L"Add remote storage: a folder on another drive or computer");
    if (folder.empty()) return true;
    try {
        auto name = folder.filename().empty() ? folder.root_name().u8string() : folder.filename().u8string();
        const auto known = dynsyslab::core::storageLocations(archiveRoot_);
        const auto taken = [&](const std::string& text) {
            return std::any_of(known.begin(), known.end(), [&](const auto& item) { return item.name == text && item.root != folder; });
        };
        const auto wanted = name;
        for (int k = 2; taken(name); ++k) name = wanted + " " + std::to_string(k);
        dynsyslab::core::registerStorageLocation(archiveRoot_, {name, folder});
        changed();
    } catch (const std::exception& error) {
        MessageBoxW(GetAncestor(parent_, GA_ROOT), wide(error.what()).c_str(), L"Remote storage was not added", MB_OK | MB_ICONWARNING);
    }
    return true;
}

}  // namespace dsl
