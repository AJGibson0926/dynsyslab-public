#pragma once
// Whether the data trees show only what is stored on this computer, one setting for every window of the program, and the
// controls below a tree that show it: "Local data only", "Add remote storage..." and the remote places known so far.
#include "dynsyslab_viewer/Theme.hpp"

#include <windows.h>

#include <filesystem>
#include <utility>
#include <vector>

namespace dsl {

// Asks for a folder; empty when the user gives up.
[[nodiscard]] std::filesystem::path chooseFolder(HWND owner, const wchar_t* title);

// Off until a window asks for the setting (command-line tools read the whole archive).
bool localArchivesOnly();
void setLocalArchivesOnly(bool value);
// Reads the setting from a file and keeps it there; without a file, or with none yet: local data only.
void useArchiveViewFile(const std::filesystem::path& file);
// Changes with the setting and with the list of places: a window that sees another number reads its catalogue again.
unsigned archiveViewGeneration();
// Programs with a window: never wait for the colours of a large sweep (src/SweepColourRefresh.hpp).
void setSweepColoursInBackground(bool on);

constexpr int kLocalOnlyId = 5930, kAddStorageId = 5931;

class StorageStrip {
public:
    bool create(HWND parent, const theme::Fonts& fonts, std::filesystem::path archiveRoot);
    void refresh();                                  // reads the list of places again
    [[nodiscard]] int height(int width) const;
    [[nodiscard]] std::vector<std::pair<HWND, RECT>> rows(int x, int y, int width) const;   // of every control
    bool command(int id, int notification);          // true: it was one of these controls

private:
    HWND parent_ = nullptr, local_ = nullptr, add_ = nullptr, places_ = nullptr;
    std::filesystem::path archiveRoot_;
    int lines_ = 0;
    [[nodiscard]] bool twoRows(int width) const;
};

}  // namespace dsl
