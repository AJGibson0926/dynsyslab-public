#pragma once

#include "dynsyslab_compute/Registry.hpp"
#include "dynsyslab_viewer/Theme.hpp"

#include <functional>

namespace dsl::compute {

constexpr int kSolverLibraryId = 5244;
constexpr int kSystemLibraryGridId = 5340;
constexpr UINT kSystemLibrarySelectionChanged = WM_APP + 2;

HWND createSystemLibraryPanel(HWND owner, const dsl::theme::Fonts& fonts,
    std::function<void(std::string)> choose, std::function<void()> cancel);
void updateSystemLibrary(HWND pane, const std::vector<SystemDefinition>& systems);
void selectInSystemLibrary(HWND pane, const std::string& identifier, bool canCancel);
void focusSystemLibrary(HWND pane);
// The grid of cards, a system's card in it (client pixels), and scrolling it into view.
HWND systemLibraryGrid(HWND pane);
RECT systemLibraryCard(HWND pane, int index);
void revealInSystemLibrary(HWND pane, int index);

}  // namespace dsl::compute
