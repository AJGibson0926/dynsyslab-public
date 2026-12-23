// The window check of the tray beside the initial conditions (dynsyslab --background-check), and of a solve shown in the Viewer.
#include "dynsyslab_compute/Workbench.hpp"

#include "SystemTray.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/DocumentView.hpp"
#include "dynsyslab_viewer/Workbench.hpp"

#include <commctrl.h>

#include <stdexcept>
#include <string>

namespace dsl::compute {
namespace {

void pump(HWND window) {
    MSG event{};
    while (PeekMessageW(&event, window, 0, 0, PM_REMOVE)) { TranslateMessage(&event); DispatchMessageW(&event); }
}

// The first item below `item` whose words start with `text`.
HTREEITEM findNode(HWND tree, HTREEITEM item, const std::wstring& text) {
    for (; item; item = TreeView_GetNextSibling(tree, item)) {
        wchar_t label[256]{};
        TVITEMW node{};
        node.mask = TVIF_TEXT; node.hItem = item; node.pszText = label; node.cchTextMax = 255;
        TreeView_GetItem(tree, &node);
        if (std::wstring(label).rfind(text, 0) == 0) return item;
        if (const auto below = findNode(tree, TreeView_GetChild(tree, item), text)) return below;
    }
    return nullptr;
}

HWND shownTree(HWND pane) {
    HWND tree = nullptr;
    EnumChildWindows(pane, [](HWND child, LPARAM out) -> BOOL {
        wchar_t name[64]{};
        GetClassNameW(child, name, 63);
        if (std::wstring(name) != WC_TREEVIEWW) return TRUE;
        *reinterpret_cast<HWND*>(out) = child;
        return FALSE;
    }, reinterpret_cast<LPARAM>(&tree));
    return tree;
}

}  // namespace

// A failure names itself: this check runs inside the system library's, whose own message would hide it.
bool Workbench::checkTray() {
    auto& tray = solver_.tray();
    const auto fail = [](const char* what) -> bool { throw std::runtime_error(std::string("Solver tray check failed: ") + what); };
    const auto wait = [&] {   // as long as the other checks give background work: a busy machine makes a preview slow
        const auto end = GetTickCount64() + 60000;
        do { pump(tray.handle()); Sleep(10); } while (tray.busy() && GetTickCount64() < end);
        pump(tray.handle());
        return !tray.busy();
    };
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverDimensionlessId, BN_CLICKED), 0);   // the checks before this one left metres and seconds
    for (int attempt = 0; attempt < 60; ++attempt) { solver_.pollSystemInspection(); Sleep(10); }
    const bool previewed = wait() && tray.canvas().hasPayload();
    saveBackgroundSnapshot(L"solver-tray-preview.png");
    if (!previewed) return fail("no preview");
    // The system's own sweep, or how to get one.
    tray.select(SystemTray::Tab::bifurcations);
    if (!wait() || (tray.diagram().empty() == tray.canvas().hasPayload())) return fail("the bifurcation tab");
    saveBackgroundSnapshot(L"solver-tray-no-diagram.png");
    for (const auto& [system, source] : dsl::bifurcationDiagrams(arguments_.backend.archiveRoot)) {
        dynsyslab::core::SystemConfiguration shown;
        shown.identifier = system;
        tray.show(shown, {});
        if (!wait() || tray.diagram().empty() || !tray.canvas().hasPayload()) return fail("the system's bifurcation diagram");
        saveBackgroundSnapshot(L"solver-tray-diagram.png");
        // Back and forth: each tab keeps its own plot, whatever the other one is still loading.
        for (int turn = 0; turn < 2; ++turn) {
            tray.select(SystemTray::Tab::preview);
            if (!wait() || !tray.canvas().hasPayload()) return fail("the preview after the bifurcation tab");
            tray.select(SystemTray::Tab::bifurcations);
            if (!tray.canvas().hasPayload()) return fail("the diagram after the preview tab");
        }
        break;
    }
    tray.select(SystemTray::Tab::preview);
    // Shelved and back.
    const auto toggle = [&] { SendMessageW(window_, dsl::kVerticalSplitterToggleMessage, kSolverTraySplitterId, 0); };
    const bool shown = (GetWindowLongPtrW(tray.handle(), GWL_STYLE) & WS_VISIBLE) != 0;
    toggle();
    if (((GetWindowLongPtrW(tray.handle(), GWL_STYLE) & WS_VISIBLE) != 0) == shown) return fail("shelving");
    toggle();
    return wait() || fail("the preview after shelving");
}

// A solve in the Viewer: the job's batches, systems, clusters and trajectories in its tree, and the plots of the one selected.
bool Workbench::checkSolveInViewer(const std::filesystem::path& source) {
    showInViewer(source);
    if (!viewer_) return false;
    const auto settle = [&] {
        const auto end = GetTickCount64() + 30000;
        for (int quiet = 0; quiet < 12 && GetTickCount64() < end; Sleep(15)) { pump(viewer_->pane()); quiet = viewer_->loading() ? 0 : quiet + 1; }
    };
    HWND tree = nullptr;
    HTREEITEM live = nullptr;
    for (const auto end = GetTickCount64() + 60000; !live && GetTickCount64() < end;) {   // the Viewer may still be reading the archive
        settle();
        tree = shownTree(viewer_->pane());
        live = tree ? findNode(tree, TreeView_GetRoot(tree), L"Live") : nullptr;
    }
    saveBackgroundSnapshot(L"viewer-solve.png");
    if (!live) return false;
    for (const auto& [node, picture] : {std::pair{L"Cluster 1", L"viewer-solve-cluster.png"}, {L"Trajectory 1", L"viewer-solve-trajectory.png"}}) {
        const auto item = findNode(tree, TreeView_GetChild(tree, live), node);
        if (!item) return false;
        TreeView_SelectItem(tree, item);
        settle();
        saveBackgroundSnapshot(picture);
    }
    // The observables of the finished trajectory, from its archive.
    SendMessageW(viewer_->pane(), WM_COMMAND, MAKEWPARAM(115, BN_CLICKED), 0);
    settle();
    saveBackgroundSnapshot(L"viewer-solve-observables.png");
    for (const auto& diagram : dsl::bifurcationDiagrams(arguments_.backend.archiveRoot)) {   // as "Open in Viewer" does
        // A new Viewer opens on the diagram at once: the launch request names it, so no default figure is built first.
        viewer_.reset();
        showInViewer(diagram.second);
        if (!viewer_ || viewer_->shownSource() != diagram.second) throw std::runtime_error("Open in Viewer did not start on the diagram");
        settle();
        saveBackgroundSnapshot(L"viewer-diagram.png");
        break;
    }
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverTabId, BN_CLICKED), 0);
    return page_ == AppPage::solver;
}

}  // namespace dsl::compute
