#include "dynsyslab_compute/Workbench.hpp"

#include <dynsyslab/core/KoopmanArchive.hpp>
#include "LiveSolvePublisher.hpp"
#include <windowsx.h>
#include "dynsyslab_compute/PanelCommon.hpp"
#include "SystemLibraryPanel.hpp"
#include "SystemTray.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"
#include "SystemLibraryDetails.hpp"
#include "SystemLibraryEntries.hpp"

#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Workbench.hpp"

#include <commctrl.h>
#include <gdiplus.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace dsl::compute {
namespace {

struct Snapshot { HWND parent; HDC dc; };

BOOL CALLBACK paintChild(HWND child,LPARAM data) {
    auto& snapshot=*reinterpret_cast<Snapshot*>(data);
    // The root is deliberately hidden, so IsWindowVisible cannot be used.
    // Descendants of a hidden panel must still be excluded from this capture.
    for(HWND item=child;item&&item!=snapshot.parent;item=GetParent(item))
        if(!(GetWindowLongPtrW(item,GWL_STYLE)&WS_VISIBLE))return TRUE;
    RECT area{};GetClientRect(child,&area);POINT origin{};
    MapWindowPoints(child,snapshot.parent,&origin,1);
    const int saved=SaveDC(snapshot.dc);SetViewportOrgEx(snapshot.dc,origin.x,origin.y,nullptr);
    IntersectClipRect(snapshot.dc,0,0,area.right,area.bottom);
    for(HWND item=GetParent(child);item&&item!=snapshot.parent;item=GetParent(item)){   // what a pane cuts off is not on the screen
        RECT pane{};GetClientRect(item,&pane);MapWindowPoints(item,child,reinterpret_cast<POINT*>(&pane),2);
        IntersectClipRect(snapshot.dc,pane.left,pane.top,pane.right,pane.bottom);
    }
    SendMessageW(child,WM_PRINTCLIENT,reinterpret_cast<WPARAM>(snapshot.dc),PRF_CLIENT);
    RestoreDC(snapshot.dc,saved);return TRUE;
}

bool tabStop(HWND control) {
    return control && (GetWindowLongPtrW(control,GWL_STYLE)&WS_TABSTOP)!=0;
}

bool locallyVisible(HWND control) {
    return control && (GetWindowLongPtrW(control, GWL_STYLE) & WS_VISIBLE) != 0;
}

}  // namespace

bool Workbench::checkSystemPicker() {
    if (!solverActive_ || registry_.systems.size() < 2) return true;
    const HWND library = GetDlgItem(window_, kSolverLibraryId);
    const HWND grid = systemLibraryGrid(library);
    const HWND details = GetDlgItem(library, kSystemLibraryDetailsId);
    const HWND body = GetDlgItem(details, kSystemLibraryDescriptionId);
    const HWND preset = GetDlgItem(window_, kSolverPresetId);
    const HIMAGELIST images = grid ? ListView_GetImageList(grid, LVSIL_NORMAL) : nullptr;
    const auto count = static_cast<int>(registry_.systems.size());
    if (!library || GetParent(library) != window_ || !locallyVisible(library)
        || locallyVisible(preset) || !systemTabActive(kAddSystemId) || solver_.systemConfigured() || !IsWindowEnabled(window_)
        || !tabStop(grid) || locallyVisible(details)
        || !tabStop(body) || !images || TreeView_GetCount(GetDlgItem(window_, kSolveTreeId)) != 1   // a system, no clusters yet
        || ListView_GetItemCount(grid) != count || ImageList_GetImageCount(images) != count
        || ListView_GetSelectedCount(grid) != 0) return false;
    // Families are stacked, and the systems of a class stand together with the RPE first among the bubble models. The item
    // indices stay those of the registry.
    const auto section = [&](int index) {
        const auto& system = registry_.systems[static_cast<std::size_t>(index)];
        return systemLibrarySectionOf(system.name, system.family);
    };
    int lowest = 0;
    const auto sections = systemLibrarySections();
    for (int i = 0; i < count; ++i) {
        const RECT card = systemLibraryCard(library, i);
        if (IsRectEmpty(&card)) return false;
        if (card.top > systemLibraryCard(library, lowest).top) lowest = i;
        for (int j = 0; j < count; ++j) {
            if (i == j) continue;
            const RECT other = systemLibraryCard(library, j);
            RECT overlap{};
            if (IntersectRect(&overlap, &card, &other)) return false;
            const auto a = section(i), b = section(j);
            if (sections[a].family != sections[b].family && (a < b) != (card.top < other.top)) return false;
            if (a == b && registry_.systems[static_cast<std::size_t>(i)].name == "rpe"
                && (card.top > other.top || (card.top == other.top && card.left > other.left))) return false;
        }
    }
    revealInSystemLibrary(library, lowest);   // the last row can be reached
    RECT viewport{}, onScreen = systemLibraryCard(library, lowest);
    GetWindowRect(GetParent(grid), &viewport);
    MapWindowPoints(grid, nullptr, reinterpret_cast<POINT*>(&onScreen), 2);
    if (onScreen.top < viewport.top || onScreen.bottom > viewport.bottom) return false;
    saveBackgroundSnapshot(L"solver-library-lower-sections.png");
    const auto top = ListView_GetNextItem(grid, -1, LVNI_FOCUSED);
    if (top < 0) return false;
    revealInSystemLibrary(library, top);
    const auto initialDraft = solveJobs_.firstSystem();
    if (!initialDraft || !solveJobs_.system(*initialDraft)->jobJson.empty()) return false;
    const auto rpe = std::find_if(registry_.systems.begin(), registry_.systems.end(),
        [](const auto& system) { return system.name == "rpe"; });
    const int first = rpe == registry_.systems.end()
        ? 0 : static_cast<int>(rpe - registry_.systems.begin());
    const int alternative = first == 0 ? 1 : 0;
    wchar_t description[512]{};
    NMLVGETINFOTIPW tip{};
    tip.hdr = {grid, static_cast<UINT_PTR>(kSystemLibraryGridId), LVN_GETINFOTIPW};
    tip.iItem = first;
    tip.cchTextMax = static_cast<int>(std::size(description));
    tip.pszText = description;
    SendMessageW(library, WM_NOTIFY, tip.hdr.idFrom, reinterpret_cast<LPARAM>(&tip));
    if (!description[0]) return false;
    RECT initialGrid{};
    GetWindowRect(GetParent(grid), &initialGrid);
    const auto select = [&](int index) {
        ListView_SetItemState(grid, index, LVIS_SELECTED | LVIS_FOCUSED, LVIS_SELECTED | LVIS_FOCUSED);
        SendMessageW(library, kSystemLibrarySelectionChanged, 0, 0);
        RECT columns{};
        GetWindowRect(GetParent(grid), &columns);
        if (!locallyVisible(details)
            || columns.top != initialGrid.top || columns.right != initialGrid.right || columns.bottom >= initialGrid.bottom)
            return false;   // the description takes room below the browser
        if (systemLibraryArticleText(registry_.systems[static_cast<std::size_t>(index)].name).empty()) return true;
        const auto briefing = windowText(body);
        const auto firstLine = briefing.find_first_of(L"\r\n");   // holds one character: the picture of the equations
        return firstLine == 1
            && briefing.find(L"Derivation") != std::wstring::npos && briefing.find(L"References") != std::wstring::npos
            && briefing.find(L"https://") != std::wstring::npos && briefing.find(kFormulaPlaceholder) == std::wstring::npos;
    };
    const auto picked = [&](int index) {
        return solver_.systemConfigured() && solver_.systemIndex() == static_cast<std::size_t>(index)
            && !locallyVisible(library) && locallyVisible(preset) && !systemTabs_.empty()
            && !systemTabActive(kAddSystemId) && systemTabActive(GetDlgCtrlID(systemTabs_.back().button))
            && SendMessageW(preset, CB_GETCOUNT, 0, 0)
                == static_cast<LRESULT>(registry_.systems[static_cast<std::size_t>(index)].presets.size() + 1);
    };
    const auto reopen = [&] {
        SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kAddSystemId, BN_CLICKED), 0);
        return locallyVisible(library) && !locallyVisible(preset) && systemTabActive(kAddSystemId) && IsWindowEnabled(window_);
    };
    const auto press = [&](UINT message, int index) {   // beside the caption of a card
        const RECT card = systemLibraryCard(library, index);
        SendMessageW(grid, message, MK_LBUTTON, MAKELPARAM(card.left + 4, card.bottom - 4));
    };
    press(WM_LBUTTONDOWN, first);
    if (ListView_GetNextItem(grid, -1, LVNI_SELECTED) != first || locallyVisible(details)) return false;   // it waits for a second click
    if (!select(first)) return false;
    SendMessageW(library, WM_SIZE, 0, 0);
    saveBackgroundSnapshot(L"solver-library-selected.png");
    SendMessageW(body, WM_VSCROLL, SB_BOTTOM, 0);
    saveBackgroundSnapshot(L"solver-library-references.png");
    for (int page = 0; page < 3; ++page) SendMessageW(body, WM_VSCROLL, SB_PAGEUP, 0);
    saveBackgroundSnapshot(L"solver-library-text.png");
    if (!select(alternative) || !select(first)) return false;
    SendMessageW(grid, WM_KEYDOWN, VK_RETURN, 0);
    if (!picked(first)) return false;
    const auto job = dsl::json::parse(solver_.jobJson("System Library QA"));
    if (job.at("system").at("name").string() != registry_.systems[static_cast<std::size_t>(first)].name)
        return false;
    if (rpe != registry_.systems.end()) {
        if (std::any_of(registry_.systems.begin(), registry_.systems.end(),
            [](const auto& system) { return system.name == "rayleigh-plesset-dimensional-baseline"; })) return false;
        for (const auto& [button, name] : {std::pair{kSolverDimensionalId, "dimensional"}, {kSolverDimensionlessId, "dimensionless"}}) {
            SendMessageW(window_, WM_COMMAND, MAKEWPARAM(button, BN_CLICKED), 0);
            const auto form = dsl::json::parse(solver_.jobJson("RPE coordinates QA"));
            if (form.at("time").at("coordinate_system").string() != name) return false;
        }
        auto legacy = job;
        legacy.at("system").at("name") = "rayleigh-plesset-dimensional-baseline";
        legacy.at("time").at("coordinate_system") = "automatic";
        solver_.loadJobJson(dsl::json::dump(legacy));
        const auto normalized = dsl::json::parse(solver_.jobJson("Legacy RPE QA"));
        if (normalized.at("system").at("name").string() != "rpe"
            || normalized.at("time").at("coordinate_system").string() != "dimensional"
            || normalized.at("system").at("parameters").at("ambient_pressure_pa").number() != 101325.0)
            return false;
    }
    if (rpe != registry_.systems.end()) {
        const auto board = GetDlgItem(window_, kSolverPhaseSlicesId);
        if (!board || !locallyVisible(board) || (GetWindowLongPtrW(board, GWL_STYLE) & WS_HSCROLL))
            return false;
        RECT area{};
        GetClientRect(board, &area);
        const auto point = MAKELPARAM(scalePixels(board, 105), scalePixels(board, 32));
        // A successful click is observable in the canonical job, so wait for
        // the asynchronous model inspection without a fixed startup delay.
        bool added = false;
        for (int attempt = 0; attempt < 180 && !added; ++attempt) {
            solver_.pollSystemInspection();
            SendMessageW(board, WM_LBUTTONDOWN, MK_LBUTTON, point);
            SendMessageW(board, WM_LBUTTONUP, 0, point);
            const auto edited = dsl::json::parse(solver_.jobJson("IC board QA"));
            const auto& initial = edited.at("initial_conditions");
            if (initial.at("mode").string() == "explicit") {
                added = initial.at("values").array().size() == 2;
                break;
            }
            Sleep(12);
        }
        if (!added) return false;
        const auto panStart = MAKELPARAM(scalePixels(board, 110), scalePixels(board, 60));
        const auto panEnd = MAKELPARAM(scalePixels(board, 140), scalePixels(board, 80));
        const auto before = solver_.jobJson("IC board QA");
        SendMessageW(board, WM_LBUTTONDOWN, MK_LBUTTON, panStart);
        SendMessageW(board, WM_MOUSEMOVE, MK_LBUTTON, panEnd);
        SendMessageW(board, WM_LBUTTONUP, 0, panEnd);
        if (before != solver_.jobJson("IC board QA")) return false;
    }
    saveBackgroundSnapshot(L"solver-parameters.png");
    if (rpe != registry_.systems.end() && !checkInitialConditionGroups()) return false;
    if (rpe != registry_.systems.end() && !checkKoopmanSpectrum()) return false;
    if (arguments_.backgroundCheck) {
        auto config = arguments_.backend;
        config.archiveRoot = config.cache / L"live-preview-smoke-archive";
        const auto source = config.cache / L"live-preview-smoke" / L"progress.json";
        LiveSolvePublisher seed(source, "Reddy–Szeri live QA");
        if (!seed.start("reddy_szeri")) return false;
        const auto solve = R"({
            "schema":"dynsyslab.compute-job/v1","kind":"solve","label":"Reddy–Szeri live QA",
            "system":{"name":"reddy_szeri","preset":"matlab_cleanup_control"},
            "time":{"start":0,"stop":0.4,"output_step":0.002},
            "initial_conditions":{"mode":"default","count":1},
            "archive":{"enabled":true}
        })";
        const Backend backend(std::move(config));
        (void)backend.execute("run", solve, {}, {}, source);
        const auto preview = dsl::json::load(source.wstring());
        const auto& matrix = preview.at("samples").array();
        const auto outputs = preview.at("time").array().size();
        if (preview.at("state").string() != "Complete" || preview.at("system").string() != "reddy_szeri"
            || outputs < 9 || matrix.size() != outputs * 12
            || preview.at("spectrum_time").array().size() != outputs
            || !std::filesystem::is_regular_file(std::filesystem::u8path(preview.at("archive").string())))
            return false;
        // The job on the page, as Run would solve it.
        auto page = arguments_.backend;
        page.archiveRoot = page.cache / L"live-preview-smoke-archive";
        const auto shown = page.cache / L"live-solves" / L"check" / L"progress.json";
        auto unforced = dsl::json::parse(solveJobs_.jobJson());
        for (auto& batch : unforced.at("batches").array()) for (auto& system : batch.at("systems").array())
            system.at("controller") = dsl::json::Value::Object{{"kind", "none"}};   // drawn far from where the controller's K-ROM holds
        const auto job = dsl::json::dump(unforced);
        LiveSolvePublisher plan(shown, "Clusters QA");
        plan.plan(unforced);
        if (!plan.start("rpe")) return false;
        (void)Backend(std::move(page)).execute("run", job, {}, {}, shown);
        if (!checkSolveInViewer(shown)) return false;
    }

    if (!reopen() || !select(alternative)) return false;
    SendMessageW(library, WM_COMMAND, MAKEWPARAM(IDCANCEL, BN_CLICKED), 0);
    if (!picked(first) || !reopen() || !select(alternative)) return false;
    // The divider shares out the height: the description leaves at least one row of cards, and a click or Esc folds it.
    const auto placed = [&] {
        RECT area{};
        GetWindowRect(details, &area);
        MapWindowPoints(HWND_DESKTOP, library, reinterpret_cast<POINT*>(&area), 2);
        return area;
    };
    const auto pull = [&](int by) {
        const RECT area = placed();
        const int x = area.left + 40, y = area.top - scalePixels(library, 5);
        SendMessageW(library, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(x, y));
        if (by) SendMessageW(library, WM_MOUSEMOVE, MK_LBUTTON, MAKELPARAM(x, y + by));
        SendMessageW(library, WM_LBUTTONUP, 0, MAKELPARAM(x, y + by));
    };
    const auto settles = [&](bool open) {   // after the slide
        for (int attempt = 0; attempt < 100; ++attempt) {
            for (MSG message{}; PeekMessageW(&message, library, WM_TIMER, WM_TIMER, PM_REMOVE);) DispatchMessageW(&message);
            if (locallyVisible(details) == open && attempt > 30) return true;
            Sleep(10);
        }
        return false;
    };
    const RECT widest = placed();
    RECT cards{};
    GetWindowRect(GetParent(grid), &cards);
    const RECT card = systemLibraryCard(library, alternative);
    if (cards.bottom - cards.top < card.bottom - card.top || cards.bottom - cards.top > 2 * (card.bottom - card.top)) return false;
    pull(-scalePixels(library, 60));
    if (placed().top != widest.top) return false;   // one row stays
    pull(scalePixels(library, 30));
    if (std::abs(placed().top - widest.top - scalePixels(library, 30)) > 2 || placed().bottom != widest.bottom) return false;
    pull(0);
    if (!settles(false)) return false;
    saveBackgroundSnapshot(L"solver-library-folded.png");
    pull(0);
    if (!settles(true)) return false;
    const auto posted = [](HWND window) { for (MSG message{}; PeekMessageW(&message, window, WM_COMMAND, WM_COMMAND, PM_REMOVE);) DispatchMessageW(&message); };
    const auto click = [](HWND window, int x, int y) {
        SendMessageW(window, WM_LBUTTONDOWN, MK_LBUTTON, MAKELPARAM(x, y));
        SendMessageW(window, WM_LBUTTONUP, 0, MAKELPARAM(x, y));
    };
    RECT inside{};
    GetClientRect(details, &inside);
    click(details, inside.right - scalePixels(library, 16), scalePixels(library, 21));   // the description's cross
    posted(library);
    if (!settles(false) || !locallyVisible(library)) return false;
    pull(0);
    if (!settles(true)) return false;
    SendMessageW(grid, WM_KEYDOWN, VK_ESCAPE, 0);
    if (!settles(false) || !locallyVisible(library)) return false;
    SendMessageW(grid, WM_KEYDOWN, VK_RETURN, 0);
    if (!picked(alternative) || !reopen()) return false;
    press(WM_LBUTTONDOWN, first);
    press(WM_LBUTTONDBLCLK, first);
    if (!picked(first) || systemTabs_.size() != 3) return false;
    // A tab shows its own system again, and the tree follows.
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSystemTabFirstId + 1, BN_CLICKED), 0);
    if (solver_.systemIndex() != static_cast<std::size_t>(alternative) || !systemTabActive(kSystemTabFirstId + 1)) return false;
    for (int attempt = 0; attempt < 100; ++attempt) { solver_.pollSystemInspection(); Sleep(12); }   // the board and parameters load
    saveBackgroundSnapshot(L"solver-system-tabs.png");
    // Each system's tab keeps its own Preview or Bifurcations, and its cross closes the system.
    const auto open = [&](int index) { SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSystemTabFirstId + index, BN_CLICKED), 0); return solver_.tray().tab(); };
    solver_.tray().select(SystemTray::Tab::bifurcations);
    if (open(0) != SystemTray::Tab::preview || open(1) != SystemTray::Tab::bifurcations) return false;
    RECT tab{};
    GetClientRect(systemTabs_[0].button, &tab);
    const RECT cross = dsl::folderTabCross(tab);
    click(systemTabs_[0].button, (cross.left + cross.right) / 2, (cross.top + cross.bottom) / 2);
    posted(window_);
    if (systemTabs_.size() != 2 || !systemTabActive(kSystemTabFirstId) || solver_.systemIndex() != static_cast<std::size_t>(alternative)
        || solver_.tray().tab() != SystemTray::Tab::bifurcations) return false;
    solver_.tray().select(SystemTray::Tab::preview);
    return reopen() && !solver_.systemConfigured();
}

// Ctrl on the initial-condition board works on the level selected in the data tree.
bool Workbench::checkInitialConditionGroups() {
    const auto board = GetDlgItem(window_, kSolverPhaseSlicesId);
    const auto states = [&] {
        std::vector<std::vector<double>> rows;
        const auto job = dsl::json::parse(solver_.jobJson("IC groups QA"));
        for (const auto& row : job.at("initial_conditions").at("values").array()) {
            rows.emplace_back();
            for (const auto& value : row.array()) rows.back().push_back(value.number());
        }
        return rows;
    };
    const auto spread = [&] {   // one notch of Shift + wheel over the first plot, and the rest that commits it
        POINT at{scalePixels(board, 105), scalePixels(board, 60)};
        ClientToScreen(board, &at);
        SendMessageW(board, WM_MOUSEWHEEL, MAKEWPARAM(MK_SHIFT, WHEEL_DELTA), MAKELPARAM(at.x, at.y));
        SendMessageW(board, WM_TIMER, 1, 0);
        return states();
    };
    const auto before = states();
    const auto wider = spread();
    if (before.size() != 2 || wider.size() != 2 || wider == before) return false;
    for (std::size_t k = 0; k < before[0].size(); ++k)
        if (std::abs(wider[0][k] + wider[1][k] - before[0][k] - before[1][k]) > 1e-9 * (std::abs(before[0][k]) + std::abs(before[1][k]) + 1))
            return false;   // the centre of mass stays
    const auto system = solveJobs_.selectedSystem();
    if (!system) return false;
    solveJobs_.select({SolveNodeKind::trajectory, system->batch, system->system, 0, 1});
    selectSolveNode();
    if (solver_.boardLevel().kind != SolveNodeKind::trajectory || !locallyVisible(board) || spread() != wider) return false;
    if (!checkClusterDrawing()) return false;
    solveJobs_.select({SolveNodeKind::cluster, system->batch, system->system, 1, 0});
    selectSolveNode();
    if (solver_.clusterCount() < 2 || !locallyVisible(board)) return false;
    for (int attempt = 0; attempt < 100; ++attempt) { solver_.pollSystemInspection(); Sleep(12); }   // the board and parameters load
    saveBackgroundSnapshot(L"solver-cluster-selected.png");
    solveJobs_.select({SolveNodeKind::system, system->batch, system->system, 0, 0});
    selectSolveNode();
    return checkTray();
}

// The Viewer and the Assistant fill the window below the first row of tabs, and the Solver comes back as it was.
bool Workbench::checkAppTabs() {
    const auto press = [&](int id) { SendMessageW(window_, WM_COMMAND, MAKEWPARAM(id, BN_CLICKED), 0); };
    press(kViewerId);
    if (!viewer_ || page_ != AppPage::viewer || !locallyVisible(viewer_->pane()) || locallyVisible(addSystem_)
        || locallyVisible(status_)) return false;
    const auto deadline = GetTickCount64() + 60000;
    for (int quiet = 0; quiet < 10 && GetTickCount64() < deadline;) {
        MSG event{};
        while (PeekMessageW(&event, viewer_->pane(), 0, 0, PM_REMOVE)) { TranslateMessage(&event); DispatchMessageW(&event); }
        quiet = viewer_->loading() ? 0 : quiet + 1;
        Sleep(20);
    }
    saveBackgroundSnapshot(L"viewer-tab.png");
    press(kAssistantId);
    if (!assistantPane_ || !locallyVisible(assistantPane_) || locallyVisible(viewer_->pane())) return false;
    saveBackgroundSnapshot(L"assistant-tab.png");
    press(kSolverTabId);
    const auto treeShown = [&] { return locallyVisible(GetDlgItem(window_, kSolveTreeId)); };
    if (page_ != AppPage::solver || locallyVisible(assistantPane_) || !locallyVisible(addSystem_) || !treeShown()) return false;
    const auto toggle = [&] { SendMessageW(window_, dsl::kVerticalSplitterToggleMessage, kLeftSplitterId, 0); };
    toggle();
    if (treeShown()) return false;
    saveBackgroundSnapshot(L"solver-tree-shelved.png");
    toggle();
    const auto shelveReview = [&] { SendMessageW(window_, dsl::kVerticalSplitterToggleMessage, kRightSplitterId, 0); };
    press(kSystemTabFirstId);   // the library has no review pane
    if (!locallyVisible(rightSplitter_.handle())) return false;
    {
        if (locallyVisible(inspector_.handle()) || locallyVisible(output_)) return false;
        shelveReview();
        if (!locallyVisible(inspector_.handle()) || !locallyVisible(output_) || !treeShown()) return false;
        saveBackgroundSnapshot(L"solver-review-open.png");
        shelveReview();
        if (locallyVisible(inspector_.handle()) || locallyVisible(output_) || !locallyVisible(rightSplitter_.handle())) return false;
    }
    for (const auto* splitter : {&leftSplitter_, &rightSplitter_}) {   // a hand on the pull-tab, the resize arrows above it
        RECT bar{};
        GetClientRect(splitter->handle(), &bar);
        if (splitter->cursorAt({bar.right / 2, bar.bottom / 2}) != IDC_HAND || splitter->cursorAt({bar.right / 2, 4}) != IDC_SIZEWE) return false;
    }
    RECT full{};
    GetWindowRect(window_, &full);
    press(kSystemTabFirstId);
    SetWindowPos(window_, nullptr, 0, 0, scalePixels(window_, 760), scalePixels(window_, 780), SWP_NOZORDER | SWP_NOACTIVATE | SWP_NOMOVE);
    for (int attempt = 0; attempt < 100; ++attempt) { solver_.pollSystemInspection(); Sleep(12); }   // the board and parameters load
    saveBackgroundSnapshot(L"solver-small-window.png");
    press(kSystemTabFirstId + 1);   // three plots of initial conditions, with a scroll bar below them
    for (int attempt = 0; attempt < 100; ++attempt) { solver_.pollSystemInspection(); Sleep(12); }
    saveBackgroundSnapshot(L"solver-small-window-plots.png");
    SetWindowPos(window_, nullptr, 0, 0, full.right - full.left, full.bottom - full.top, SWP_NOZORDER | SWP_NOACTIVATE | SWP_NOMOVE);
    return treeShown();
}

bool Workbench::checkPostprocessWithoutSource() {
    if (!solverActive_ || !arguments_.initialSource.empty()) return true;
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kPostTabId, BN_CLICKED), 0);
    if (solverActive_ || !postCreated_ || !post_.source().empty()) return false;
    const HWND plan = GetDlgItem(window_, kPostPlanId);
    const HWND run = GetDlgItem(window_, kPostRunId);
    const HWND source = GetDlgItem(window_, kPostSourceId);
    if (!plan || !run || !source || IsWindowEnabled(plan) || IsWindowEnabled(run)) return false;
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kPostRunId, BN_CLICKED), 0);
    if (taskActive_) return false;
    for (const int id : {dsl::kLocalOnlyId, dsl::kAddStorageId}) if (!locallyVisible(GetDlgItem(window_, id))) return false;
    if (!checked(GetDlgItem(window_, dsl::kLocalOnlyId))) return false;
    for (const int id : {kPostPlanId, kPostRunId}) if (!locallyVisible(GetDlgItem(window_, id))) return false;
    saveBackgroundSnapshot(L"postprocessor.png");
    for (const auto state : {BST_UNCHECKED, BST_CHECKED}) {   // either way the archive list is read again
        SendMessageW(GetDlgItem(window_, dsl::kLocalOnlyId), BM_SETCHECK, state, 0);
        SendMessageW(window_, WM_COMMAND, MAKEWPARAM(dsl::kLocalOnlyId, BN_CLICKED), 0);
        pollTask();
        if (!taskActive_ || dsl::localArchivesOnly() != (state == BST_CHECKED)) return false;
        for (int attempt = 0; attempt < 3000 && taskActive_; ++attempt) { pollTask(); Sleep(20); }
        if (taskActive_ || page_ != AppPage::postprocessor) return false;
    }
    SetWindowTextW(source, L"sample.npz");
    if (!IsWindowEnabled(plan) || !IsWindowEnabled(run)) return false;
    SetWindowTextW(source, L"");
    if (IsWindowEnabled(plan) || IsWindowEnabled(run)) return false;
    SendMessageW(window_, WM_COMMAND, MAKEWPARAM(kSolverTabId, BN_CLICKED), 0);
    return solverActive_;
}

void Workbench::saveBackgroundSnapshot(const wchar_t* filename,HWND of) {
    const HWND root=of?of:window_;
    RECT area{};GetClientRect(root,&area);
    Gdiplus::Bitmap bitmap(std::max(1L,area.right),std::max(1L,area.bottom),PixelFormat32bppARGB);
    Gdiplus::Graphics graphics(&bitmap);graphics.Clear(dsl::theme::color(dsl::theme::background));
    HDC dc=graphics.GetHDC();if(!of)paint(dc);Snapshot snapshot{root,dc};
    EnumChildWindows(root,paintChild,reinterpret_cast<LPARAM>(&snapshot));graphics.ReleaseHDC(dc);
    UINT count=0,bytes=0;Gdiplus::GetImageEncodersSize(&count,&bytes);
    std::vector<unsigned char> storage(bytes);
    auto* codecs=reinterpret_cast<Gdiplus::ImageCodecInfo*>(storage.data());
    Gdiplus::GetImageEncoders(count,bytes,codecs);
    std::filesystem::create_directories(arguments_.backend.cache);
    const auto output=arguments_.backend.cache/filename;
    for(UINT index=0;index<count;++index)if(wcscmp(codecs[index].MimeType,L"image/png")==0){
        if(bitmap.Save(output.c_str(),&codecs[index].Clsid)!=Gdiplus::Ok)
            throw std::runtime_error("Unable to save hidden Solver snapshot");
        return;
    }
    throw std::runtime_error("PNG encoder unavailable");
}

void Workbench::finishBackgroundCheck(int status,const std::wstring& error) {
    KillTimer(window_,5051);
    std::wstring finalError=error;
    RECT system{},control{},rail{};
    // Solver, Viewer, Post-processor, Assistant; the editor's tabs are checked with a system open.
    GetWindowRect(viewerTab_,&system);
    GetWindowRect(postTab_,&control);
    GetWindowRect(assistantTab_,&rail);
    RECT solverTab{};GetWindowRect(solverTab_,&solverTab);
    const bool ordered=solverTab.right<=system.left&&system.right<=control.left&&control.right<=rail.left;
    const bool stagesFocusable=tabStop(GetDlgItem(window_,kSolverSystemPageId))&&tabStop(GetDlgItem(window_,kSolverControlPageId));
    // The systems' tabs stand upright, right of the tree; the review pane starts shelved.
    GetWindowRect(addSystem_,&control);GetWindowRect(GetDlgItem(window_,kSolveTreeId),&rail);
    const bool panesSeparated=control.bottom-control.top>control.right-control.left&&rail.right<=control.left
        &&!locallyVisible(reviewRailTitle_)&&!locallyVisible(output_);
    const bool tooltips=headerTooltip_&&SendMessageW(headerTooltip_,TTM_GETTOOLCOUNT,0,0)>=2;
    if(status==0&&(!ordered||!stagesFocusable||!panesSeparated||!tooltips)){
        status=1;finalError=L"Solver workflow accessibility or pane layout contract failed";
    }
    std::filesystem::create_directories(arguments_.backend.cache);
    try{saveBackgroundSnapshot(L"solver-main.png");}
    catch(const std::exception& exception){status=1;finalError=dsl::wide(exception.what());}
    bool systemPicker=false;
    if(status==0){
        try{systemPicker=checkSystemPicker();}
        catch(const std::exception& exception){finalError=dsl::wide(exception.what());}
        if(!systemPicker){status=1;if(finalError.empty())finalError=L"System library interaction check failed";}
    }
    bool postprocessWithoutSource=false;
    if(status==0){
        try{postprocessWithoutSource=checkPostprocessWithoutSource();}
        catch(const std::exception& exception){finalError=dsl::wide(exception.what());}
        if(!postprocessWithoutSource){status=1;if(finalError.empty())finalError=L"Post-processor empty source check failed";}
    }
    bool appTabs=false;
    if(status==0){
        try{appTabs=checkAppTabs();}
        catch(const std::exception& exception){finalError=dsl::wide(exception.what());}
        if(!appTabs){status=1;if(finalError.empty())finalError=L"Viewer, Assistant or data tree tab check failed";}
    }
    dsl::json::Value::Object result{{"schema","dynsyslab.compute.workbench-check/v1"},
        {"process_id",static_cast<double>(GetCurrentProcessId())},
        {"status",static_cast<double>(status)},{"error",dsl::narrow(finalError)},
        {"catalog_items",static_cast<double>(catalog_.items.size())},
        {"control_page_ms",controlPageMilliseconds_},{"krom_list_ms",kromListMilliseconds_},
        {"visible",IsWindowVisible(window_)!=FALSE},{"solver_active",solverActive_},
        {"workflow_ordered",ordered},{"workflow_tabstops",stagesFocusable},
        {"panes_separated",panesSeparated},{"system_picker",systemPicker},{"app_tabs",appTabs},
        {"postprocess_without_source",postprocessWithoutSource},{"header_tooltip_count",static_cast<double>(
            headerTooltip_?SendMessageW(headerTooltip_,TTM_GETTOOLCOUNT,0,0):0)}};
    std::ofstream output(arguments_.backend.cache/L"workbench-check.json",std::ios::binary);
    output << dsl::json::dump(result);
    output.close();
    if (status == 0) SendMessageW(window_, WM_CLOSE, 0, 0);
    else PostQuitMessage(status);
}

}  // namespace dsl::compute
