// The window's tabs. Along the top: Solver, Viewer, Post-processor, Assistant. Down the left of the Solver: one tab for each
// system of the batch, then "System+", which opens the system library for a new one.
#include "dynsyslab_compute/Workbench.hpp"

#include "AssistantWindow.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/RedrawHold.hpp"
#include "dynsyslab_viewer/RuntimePaths.hpp"
#include "dynsyslab_viewer/Workbench.hpp"

#include <commctrl.h>
#include <windowsx.h>

#include <algorithm>
#include <stdexcept>

namespace dsl::compute {
namespace {

// A click on the cross of a system tab, pressed and let go on it, closes the system; the rest of the tab is the button it is.
LRESULT CALLBACK crossOfTab(HWND tab, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR, DWORD_PTR) {
    const auto onCross = [&] {
        RECT area{};
        GetClientRect(tab, &area);
        const RECT cross = dsl::folderTabCross(area);
        return PtInRect(&cross, {GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)}) != FALSE;
    };
    if ((message == WM_LBUTTONDOWN || message == WM_LBUTTONDBLCLK) && onCross()) {
        SetWindowLongPtrW(tab, GWLP_USERDATA, 1);
        SetCapture(tab);
        return 0;
    }
    if (GetWindowLongPtrW(tab, GWLP_USERDATA)) {
        if (message == WM_CAPTURECHANGED) SetWindowLongPtrW(tab, GWLP_USERDATA, 0);
        if (message == WM_MOUSEMOVE) return 0;
        if (message == WM_LBUTTONUP) {
            ReleaseCapture();
            if (onCross()) PostMessageW(GetParent(tab), WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(tab), kCloseSystemTab), reinterpret_cast<LPARAM>(tab));
            return 0;
        }
    }
    if (message == WM_NCDESTROY) RemoveWindowSubclass(tab, crossOfTab, 1);
    return DefSubclassProc(tab, message, wparam, lparam);
}

}  // namespace

void Workbench::hideWorkspaces() {
    solver_.showEditor(false);
    solver_.showJobActions(false);
    solveContext_.show(false); if (postCreated_) post_.show(false);
    solveJobs_.show(false);
    for (HWND control : {navigation_.handle(), search_, refresh_}) ShowWindow(control, SW_HIDE);
    for (const auto& tab : systemTabs_) ShowWindow(tab.button, SW_HIDE);
    ShowWindow(addSystem_, SW_HIDE);
}

void Workbench::setTab(bool solver) {
    const dsl::RedrawHold hold(window_);
    if (!solver && !ensurePostPanel()) return;
    if (solverActive_ && !solver) storeActiveSolve();
    page_ = solver ? AppPage::solver : AppPage::postprocessor;
    solverActive_ = solver;
    hideWorkspaces();
    if (postCreated_) post_.show(!solver);
    solver_.showJobActions(solver);
    if (solver) selectSolveNode();
    else {
        ensureArchiveNavigation();
        if (!taskActive_ && post_.source().empty()) SetWindowTextW(status_,
            L"Select an archived trajectory or KROM, or enter a source path.");
    }
    layout();
}

// Where K-ROMs of the Koopman spectrum tab go; a check leaves the archives alone.
std::filesystem::path Workbench::extractedKroms() const {
    return arguments_.backgroundCheck ? arguments_.backend.cache / L"check-archives" : arguments_.backend.archiveRoot;
}

std::size_t Workbench::registerKrom(const std::filesystem::path& krom) {
    const auto source = krom.u8string();
    auto& known = registry_.kroms;
    auto at = std::find_if(known.begin(), known.end(), [&](const auto& item) { return item.source == source; });
    if (at == known.end())
        at = known.insert(known.end(), {krom.stem().u8string(), source, solver_.systemLabel()});
    return static_cast<std::size_t>(at - known.begin());
}

// A K-ROM made on the Koopman spectrum tab: offered to the controllers at once, and the archive list is read again.
void Workbench::addKrom(const std::filesystem::path& krom, dsl::SpectrumUse use) {
    const auto index = registerKrom(krom);
    if (use == dsl::SpectrumUse::estimation) solver_.useInEstimation(index);
    else solver_.addKrom(index, use == dsl::SpectrumUse::control);
    if (use != dsl::SpectrumUse::keep) storeActiveSolve();
    SetWindowTextW(status_, use == dsl::SpectrumUse::control ? L"K-ROM extracted; the controller uses it"
        : use == dsl::SpectrumUse::estimation ? L"K-ROM extracted with its echo and state readouts; the estimator uses it" : L"K-ROM extracted");
    readArchiveAgain(krom.filename().wstring());
}

// The controller's K-ROM with an input map fitted to it on the Control page.
void Workbench::useInputMap(const std::filesystem::path& krom, const std::string& map) {
    solver_.useInputMap(registerKrom(krom), map);
    storeActiveSolve();
    SetWindowTextW(status_, L"Input map extracted; the controller uses it");
    readArchiveAgain(krom.filename().wstring());
}

void Workbench::readArchiveAgain(const std::wstring& made) {
    if (taskActive_ || arguments_.backgroundCheck) return;
    taskActive_ = true;
    beginProgress(false);
    task_ = std::async(std::launch::async, [this, name = made] {
        TaskResult result;
        result.refresh = true;
        result.text = L"Extracted " + name;
        collectTaskCatalog(result);
        return result;
    });
}

void Workbench::showPane(AppPage page) {
    const bool viewer = page == AppPage::viewer;
    std::optional<dsl::RedrawHold> hold(window_);
    if (solverActive_) storeActiveSolve();
    if (!viewer && !assistantPane_) assistantPane_ = createAssistantPane(window_, kAssistantPaneId, !arguments_.backgroundCheck,
        [this](const std::filesystem::path& archive) { showInViewer(archive); });
    const HWND pane = viewer ? ensureViewer() : assistantPane_;
    if (!pane) {
        SetWindowTextW(status_, viewer ? L"The Viewer could not be opened" : L"The Assistant could not be opened");
        return;
    }
    page_ = page;
    hideWorkspaces();
    layout();
    hold.reset();
    SetFocus(pane);
}

// A new Viewer starts on `source` itself (the launch request names the figure), so it never builds the default first figure
// of the archive only to be moved afterwards.
HWND Workbench::ensureViewer(const std::filesystem::path& source) {
    if (viewer_) return viewer_->pane();
    dsl::WorkbenchArguments arguments;
    arguments.initialSource = source;
    const auto& backend = arguments_.backend;
    arguments.backend.projectRoot = backend.projectRoot;
    arguments.backend.archiveRoot = backend.archiveRoot;
    arguments.backend.catalog = backend.catalog;
    const auto paths = dsl::discoverRuntimePaths(L"Viewer", backend.projectRoot, backend.archiveRoot,
        backend.cache.parent_path() / L"Viewer");
    arguments.backend.cache = paths.cacheRoot;
    if (!arguments_.backgroundCheck) arguments.preferences = paths.preferencesRoot;
    viewer_ = std::make_unique<dsl::Workbench>(std::move(arguments));
    if (viewer_->createPane(window_, kViewerPaneId, [this](const std::filesystem::path& source) { postprocess(source); }))
        return viewer_->pane();
    viewer_.reset();
    return nullptr;
}

void Workbench::showInViewer(const std::filesystem::path& source) {
    const bool fresh = !viewer_;
    if (!ensureViewer(source)) return;
    if (!fresh) viewer_->show(source);
    showPane(AppPage::viewer);
}

void Workbench::postprocess(const std::filesystem::path& source) {
    setTab(false);
    if (!postCreated_) return;
    arguments_.initialSource = source;
    selectInitialArchive();
    if (post_.source() != source) post_.setSource(source);
}

bool Workbench::appTabActive(int id) const {
    return (id == kSolverTabId && page_ == AppPage::solver) || (id == kPostTabId && page_ == AppPage::postprocessor)
        || (id == kViewerId && page_ == AppPage::viewer) || (id == kAssistantId && page_ == AppPage::assistant);
}

bool Workbench::systemTabActive(int id) const {
    const auto node = solveJobs_.selectedNode();
    if (!node || node->kind == SolveNodeKind::batch) return false;
    if (id == kAddSystemId) return solver_.systemLibraryVisible();
    const auto index = static_cast<std::size_t>(id - kSystemTabFirstId);
    return index < systemTabs_.size() && !solver_.systemLibraryVisible()
        && systemTabs_[index].system == SolveSystemAddress{node->batch, node->system};
}

// One tab for every configured system of the selected batch; a system still being chosen is the System+ tab.
void Workbench::updateSystemTabs() {
    const auto node = solveJobs_.selectedNode();
    const auto* batch = node ? solveJobs_.batch(node->batch) : nullptr;
    std::size_t used = 0;
    for (std::size_t index = 0; batch && index < batch->systems.size() && used < kSystemTabLimit; ++index) {
        const auto& draft = batch->systems[index];
        if (draft.jobJson.empty()) continue;
        if (used == systemTabs_.size()) {
            systemTabs_.push_back({makeButton(window_, kSystemTabFirstId + static_cast<int>(used), L"", fonts_.body), {}});
            SetWindowSubclass(systemTabs_.back().button, crossOfTab, 1, 0);
        }
        auto& tab = systemTabs_[used++];
        tab.system = {node->batch, index};
        const auto definition = std::find_if(registry_.systems.begin(), registry_.systems.end(),
            [&](const auto& system) { return system.label == draft.label; });
        const auto title = definition != registry_.systems.end() && definition->name == "rpe"
            ? std::wstring(L"RPE") : dsl::wide(draft.label);   // the usual name of the Rayleigh-Plesset equation
        if (windowText(tab.button) != title) SetWindowTextW(tab.button, title.c_str());
    }
    for (std::size_t extra = used; extra < systemTabs_.size(); ++extra) DestroyWindow(systemTabs_[extra].button);
    systemTabs_.resize(used);
}

void Workbench::layoutSystemTabs(int x, int y, int width, int height) {
    const int gap = scalePixels(window_, 3), add = scalePixels(window_, 86), least = scalePixels(window_, 54);
    HDC dc = GetDC(window_);
    const auto old = SelectObject(dc, fonts_.body);
    std::vector<int> lengths;
    int total = 0;
    for (const auto& tab : systemTabs_) {
        const auto title = windowText(tab.button);
        SIZE size{};
        GetTextExtentPoint32W(dc, title.c_str(), static_cast<int>(title.size()), &size);
        lengths.push_back(std::clamp(static_cast<int>(size.cx) + scalePixels(window_, 52), scalePixels(window_, 76), scalePixels(window_, 234)));
        total += lengths.back() + gap;
    }
    SelectObject(dc, old);
    ReleaseDC(window_, dc);
    const int room = height - add;
    int at = y;
    for (std::size_t index = 0; index < systemTabs_.size(); ++index) {
        const int tab = total > room ? std::max(least, static_cast<int>(1.0 * lengths[index] * room / total) - gap) : lengths[index];
        const bool fits = at + tab + gap <= y + room;
        if (fits) MoveWindow(systemTabs_[index].button, x, at, width, tab, TRUE);
        ShowWindow(systemTabs_[index].button, fits ? SW_SHOW : SW_HIDE);   // the rest are in the data tree
        InvalidateRect(systemTabs_[index].button, nullptr, FALSE);
        if (fits) at += tab + gap;
    }
    MoveWindow(addSystem_, x, at, width, add, TRUE);
    ShowWindow(addSystem_, SW_SHOW);
    InvalidateRect(addSystem_, nullptr, FALSE);
}

void Workbench::openSystem(const SolveSystemAddress& system) {
    const dsl::RedrawHold hold(window_);
    storeActiveSolve();
    solveJobs_.select({SolveNodeKind::system, system.batch, system.system, 0, 0});
    solveJobs_.dropUnconfigured();
    activeSolveSystem_.reset();
    selectSolveNode();
}

// Out of the data tree with its clusters and trajectories, as Del does there; archives are not touched.
void Workbench::closeSystem(const SolveSystemAddress& system) {
    const dsl::RedrawHold hold(window_);
    storeActiveSolve();
    solveJobs_.removeSystem(system);
    activeSolveSystem_.reset();
    selectSolveNode();
}

// System+: the library for a new system of the batch, or for the one still waiting for a choice.
void Workbench::addSystemTab() {
    const dsl::RedrawHold hold(window_);
    storeActiveSolve();
    const auto node = solveJobs_.selectedNode();
    const std::size_t batch = node ? node->batch : 0;
    if (const auto* drafts = solveJobs_.batch(batch))
        for (std::size_t index = 0; index < drafts->systems.size(); ++index)
            if (drafts->systems[index].jobJson.empty()) {
                solveJobs_.select({SolveNodeKind::system, batch, index, 0, 0});
                activeSolveSystem_.reset();
                selectSolveNode();
                return;
            }
    editSolveTree(kAddSystemId);
}

void Workbench::cancelNewSystem() {
    const auto node = solveJobs_.selectedNode();
    if (!node) return;
    const auto& batches = solveJobs_.batches();
    for (std::size_t back = 0; back < batches.size(); ++back) {   // this batch, else the nearest before it
        const auto batch = (node->batch + batches.size() - back) % batches.size();
        for (std::size_t index = batches[batch].systems.size(); index-- > 0;)
            if (!batches[batch].systems[index].jobJson.empty()) { openSystem({batch, index}); return; }
    }
}

}  // namespace dsl::compute
