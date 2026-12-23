#include "dynsyslab_viewer/Workbench.hpp"
#include "SectionPlot.hpp"
#include "TorusLegend.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/Settings.hpp>

#include <algorithm>
#include <fstream>
#include <vector>

namespace dsl {
namespace {

struct Placement {
    HWND window{};
    int x{}, y{}, width{}, height{};
    UINT visibility{};
};

void applyLayout(HWND parent, const std::vector<Placement>& placements) {
    constexpr UINT common = SWP_NOZORDER | SWP_NOACTIVATE | SWP_NOOWNERZORDER |
                            SWP_NOREDRAW;
    std::vector<Placement> changed;
    for (const auto& item : placements) {
        if (!item.window) continue;
        RECT bounds{};
        GetWindowRect(item.window, &bounds);
        MapWindowPoints(HWND_DESKTOP, parent, reinterpret_cast<POINT*>(&bounds), 2);
        const bool visible = (GetWindowLongPtrW(item.window, GWL_STYLE) & WS_VISIBLE) != 0;
        const bool visibilityChanged = (item.visibility == SWP_SHOWWINDOW && !visible)
            || (item.visibility == SWP_HIDEWINDOW && visible);
        if (visibilityChanged || bounds.left != item.x || bounds.top != item.y
            || bounds.right - bounds.left != std::max(1, item.width)
            || bounds.bottom - bounds.top != std::max(1, item.height)) changed.push_back(item);
    }
    if (changed.empty()) return;
    HDWP transaction = BeginDeferWindowPos(static_cast<int>(changed.size()));
    for (const auto& item : changed) {
        if (!transaction) break;
        transaction = DeferWindowPos(transaction, item.window, nullptr,
            item.x, item.y, std::max(1, item.width), std::max(1, item.height),
            common | item.visibility);
    }
    const bool committed = transaction && EndDeferWindowPos(transaction);
    if (!committed) {
        for (const auto& item : changed)
            SetWindowPos(item.window, nullptr, item.x, item.y,
                std::max(1, item.width), std::max(1, item.height),
                (common & ~SWP_NOREDRAW) | item.visibility);
    }
    RedrawWindow(parent, nullptr, nullptr,
        RDW_INVALIDATE | RDW_ALLCHILDREN);
}

}  // namespace

void Workbench::layout() {
    if (!window_) return;
    RECT area{};
    GetClientRect(window_, &area);
    const int width = area.right;
    const int height = area.bottom;
    const auto ui = theme::metrics(window_);
    const int margin = ui.margin;
    const int headerHeight = embedded_ ? ui.compactGap : ui.headerHeight;   // a pane's actions are in its owner's row of tabs
    const int toolbarHeight = ui.toolbarHeight;
    const int searchHeight = ui.toolbarHeight;
    const int sortHeight = ui.toolbarHeight;
    const int viewTop = headerHeight;
    const int searchGap = ui.compactGap;
    const int statusHeight = theme::scalePixels(window_, 24);
    const int bottomMargin = ui.compactGap + statusHeight;   // of the middle; the tree's column and the splitter run to the bottom
    const int splitterWidth = theme::scalePixels(window_, 8);
    HorizontalPaneConstraints constraints;
    constraints.gap = theme::scalePixels(window_, 12);
    // The tree column is as wide as the user dragged it (48 px, an icon strip, up to 600 px, leaving
    // the plot 320 px), or shelved behind the splitter's pull-tab. The inspector sits below the tree
    // when the window is wide and the column can hold it.
    const int maximumColumn = std::max(0, std::min(theme::scalePixels(window_, 600),
        width - 2 * margin - constraints.gap - theme::scalePixels(window_, 320)));
    if (navigationWidth_ <= 0) navigationWidth_ = theme::scalePixels(window_, int(dynsyslab::core::settings::number("views", "panes.viewer_tree")));
    const int leftColumnWidth = treeCollapsed_ ? 0
        : std::clamp(navigationWidth_, std::min(theme::scalePixels(window_, 48), maximumColumn), maximumColumn);
    struct { bool inspectorVisible; } panes{width >= 1180 && leftColumnWidth >= theme::scalePixels(window_, 200)};
    leftSplitter_.setCollapsed(treeCollapsed_);
    // The workspaces' tabs stand upright between the splitter and their plots.
    const int tabX = margin + leftColumnWidth + constraints.gap, tabWidth = theme::scalePixels(window_, kSideTabWidth);
    const int centerX = tabX + tabWidth + ui.compactGap;
    const int centerWidth = std::max(0, width - centerX - margin);
    // The plots come first and what sets them follows below: the choices of scale and colours, then the views and pages of an
    // object that has several. The bifurcation diagram keeps its sheets and job board above it.
    const bool bifurcation = activeView_.rfind("sweep_", 0) == 0;
    const bool views = viewChoices_.size() > 1, pages = plots_.pageCount() > 1 && !plots_.verticallyScrollable();
    const int choiceHeight = bifurcation || views || pages ? toolbarHeight : 0;
    const int plotToolbarHeight = std::min(plotDragToolbar_.preferredHeight(centerWidth),
        std::max(toolbarHeight * 2, height - viewTop - choiceHeight - bottomMargin - theme::scalePixels(window_, 160)));
    const int plotHeight = std::max(1, height - viewTop - choiceHeight - plotToolbarHeight - bottomMargin - (bifurcation ? 0 : ui.compactGap));
    const int plotY = bifurcation ? viewTop + choiceHeight + plotToolbarHeight : viewTop;
    const int plotToolbarY = bifurcation ? viewTop + choiceHeight : plotY + plotHeight + ui.compactGap;
    const int choiceY = bifurcation ? viewTop : plotToolbarY + plotToolbarHeight;
    const int trajectoryGap = ui.compactGap;
    const int trajectoryHeader = theme::scalePixels(window_, 34);
    // The trajectory pane: the torus and the Poincare section in equal rectangles, the legend between them.
    const int trajectoryAvailable = std::max(1, plotHeight - trajectoryHeader);
    const int trajectoryWidth = pointTrajectoryPlot_ ? std::max(1, (centerWidth - trajectoryGap) * 2 / 5) : 0;
    const bool sectionShown = pointTrajectoryPlot_ && pointSectionPlot_;
    const int legendHeight = pointTrajectoryPlot_ && pointLegend_ ? std::min(pointLegend_->preferredHeight(), trajectoryAvailable / 3) : 0;
    const int torusHeight = std::max(1, sectionShown ? (trajectoryAvailable - legendHeight - 2 * trajectoryGap) / 2 : trajectoryAvailable);
    const int trajectoryX = centerX + centerWidth - trajectoryWidth;
    const int legendY = plotY + trajectoryHeader + torusHeight + trajectoryGap;
    const int sectionY = legendY + legendHeight + trajectoryGap;
    const int leftPlotWidth = std::max(1, centerWidth - (pointTrajectoryPlot_ ? trajectoryWidth + trajectoryGap : 0));
    const int trajectoryButtonSize = theme::scalePixels(window_, 28);
    const int trayStep = trajectoryButtonSize + trajectoryGap;   // the tray above the torus: reset, play, save, frames
    const UINT trajectoryVisibility = pointTrajectoryPlot_ ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT trajectoryPlayVisibility = pointTrajectoryPlot_ && pointTrajectoryPlayVisible_
        ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;

    const int viewWidth = std::max(theme::scalePixels(window_, 100),
        std::min(theme::scalePixels(window_, 250),
            centerWidth - theme::scalePixels(window_, 252)));
    const int contentHeight = height - headerHeight - ui.compactGap;
    const int storageHeight = leftColumnWidth >= theme::scalePixels(window_, 120) ? storage_.height(leftColumnWidth) : 0;
    const int inspectorGap = ui.compactGap;
    const int inspectorHeight = panes.inspectorVisible
        ? std::clamp(contentHeight * 28 / 100,
            theme::scalePixels(window_, 190), theme::scalePixels(window_, 340)) : 0;
    const int treeHeight = contentHeight - searchHeight - searchGap
        - sortHeight - searchGap - storageHeight
        - (panes.inspectorVisible ? inspectorGap + inspectorHeight : 0);
    const int searchY = headerHeight;
    const int sortY = searchY + searchHeight + searchGap;
    const int treeY = sortY + sortHeight + searchGap;
    const int storageY = treeY + treeHeight + theme::scalePixels(window_, 4);
    const int inspectorY = treeY + treeHeight + storageHeight + inspectorGap;
    const int refreshWidth = theme::scalePixels(window_, 40);
    const int sortWidth = theme::scalePixels(window_, 40);
    const int sortControlGap = theme::scalePixels(window_, 6);
    const bool sheetControls = showSweepSheetControls();
    const int pageWidth = theme::scalePixels(window_, sheetControls ? 92 : 170);
    const int pageRightReserve = theme::scalePixels(window_, sheetControls ? 334 : 244);
    const int sheetAxisWidth = theme::scalePixels(window_, 123);
    const int sheetArrow = theme::scalePixels(window_, 24);
    const int sheetGap = theme::scalePixels(window_, 12);
    const int pageX = centerX + centerWidth - pageRightReserve;
    const UINT sheetVisibility = sheetControls ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const int previousWidth = theme::scalePixels(window_, 30);
    const int nextWidth = theme::scalePixels(window_, 30);
    const int previousOffset = theme::scalePixels(window_, 68);
    const int nextOffset = theme::scalePixels(window_, 33);
    const bool sweepView = plots_.shownSweepPlot() != nullptr;
    const int workerGap = theme::scalePixels(window_, 5);
    const int workerSpace = centerWidth - viewWidth - pageRightReserve - 3 * workerGap;
    const int workerWidth = std::clamp(workerSpace - theme::scalePixels(window_, 195),
        theme::scalePixels(window_, 75), theme::scalePixels(window_, 160));
    const int addWorkerWidth = theme::scalePixels(window_, 82);
    const int defaultWorkersWidth = theme::scalePixels(window_, 108);
    const int workerX = centerX + viewWidth + workerGap;
    const UINT workerVisibility = sweepView && workerSpace >= workerWidth + addWorkerWidth + defaultWorkersWidth
        ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const int etaX = workerVisibility == SWP_SHOWWINDOW
        ? workerX + workerWidth + addWorkerWidth + defaultWorkersWidth + 3 * workerGap : workerX;
    const int etaWidth = std::max(1, pageX - etaX - workerGap);
    const UINT etaVisibility = sweepView && etaWidth >= theme::scalePixels(window_, 145)
        ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT pageVisibility = pages || sheetControls ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT inspectorVisibility = panes.inspectorVisible ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    // A narrow column keeps the tree and hides what does not fit; a shelved one hides all of it.
    const UINT treeVisibility = leftColumnWidth > 0 ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT sortVisibility = leftColumnWidth >= 3 * sortWidth + 2 * sortControlGap ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT searchVisibility = leftColumnWidth >= refreshWidth + searchGap + theme::scalePixels(window_, 60)
        ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const int leftSplitterCenter = margin + leftColumnWidth + constraints.gap / 2;
    std::vector<Placement> placements{
        {status_.handle(), tabX, height - statusHeight, width - tabX, statusHeight},
        {sortDate_, margin, sortY, sortWidth, sortHeight, sortVisibility},
        {sortTrajectories_, margin + sortWidth + sortControlGap, sortY,
            sortWidth, sortHeight, sortVisibility},
        {sortSize_, margin + (sortWidth + sortControlGap) * 2, sortY,
            sortWidth, sortHeight, sortVisibility},
        {navigation_.handle(), margin, treeY, leftColumnWidth, treeHeight, treeVisibility},
        {search_, margin, searchY,
            leftColumnWidth - refreshWidth - searchGap, searchHeight, searchVisibility},
        {refresh_, margin + leftColumnWidth - refreshWidth, searchY,
            refreshWidth, searchHeight, searchVisibility},
        {leftSplitter_.handle(), leftSplitterCenter - splitterWidth / 2,
            headerHeight, splitterWidth, contentHeight},
        {mainTab_, tabX, viewTop, tabWidth, theme::scalePixels(window_, bifurcation ? 132 : 92)},
        {observablesTab_, tabX, viewTop + theme::scalePixels(window_, 95), tabWidth, theme::scalePixels(window_, 132)},
        {viewSelect_, centerX, choiceY, viewWidth, toolbarHeight - theme::scalePixels(window_, 4),
            static_cast<UINT>(views || bifurcation ? SWP_SHOWWINDOW : SWP_HIDEWINDOW)},
        {workerSelect_, workerX, choiceY, workerWidth, toolbarHeight - theme::scalePixels(window_, 4), workerVisibility},
        {addWorker_, workerX + workerWidth + workerGap, choiceY, addWorkerWidth,
            toolbarHeight - theme::scalePixels(window_, 4), workerVisibility},
        {workerDefaults_, workerX + workerWidth + addWorkerWidth + 2 * workerGap, choiceY, defaultWorkersWidth,
            toolbarHeight - theme::scalePixels(window_, 4), workerVisibility},
        {sweepEta_, etaX, choiceY, etaWidth, toolbarHeight - theme::scalePixels(window_, 4), etaVisibility},
        {previousSheetAxis_, pageX, choiceY, sheetArrow, toolbarHeight - theme::scalePixels(window_, 4), sheetVisibility},
        {sheetAxisLabel_, pageX + sheetArrow, choiceY, sheetAxisWidth, toolbarHeight, sheetVisibility},
        {nextSheetAxis_, pageX + sheetArrow + sheetAxisWidth, choiceY, sheetArrow,
            toolbarHeight - theme::scalePixels(window_, 4), sheetVisibility},
        {pageSelect_, sheetControls ? pageX + 3 * sheetArrow + sheetAxisWidth + sheetGap : pageX, choiceY, pageWidth,
            toolbarHeight - theme::scalePixels(window_, 4), pageVisibility},
        {previous_, sheetControls ? pageX + 2 * sheetArrow + sheetAxisWidth + sheetGap : centerX + centerWidth - previousOffset,
            choiceY, sheetControls ? sheetArrow : previousWidth, toolbarHeight - theme::scalePixels(window_, 4), pageVisibility},
        {next_, sheetControls ? pageX + 3 * sheetArrow + sheetAxisWidth + sheetGap + pageWidth : centerX + centerWidth - nextOffset,
            choiceY, sheetControls ? sheetArrow : nextWidth, toolbarHeight - theme::scalePixels(window_, 4), pageVisibility},
        {plotDragToolbar_.handle(), centerX, plotToolbarY,
            centerWidth, plotToolbarHeight},
        {plots_.handle(), centerX, plotY, leftPlotWidth, plotHeight},
        {pointTrajectoryPlot_ ? pointTrajectoryPlot_->handle() : nullptr, trajectoryX,
            plotY + trajectoryHeader, trajectoryWidth, torusHeight, trajectoryVisibility},
        {pointLegend_ ? pointLegend_->handle() : nullptr, trajectoryX, legendY, trajectoryWidth, legendHeight, trajectoryVisibility},
        {sectionShown ? pointSectionPlot_->handle() : nullptr, trajectoryX, sectionY, trajectoryWidth, torusHeight,
            trajectoryVisibility},
        {pointTrajectoryClose_, centerX + centerWidth - trajectoryButtonSize, plotY,
            trajectoryButtonSize, trajectoryButtonSize, trajectoryVisibility},
        {pointViewReset_, trajectoryX, plotY, trajectoryButtonSize, trajectoryButtonSize, trajectoryVisibility},
        {pointTrajectoryPlay_, trajectoryX + trayStep, plotY, trajectoryButtonSize, trajectoryButtonSize, trajectoryPlayVisibility},
        {pointTrajectorySave_, trajectoryX + 2 * trayStep, plotY, trajectoryButtonSize, trajectoryButtonSize, trajectoryPlayVisibility},
        {pointMovieFramesButton_, trajectoryX + 3 * trayStep, plotY, theme::scalePixels(window_, 92), trajectoryButtonSize,
            static_cast<UINT>(pointTrajectoryPlot_ && pointMovieFramesVisible_ ? SWP_SHOWWINDOW : SWP_HIDEWINDOW)},
        {inspector_.handle(), margin, inspectorY, leftColumnWidth,
            inspectorHeight, inspectorVisibility}
    };
    for (const auto& [control, place] : storage_.rows(margin, storageY, leftColumnWidth))
        placements.push_back({control, place.left, place.top, place.right - place.left, place.bottom - place.top,
            static_cast<UINT>(storageHeight ? SWP_SHOWWINDOW : SWP_HIDEWINDOW)});
    applyLayout(window_, placements);
    layoutActions();
}

void Workbench::placeActions(const RECT& where) {
    if (!embedded_ || !actions_) return;
    const bool shown = where.right > where.left && where.bottom > where.top;
    if (shown) MoveWindow(actions_, where.left, where.top, where.right - where.left, where.bottom - where.top, TRUE);
    ShowWindow(actions_, shown ? SW_SHOW : SW_HIDE);
    if (shown) layoutActions();
}

// From the right: those that always apply, then what the shown plots allow. What has no room is left out.
void Workbench::layoutActions() {
    const HWND owner = embedded_ ? actions_ : window_;
    if (!owner) return;
    RECT area{};
    GetClientRect(owner, &area);
    const auto ui = theme::metrics(window_);
    const int y = embedded_ ? 0 : theme::scalePixels(window_, 8), gap = theme::scalePixels(window_, 8);
    const int title = embedded_ ? 0 : theme::scalePixels(window_, 220);   // of the Viewer's own window
    const bool krom = selected_ >= 0 && catalog_.items[static_cast<std::size_t>(selected_)].kind == "krom";
    const bool trajectories = activeView_.rfind("sweep_", 0) != 0, context = !krom && !plots_.selectsEigenvalues();
    std::vector<Placement> placements;
    int right = area.right - (embedded_ ? 0 : ui.margin);
    const auto place = [&](HWND action, int logicalWidth, bool wanted) {
        const int width = theme::scalePixels(window_, logicalWidth);
        const bool fits = right - width >= title;
        placements.push_back({action, std::max(0, right - width), y, width, ui.toolbarHeight, static_cast<UINT>(wanted && fits ? SWP_SHOWWINDOW : SWP_HIDEWINDOW)});
        right -= width + gap;
    };
    for (const auto& [action, width] : {std::pair{help_, 110}, {save_, 86}, {copy_, 88}, {axes_, 64}}) place(action, width, true);
    for (const auto& [action, width] : {std::pair{addPanel_, 78}, {compare_, 76}, {compute_, 104}}) place(action, width, trajectories);
    const int contextRight = right;
    place(phaseContext_, 120, context);
    // The Viewer's own window names the selection; as a pane it has the tree beside it.
    placements.push_back({embedded_ ? nullptr : selectionContext_, title, y, std::max(1, right - title), ui.toolbarHeight,
        static_cast<UINT>(context && trajectories ? SWP_SHOWWINDOW : SWP_HIDEWINDOW)});
    applyLayout(owner, placements);
    placeKromActions(contextRight, y, ui.toolbarHeight);
}

// The strip in the owner's row of tabs hands the buttons' messages to the pane.
LRESULT CALLBACK Workbench::actionStrip(HWND window, UINT message, WPARAM wparam, LPARAM lparam, UINT_PTR, DWORD_PTR pane) {
    if (message == WM_COMMAND || message == WM_DRAWITEM) return SendMessageW(reinterpret_cast<HWND>(pane), message, wparam, lparam);
    if (message == WM_ERASEBKGND) {
        RECT area{};
        GetClientRect(window, &area);
        const auto brush = CreateSolidBrush(theme::background);
        FillRect(reinterpret_cast<HDC>(wparam), &area, brush);
        DeleteObject(brush);
        return 1;
    }
    if (message == WM_PAINT) { PAINTSTRUCT state{}; BeginPaint(window, &state); EndPaint(window, &state); return 0; }
    if (message == WM_NCHITTEST) return HTCLIENT;
    return DefSubclassProc(window, message, wparam, lparam);
}

// Preferences: the tree column's width and whether it is shelved, across sessions.
void Workbench::loadLayoutPreferences() {
    try {
        const auto path = arguments_.preferences / L"viewer-layout.json";
        if (!arguments_.preferences.empty() && !arguments_.backgroundCheck && !arguments_.smokeTest) usePlotSettingsFile(arguments_.preferences.parent_path() / L"plot-settings.json");
        useArchiveViewFile(arguments_.preferences.empty() || arguments_.backgroundCheck || arguments_.smokeTest
            ? std::filesystem::path{} : arguments_.preferences.parent_path() / L"archive-view.json");
        std::error_code error;
        if (arguments_.preferences.empty() || !std::filesystem::exists(path, error)) return;
        const auto document = dynsyslab::core::json::load(path.wstring());
        navigationWidth_ = std::clamp(static_cast<int>(document.at("tree_width").number(dynsyslab::core::settings::number("views", "panes.viewer_tree"))), 48, 1200);
        treeCollapsed_ = document.at("tree_collapsed").boolean(false);
    } catch (const std::exception&) {}
}

void Workbench::saveLayoutPreferences() const {
    if (arguments_.preferences.empty() || arguments_.backgroundCheck || arguments_.smokeTest) return;
    try {
        namespace json = dynsyslab::core::json;
        std::filesystem::create_directories(arguments_.preferences);
        const auto path = arguments_.preferences / L"viewer-layout.json";
        auto temporary = path; temporary += L".tmp";
        {
            std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
            out << json::dump(json::Value(json::Value::Object{{"schema", "dynsyslab.viewer-layout/v1"},
                {"tree_width", static_cast<double>(navigationWidth_)}, {"tree_collapsed", treeCollapsed_}}));
        }
        std::filesystem::rename(temporary, path);
    } catch (const std::exception&) {}
}

}  // namespace dsl
