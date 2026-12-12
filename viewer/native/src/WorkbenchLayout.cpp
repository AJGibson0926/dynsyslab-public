#include "dynsyslab_viewer/Workbench.hpp"

#include <dynsyslab/core/Json.hpp>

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
    HDWP transaction = BeginDeferWindowPos(static_cast<int>(placements.size()));
    for (const auto& item : placements) {
        if (!transaction) break;
        transaction = DeferWindowPos(transaction, item.window, nullptr,
            item.x, item.y, std::max(1, item.width), std::max(1, item.height),
            common | item.visibility);
    }
    const bool committed = transaction && EndDeferWindowPos(transaction);
    if (!committed) {
        for (const auto& item : placements)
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
    const int headerHeight = ui.headerHeight;
    const int toolbarHeight = ui.toolbarHeight;
    const int searchHeight = ui.toolbarHeight;
    const int sortHeight = ui.toolbarHeight;
    const int tabHeight = theme::scalePixels(window_, 34);
    const int viewTop = headerHeight + tabHeight + ui.compactGap;
    const int searchGap = ui.compactGap;
    const int bottomMargin = ui.margin;
    const int topControlY = theme::scalePixels(window_, 8);
    const int topControlHeight = ui.toolbarHeight;
    constexpr int splitterWidth = 8;
    HorizontalPaneConstraints constraints;
    // The tree column is as wide as the user dragged it (48 px, an icon strip, up to 600 px, leaving
    // the plot 320 px), or shelved behind the splitter's pull-tab. The inspector sits below the tree
    // when the window is wide and the column can hold it.
    const int maximumColumn = std::max(0, std::min(theme::scalePixels(window_, 600),
        width - 2 * margin - constraints.gap - theme::scalePixels(window_, 320)));
    const int leftColumnWidth = treeCollapsed_ ? 0
        : std::clamp(navigationWidth_, std::min(theme::scalePixels(window_, 48), maximumColumn), maximumColumn);
    struct { bool inspectorVisible; } panes{width >= 1180 && leftColumnWidth >= theme::scalePixels(window_, 200)};
    leftSplitter_.setCollapsed(treeCollapsed_);
    const int centerX = margin + leftColumnWidth + constraints.gap;
    const int centerWidth = std::max(0, width - centerX - margin);
    const int plotToolbarHeight = std::min(plotDragToolbar_.preferredHeight(centerWidth),
        std::max(toolbarHeight * 2, height - viewTop - toolbarHeight - bottomMargin - theme::scalePixels(window_, 160)));

    const int viewWidth = std::max(theme::scalePixels(window_, 100),
        std::min(theme::scalePixels(window_, 250),
            centerWidth - theme::scalePixels(window_, 252)));
    const int contentHeight = height - headerHeight - bottomMargin;
    const int inspectorGap = ui.compactGap;
    const int inspectorHeight = panes.inspectorVisible
        ? std::clamp(contentHeight * 28 / 100,
            theme::scalePixels(window_, 190), theme::scalePixels(window_, 340)) : 0;
    const int treeHeight = contentHeight - searchHeight - searchGap
        - sortHeight - searchGap
        - (panes.inspectorVisible ? inspectorGap + inspectorHeight : 0);
    const int searchY = headerHeight;
    const int sortY = searchY + searchHeight + searchGap;
    const int treeY = sortY + sortHeight + searchGap;
    const int inspectorY = treeY + treeHeight + inspectorGap;
    const int refreshWidth = theme::scalePixels(window_, 40);
    const int sortWidth = theme::scalePixels(window_, 40);
    const int sortControlGap = theme::scalePixels(window_, 6);
    const int helpWidth = theme::scalePixels(window_, 110);
    const int saveWidth = theme::scalePixels(window_, 86);
    const int copyWidth = theme::scalePixels(window_, 88);
    const int axesWidth = theme::scalePixels(window_, 64);
    const int addPanelWidth = theme::scalePixels(window_, 78);
    const int compareWidth = theme::scalePixels(window_, 76);
    const int computeWidth = theme::scalePixels(window_, 104);
    const int actionGap = theme::scalePixels(window_, 8);
    int actionRight = width - margin;
    auto actionX = [&](int itemWidth) {
        actionRight -= itemWidth;
        const int result = actionRight;
        actionRight -= actionGap;
        return result;
    };
    const int helpX = actionX(helpWidth);
    const int saveX = actionX(saveWidth);
    const int copyX = actionX(copyWidth);
    const int axesX = actionX(axesWidth);
    const int addPanelX = actionX(addPanelWidth);
    const int compareX = actionX(compareWidth);
    const int computeX = actionX(computeWidth);
    const bool sheetControls = showSweepSheetControls();
    const int pageWidth = theme::scalePixels(window_, sheetControls ? 75 : 170);
    const int pageRightReserve = theme::scalePixels(window_, sheetControls ? 304 : 244);
    const int sheetAxisWidth = theme::scalePixels(window_, 123);
    const int sheetArrow = theme::scalePixels(window_, 24);
    const int pageX = centerX + centerWidth - pageRightReserve;
    const UINT sheetVisibility = sheetControls ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const int previousWidth = theme::scalePixels(window_, 30);
    const int nextWidth = theme::scalePixels(window_, 30);
    const int previousOffset = theme::scalePixels(window_, 68);
    const int nextOffset = theme::scalePixels(window_, 33);
    const bool krom = selected_ >= 0 && catalog_.items[static_cast<std::size_t>(selected_)].kind == "krom";
    // A sweep view names its sweeps on the plot and the job board: no selection label above it.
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
    const UINT pageVisibility = plots_.verticallyScrollable() ? SWP_HIDEWINDOW : SWP_SHOWWINDOW;
    const UINT inspectorVisibility = panes.inspectorVisible ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    // A narrow column keeps the tree and hides what does not fit; a shelved one hides all of it.
    const UINT treeVisibility = leftColumnWidth > 0 ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT sortVisibility = leftColumnWidth >= 3 * sortWidth + 2 * sortControlGap ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const UINT searchVisibility = leftColumnWidth >= refreshWidth + searchGap + theme::scalePixels(window_, 60)
        ? SWP_SHOWWINDOW : SWP_HIDEWINDOW;
    const int leftSplitterCenter = margin + leftColumnWidth + constraints.gap / 2;
    applyLayout(window_, {
        {help_, helpX, topControlY, helpWidth, topControlHeight},
        {save_, saveX, topControlY, saveWidth, topControlHeight},
        {copy_, copyX, topControlY, copyWidth, topControlHeight},
        {axes_, axesX, topControlY, axesWidth, topControlHeight},
        {addPanel_, addPanelX, topControlY, addPanelWidth, topControlHeight},
        {compare_, compareX, topControlY, compareWidth, topControlHeight},
        {compute_, computeX, topControlY, computeWidth, topControlHeight},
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
            headerHeight, splitterWidth,
            height - headerHeight - bottomMargin},
        {phaseContext_, centerX + centerWidth - theme::scalePixels(window_, 120), headerHeight,
            theme::scalePixels(window_, 120), tabHeight, static_cast<UINT>(krom ? SWP_HIDEWINDOW : SWP_SHOWWINDOW)},
        {mainTab_, centerX, headerHeight, theme::scalePixels(window_, 118), tabHeight},
        {observablesTab_, centerX + theme::scalePixels(window_, 125), headerHeight,
            theme::scalePixels(window_, 166), tabHeight, static_cast<UINT>(krom ? SWP_HIDEWINDOW : SWP_SHOWWINDOW)},
        {selectionContext_, centerX + theme::scalePixels(window_, 304), headerHeight,
            std::max(1, centerWidth - theme::scalePixels(window_, 436)), tabHeight,
            static_cast<UINT>(krom || sweepView ? SWP_HIDEWINDOW : SWP_SHOWWINDOW)},
        {viewSelect_, centerX, viewTop, viewWidth, toolbarHeight * 8},
        {workerSelect_, workerX, viewTop, workerWidth, toolbarHeight * 8, workerVisibility},
        {addWorker_, workerX + workerWidth + workerGap, viewTop, addWorkerWidth,
            toolbarHeight - theme::scalePixels(window_, 4), workerVisibility},
        {workerDefaults_, workerX + workerWidth + addWorkerWidth + 2 * workerGap, viewTop, defaultWorkersWidth,
            toolbarHeight - theme::scalePixels(window_, 4), workerVisibility},
        {previousSheetAxis_, pageX, viewTop, sheetArrow, toolbarHeight - theme::scalePixels(window_, 4), sheetVisibility},
        {sheetAxisLabel_, pageX + sheetArrow, viewTop, sheetAxisWidth, toolbarHeight, sheetVisibility},
        {nextSheetAxis_, pageX + sheetArrow + sheetAxisWidth, viewTop, sheetArrow,
            toolbarHeight - theme::scalePixels(window_, 4), sheetVisibility},
        {pageSelect_, sheetControls ? pageX + 3 * sheetArrow + sheetAxisWidth : pageX, viewTop, pageWidth,
            toolbarHeight * 7, pageVisibility},
        {previous_, sheetControls ? pageX + 2 * sheetArrow + sheetAxisWidth : centerX + centerWidth - previousOffset,
            viewTop, sheetControls ? sheetArrow : previousWidth, toolbarHeight - theme::scalePixels(window_, 4), pageVisibility},
        {next_, sheetControls ? pageX + 3 * sheetArrow + sheetAxisWidth + pageWidth : centerX + centerWidth - nextOffset,
            viewTop, sheetControls ? sheetArrow : nextWidth, toolbarHeight - theme::scalePixels(window_, 4), pageVisibility},
        {plotDragToolbar_.handle(), centerX, viewTop + toolbarHeight,
            centerWidth, plotToolbarHeight},
        {plots_.handle(), centerX, viewTop + toolbarHeight + plotToolbarHeight,
            centerWidth, height - viewTop - toolbarHeight - plotToolbarHeight - bottomMargin},
        {inspector_.handle(), margin, inspectorY, leftColumnWidth,
            inspectorHeight, inspectorVisibility}
    });
}

// Preferences: the tree column's width and whether it is shelved, across sessions.
void Workbench::loadLayoutPreferences() {
    try {
        const auto path = arguments_.preferences / L"viewer-layout.json";
        std::error_code error;
        if (arguments_.preferences.empty() || !std::filesystem::exists(path, error)) return;
        const auto document = dynsyslab::core::json::load(path.wstring());
        navigationWidth_ = std::clamp(static_cast<int>(document.at("tree_width").number(240.0)), 48, 1200);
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
