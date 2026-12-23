#include "dynsyslab_compute/Workbench.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "SolverPageChrome.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/Json.hpp"
#include "dynsyslab_viewer/Workbench.hpp"

#include <commctrl.h>

#include <algorithm>
#include <fstream>
#include <utility>

#include <dynsyslab/core/Settings.hpp>

namespace dsl::compute {
namespace {


}  // namespace

void Workbench::layoutHeader(int width) {
    const auto ui = dsl::theme::metrics(window_);
    const bool tools = page_ == AppPage::solver || page_ == AppPage::postprocessor;
    const int tabH = scalePixels(window_, 34), tabY = ui.headerHeight - tabH;
    int x = ui.margin;
    for (const auto& [tab, logicalWidth] : {std::pair{solverTab_, 104}, {viewerTab_, 104}, {postTab_, 148}, {assistantTab_, 116}}) {
        const int tabW = scalePixels(window_, logicalWidth);
        MoveWindow(tab, x, tabY, tabW, tabH, TRUE);
        x += tabW + scalePixels(window_, 3);
    }
    if (viewer_) {   // the Viewer's own actions
        const int from = x + scalePixels(window_, 12), top = scalePixels(window_, 8);
        viewer_->placeActions(page_ == AppPage::viewer ? RECT{from, top, width - ui.margin, top + ui.toolbarHeight} : RECT{});
    }
    int right = width - ui.margin;
    for (const auto& [tool, logicalWidth] : {std::pair{help_, 40}, {importData_, 96}, {archiveTools_, 102}, {queue_, 96},
             {openJob_, 88}, {saveJob_, 88}}) {
        const int toolW = scalePixels(window_, logicalWidth);
        right -= toolW;
        const bool fits = tools && right > x;
        if (fits) MoveWindow(tool, right, scalePixels(window_, 8), toolW, ui.toolbarHeight, TRUE);
        ShowWindow(tool, fits ? SW_SHOW : SW_HIDE);
        right -= scalePixels(window_, 6);
    }
}

// The bottom of the middle column: Solve, Stop and Propose at the left, then what the program is doing.
int Workbench::activityHeight(bool solver, int width) {
    const auto px = [&](int v) { return scalePixels(window_, v); };
    (void)solver; (void)width;
    return px(34);
}

void Workbench::layoutActivity(int x, int y, int width, int height) {
    const auto px = [&](int v) { return scalePixels(window_, v); };
    const bool browsing = solverActive_ && solver_.systemLibraryVisible(), settings = solverActive_ && !browsing;
    (void)height;
    const int side = px(34), gap = px(6), right = x + width;
    solver_.showJobActions(settings);
    if (settings) solver_.layoutJobActions(x, y, side, gap);
    else if (!solverActive_ && postCreated_) post_.layoutJobActions(x, y, side, gap);
    const bool actions = settings || (!solverActive_ && postCreated_);
    const int stop = x + (actions ? side + gap : 0);
    MoveWindow(cancelTask_, stop, y, side, side, TRUE);
    const int barW = std::min(px(150), width / 5), labelW = std::min(px(96), width / 6), bar = right - barW,
        words = x + (actions ? 3 : 1) * (side + gap) + gap;
    MoveWindow(status_, words, y + px(9), std::max(px(40), bar - labelW - 2 * gap - words), px(17), TRUE);
    MoveWindow(progressLabel_, bar - gap - labelW, y + px(9), labelW, px(17), TRUE);
    MoveWindow(progress_, bar, y + px(11), barW, px(12), TRUE);
    moveActionTips();
}

void Workbench::layout() {
    RECT area{}; GetClientRect(window_, &area);
    const int w = area.right, h = area.bottom;
    const auto ui = dsl::theme::metrics(window_);
    const auto px = [&](int v) { return scalePixels(window_, v); };
    const int margin = ui.margin, gap = ui.gap, header = ui.headerHeight, splitterWidth = px(8);
    if (!paneWidthsInitialized_) {
        navigationWidth_ = px(int(dynsyslab::core::settings::number("views", "panes.workbench_tree")));
        inspectorWidth_ = px(int(dynsyslab::core::settings::number("views", "panes.workbench_review")));
        paneWidthsInitialized_ = true;
    }
    layoutHeader(w);
    const bool pane = page_ == AppPage::viewer || page_ == AppPage::assistant;
    for (const auto& [control, shown] : {std::pair{viewer_ ? viewer_->pane() : HWND{}, page_ == AppPage::viewer},
             {assistantPane_, page_ == AppPage::assistant}}) {
        if (!control) continue;
        if (shown) MoveWindow(control, 0, header, w, std::max(0, h - header), TRUE);
        ShowWindow(control, shown ? SW_SHOW : SW_HIDE);
    }
    for (HWND control : {status_, progressLabel_, cancelTask_}) ShowWindow(control, pane ? SW_HIDE : SW_SHOW);
    ShowWindow(progress_, !pane && progressShown_ ? SW_SHOW : SW_HIDE);
    leftSplitter_.show(!pane);
    const bool archive = !pane && !solverActive_ && !navigationCollapsed_;
    if (pane) {
        rightSplitter_.show(false);
        for (HWND control : {reviewRailTitle_, inspector_.handle(), output_}) ShowWindow(control, SW_HIDE);
        for (const auto& [control, place] : storage_.rows(0, 0, 1)) ShowWindow(control, SW_HIDE);
        InvalidateRect(window_, nullptr, FALSE);
        return;
    }
    // Both side columns and the splitters run to the bottom of the window.
    const int top = header + px(8), bottom = h - px(8);
    const bool browsing = solverActive_ && solver_.systemLibraryVisible();
    dsl::HorizontalPaneConstraints constraints;
    constraints.totalWidth = w; constraints.margin = margin; constraints.gap = gap;
    constraints.desiredNavigationWidth = navigationWidth_;
    constraints.desiredInspectorWidth = inspectorWidth_;
    constraints.minimumNavigationWidth = px(190);
    constraints.maximumNavigationWidth = px(480);
    constraints.minimumInspectorWidth = px(240);
    constraints.maximumInspectorWidth = px(480);
    if (navigationCollapsed_) constraints.desiredNavigationWidth = constraints.defaultNavigationWidth =
        constraints.minimumNavigationWidth = constraints.maximumNavigationWidth = 0;
    if (inspectorCollapsed_) constraints.desiredInspectorWidth = constraints.defaultInspectorWidth =
        constraints.minimumInspectorWidth = constraints.maximumInspectorWidth = 0;
    const int sides = 2 * margin + 2 * gap + constraints.minimumNavigationWidth + constraints.minimumInspectorWidth;
    constraints.minimumCenterWidth = std::clamp(w - sides, 0, px(650));
    constraints.inspectorThreshold = browsing ? w + 1 : 0;
    leftSplitter_.setCollapsed(navigationCollapsed_); rightSplitter_.setCollapsed(inspectorCollapsed_);
    const auto panes = dsl::resolveHorizontalPaneLayout(constraints);
    const int navW = panes.navigationWidth, centerX = panes.centerX, centerW = panes.centerWidth;

    solveJobs_.show(solverActive_ && !navigationCollapsed_);
    for (HWND control : {search_, refresh_, navigation_.handle()}) ShowWindow(control, archive ? SW_SHOW : SW_HIDE);
    if (solverActive_) solveJobs_.layout(margin, top, navW, bottom - top);
    const int storageH = storage_.height(navW);
    for (const auto& [control, place] : storage_.rows(margin, bottom - storageH, navW)) {
        if (archive) MoveWindow(control, place.left, place.top, place.right - place.left, place.bottom - place.top, TRUE);
        ShowWindow(control, archive ? SW_SHOW : SW_HIDE);
    }
    if (!solverActive_) {
        const int refreshW = px(32), treeY = top + ui.toolbarHeight + px(6);
        MoveWindow(search_, margin, top, navW - refreshW - px(6), ui.toolbarHeight, TRUE);
        MoveWindow(refresh_, margin + navW - refreshW, top, refreshW, ui.toolbarHeight, TRUE);
        MoveWindow(navigation_.handle(), margin, treeY, navW, std::max(1, bottom - storageH - px(4) - treeY), TRUE);
    }
    leftSplitter_.move(panes.leftSplitterCenter - splitterWidth / 2, top, splitterWidth, bottom - top);

    // The middle: the workspace above, the activity below it.
    const int activityH = activityHeight(solverActive_ && !browsing, centerW), activityY = bottom - activityH;
    const int editorH = std::max(px(80), activityY - px(10) - top);
    if (solverActive_) {
        // The systems' tabs stand at the left of a frame that holds the editor of the open one.
        const int side = px(dsl::kSideTabWidth), inset = px(8);
        updateSystemTabs();
        layoutSystemTabs(centerX, top, side, editorH);
        solverFrame_ = RECT{centerX + side - 1, top, centerX + centerW, top + editorH};
        const int x = solverFrame_.left + inset, y = top + inset, wide = centerX + centerW - inset - x, tall = editorH - 2 * inset;
        solver_.layoutEditor(x, y, wide, tall);
        solveContext_.layout(x, y, wide, tall);
    } else if (postCreated_) post_.layout(centerX, top, centerW, editorH);
    layoutActivity(centerX, activityY, centerW, activityH);

    rightSplitter_.show(panes.inspectorVisible);
    const bool review = panes.inspectorVisible && !inspectorCollapsed_;
    for (HWND control : {reviewRailTitle_, inspector_.handle(), output_}) ShowWindow(control, review ? SW_SHOW : SW_HIDE);
    if (panes.inspectorVisible) rightSplitter_.move(panes.rightSplitterCenter - splitterWidth / 2, top, splitterWidth, bottom - top);
    if (review) {
        const int x = panes.inspectorX, wide = panes.inspectorWidth, titleH = px(24), space = px(8);
        const int y = top + titleH + space, inspectorH = (bottom - y) * 36 / 100, outputY = y + inspectorH + space;
        MoveWindow(reviewRailTitle_, x, top, wide, titleH, TRUE);
        MoveWindow(inspector_.handle(), x, y, wide, inspectorH, TRUE);
        MoveWindow(output_, x, outputY, wide, std::max(1, bottom - outputY), TRUE);
    }
    InvalidateRect(window_, nullptr, FALSE);
}

void Workbench::addTip(HWND control, const wchar_t* text) {
    TTTOOLINFOW info{};
    info.cbSize = TTTOOLINFOW_V1_SIZE;
    info.uFlags = TTF_IDISHWND | TTF_SUBCLASS;
    info.hwnd = window_;
    info.uId = reinterpret_cast<UINT_PTR>(control);
    info.lpszText = const_cast<wchar_t*>(text);
    SendMessageW(headerTooltip_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&info));
}

// A disabled button gets no mouse: the window does, so the name also belongs to the button's place in the window.
void Workbench::addActionTip(int id, const wchar_t* text) {
    addTip(GetDlgItem(window_, id), text);
    TTTOOLINFOW info{};
    info.cbSize = TTTOOLINFOW_V1_SIZE;
    info.uFlags = TTF_SUBCLASS;
    info.hwnd = window_;
    info.uId = static_cast<UINT_PTR>(id);
    info.lpszText = const_cast<wchar_t*>(text);
    SendMessageW(headerTooltip_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&info));
    actionTips_.push_back(id);
}

void Workbench::moveActionTips() {
    for (const int id : actionTips_) {
        TTTOOLINFOW info{};
        info.cbSize = TTTOOLINFOW_V1_SIZE;
        info.hwnd = window_;
        info.uId = static_cast<UINT_PTR>(id);
        const HWND button = GetDlgItem(window_, id);
        if (GetWindowLongPtrW(button, GWL_STYLE) & WS_VISIBLE) {
            GetWindowRect(button, &info.rect);
            MapWindowPoints(nullptr, window_, reinterpret_cast<POINT*>(&info.rect), 2);
        }
        SendMessageW(headerTooltip_, TTM_NEWTOOLRECTW, 0, reinterpret_cast<LPARAM>(&info));
    }
}

void Workbench::paint(HDC dc) {
    RECT area{}; GetClientRect(window_,&area);
    HBRUSH brush=CreateSolidBrush(dsl::theme::background);
    FillRect(dc,&area,brush); DeleteObject(brush); SetBkMode(dc,TRANSPARENT);
    if(page_==AppPage::solver){drawSolverEditorFrame(dc,solverFrame_);solver_.paintEditorFrame(dc);}
    HPEN line=CreatePen(PS_SOLID,1,dsl::theme::border); auto old=SelectObject(dc,line);
    const int header=dsl::theme::metrics(window_).headerHeight;
    MoveToEx(dc,0,header-1,nullptr); LineTo(dc,area.right,header-1);
    SelectObject(dc,old); DeleteObject(line);
}

// Preferences: the width of the data tree's column and of the review pane, and whether each is shelved, across sessions.
void Workbench::loadLayoutPreferences() {
    try {
        const auto path = arguments_.preferences / L"solver-layout.json";
        if (!arguments_.preferences.empty() && !arguments_.backgroundCheck) dsl::usePlotSettingsFile(arguments_.preferences.parent_path() / L"plot-settings.json");   // shared with the Viewer
        dsl::useArchiveViewFile(arguments_.preferences.empty() || arguments_.backgroundCheck ? std::filesystem::path{}
            : arguments_.preferences.parent_path() / L"archive-view.json");   // and this one
        if (arguments_.preferences.empty() || arguments_.backgroundCheck || !std::filesystem::exists(path)) return;
        const auto document = dsl::json::load(path.wstring());
        navigationWidth_ = std::clamp(static_cast<int>(document.at("tree_width").number(dynsyslab::core::settings::number("views", "panes.workbench_tree"))), 48, 1200);
        inspectorWidth_ = std::clamp(static_cast<int>(document.at("review_width").number(dynsyslab::core::settings::number("views", "panes.workbench_review"))), 48, 1200);
        navigationCollapsed_ = document.at("tree_collapsed").boolean(false);
        inspectorCollapsed_ = !document.at("review_open").boolean(false);
        paneWidthsInitialized_ = true;
    } catch (const std::exception&) {}
}

void Workbench::saveLayoutPreferences() const {
    if (arguments_.preferences.empty() || arguments_.backgroundCheck) return;
    try {
        std::filesystem::create_directories(arguments_.preferences);
        const auto path = arguments_.preferences / L"solver-layout.json";
        auto temporary = path; temporary += L".tmp";
        {
            std::ofstream out(temporary, std::ios::binary | std::ios::trunc);
            out << dsl::json::dump(dsl::json::Value(dsl::json::Value::Object{{"schema", "dynsyslab.solver-layout/v1"},
                {"tree_width", static_cast<double>(navigationWidth_)}, {"review_width", static_cast<double>(inspectorWidth_)},
                {"tree_collapsed", navigationCollapsed_}, {"review_open", !inspectorCollapsed_ && !reviewOpened_}}));
        }
        std::filesystem::rename(temporary, path);
    } catch (const std::exception&) {}
}

}  // namespace dsl::compute
