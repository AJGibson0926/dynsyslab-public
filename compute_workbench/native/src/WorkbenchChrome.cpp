#include "dynsyslab_compute/Workbench.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "SolverPageChrome.hpp"
#include "ActionIcons.hpp"
#include "ClusterToolStrip.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"

namespace dsl::compute {
namespace {

constexpr int kRefreshId = 5003;
constexpr int kHelpId = 5007;
constexpr int kCancelTaskId = 5014;

}  // namespace

void Workbench::drawButton(const DRAWITEMSTRUCT& item) {
    const int id = static_cast<int>(item.CtlID);
    if (id == kSolverTabId || id == kPostTabId || id == kViewerId || id == kAssistantId) {
        drawSolverFolderTab(item, appTabActive(id), fonts_.body);
        return;
    }
    if (id == kAddSystemId || (id >= kSystemTabFirstId && id < kSystemTabFirstId + static_cast<int>(kSystemTabLimit))) {
        dsl::drawFolderTab(item, systemTabActive(id), fonts_.body, id != kAddSystemId);
        return;
    }
    if (id == kAddBatchId || (id >= kBatchTabFirstId && id < kBatchTabFirstId + static_cast<int>(kBatchTabLimit))) {
        drawSolverFolderTab(item, solveJobs_.batchTabActive(id), fonts_.body);
        return;
    }
    if (SolverPanel::tabButton(id)) {
        drawSolverFolderTab(item,
            solver_.tabButtonActive(static_cast<int>(item.CtlID)), fonts_.body);
        return;
    }
    if (solver_.clusterTools().draw(item)) return;
    const bool pressed = (item.itemState & ODS_SELECTED) != 0;
    const bool enabled = (item.itemState & ODS_DISABLED) == 0;
    const bool primary = item.CtlID == kSolverRunId || item.CtlID == kPostRunId;
    const COLORREF fill = !enabled ? dsl::theme::controlBackground
        : pressed ? dsl::theme::accent
        : primary ? dsl::theme::blue
        : dsl::theme::panelRaised;
    HBRUSH brush = CreateSolidBrush(fill);
    FillRect(item.hDC, &item.rcItem, brush);
    DeleteObject(brush);
    HBRUSH border = CreateSolidBrush(
        primary ? dsl::theme::blue : dsl::theme::border);
    FrameRect(item.hDC, &item.rcItem, border);
    DeleteObject(border);
    SetBkMode(item.hDC, TRANSPARENT);
    SetTextColor(item.hDC, !enabled ? dsl::theme::disabled
        : (pressed || primary) ? dsl::theme::panelRaised
        : dsl::theme::text);
    SelectObject(item.hDC, fonts_.body);
    const bool plan = id == kSolverPlanId || id == kPostPlanId, stop = id == kCancelTaskId;
    if (plan || primary || stop)
        drawActionIcon(item.hDC, item.rcItem, plan ? ActionIcon::check : primary ? ActionIcon::run : ActionIcon::stop,
            !enabled ? dsl::theme::disabled : stop ? RGB(0, 0, 0) : pressed || primary ? dsl::theme::panelRaised : dsl::theme::text);
    std::wstring label = plan || primary || stop ? std::wstring{} : windowText(item.hwndItem);
    if (item.CtlID == kRefreshId) label = L"\u21BB";
    else if (item.CtlID == kHelpId) label = L"?";
    RECT area = item.rcItem;
    DrawTextW(item.hDC, label.c_str(), -1, &area,
        DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
    if (item.itemState & ODS_FOCUS) {
        RECT focusBounds = item.rcItem;
        InflateRect(&focusBounds, -scalePixels(window_, 3),
            -scalePixels(window_, 3));
        HPEN focusPen = CreatePen(PS_SOLID, scalePixels(window_, 2),
            dsl::theme::focus);
        HGDIOBJ oldPen = SelectObject(item.hDC, focusPen);
        HGDIOBJ oldBrush = SelectObject(item.hDC, GetStockObject(NULL_BRUSH));
        Rectangle(item.hDC, focusBounds.left, focusBounds.top,
            focusBounds.right, focusBounds.bottom);
        SelectObject(item.hDC, oldBrush);
        SelectObject(item.hDC, oldPen);
        DeleteObject(focusPen);
    }
}

}  // namespace dsl::compute
