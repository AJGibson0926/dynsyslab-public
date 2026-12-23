#include "SpectrumView.hpp"
#include "dynsyslab_viewer/Workbench.hpp"
#include "dynsyslab_viewer/OrnamentalComboBox.hpp"
#include "ResolventPayload.hpp"
#include "AxisRangeDialog.hpp"
#include "PanelPickerDialog.hpp"
#include "SweepPlot.hpp"
#include "SweepColourRefresh.hpp"
#include "SectionPlot.hpp"
#include "PointMovieButtons.hpp"
#include "Sweep3D.hpp"
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/Help.hpp"
#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/RuntimePaths.hpp"
#include "dynsyslab_viewer/StartupDiagnostics.hpp"
#include "dynsyslab_resource.h"
#include <commctrl.h>
#include <gdiplus.h>
#include <shellapi.h>
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string_view>
namespace dsl {

namespace {
constexpr wchar_t kClassName[] = L"DynSysLabViewerWorkbench";
constexpr int kNavigationId = 100;
constexpr int kSearchId = 101;
constexpr int kRefreshId = 102;
constexpr int kPreviousId = 103;
constexpr int kNextId = 104;
constexpr int kHelpId = 105;
constexpr int kCopyId = 106;
constexpr int kSaveId = 107;
constexpr int kComputeId = 108;
constexpr int kPageSelectId = 109;
constexpr int kAxesId = 110;
constexpr int kCompareId = 111;
constexpr int kLeftSplitterId = 112;
constexpr int kMinimumTreeWidth = 48;   // an icon strip; narrower shelves the tree (pull-tab)
constexpr int kAddPanelId = 113;
constexpr int kMainTabId = 114;
constexpr int kObservablesTabId = 115;
constexpr int kPhaseContextId = 116;
constexpr int kExtractKromId = 121, kBuildControllerId = 122;
constexpr int kSortDateId = 117;
constexpr int kSortTrajectoriesId = 118;
constexpr int kSortSizeId = 119;
constexpr int kViewSelectId = 200;
constexpr int kWorkerSelectId = 201, kAddWorkerId = 202, kWorkerDefaultsId = 203;
constexpr int kPreviousSheetAxisId = 204, kNextSheetAxisId = 205;
constexpr int kSweepEtaId = 206;
constexpr int kPointTrajectoryCloseId = 207, kPointTrajectorySaveId = 208, kPointTrajectoryPlayId = 209;
constexpr int kPointViewResetId = 210, kPointMovieFramesId = 211;
constexpr UINT_PTR kTaskTimer = 301;
constexpr UINT_PTR kArchiveWatchTimer = 303;  // 302 is the background-check timeout
constexpr UINT_PTR kSweepWatchTimer = 304;
int chooseDropdown(HWND owner, HWND anchor, const std::vector<std::wstring>& labels, int selected) {
    if (labels.size() < 2) return -1;
    const HMENU menu = CreatePopupMenu();
    if (!menu) return -1;
    for (std::size_t i = 0; i < labels.size(); ++i) {
        std::wstring label;
        for (wchar_t c : labels[i]) {
            label += c;
            if (c == L'&') label += c;
        }
        AppendMenuW(menu, MF_STRING | (static_cast<int>(i) == selected ? MF_CHECKED : 0),
                    i + 1, label.c_str());
    }
    RECT bounds{};
    GetWindowRect(anchor, &bounds);
    TPMPARAMS placement{sizeof(placement), bounds};
    const int result = TrackPopupMenuEx(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_TOPALIGN,
        bounds.left, bounds.bottom + theme::scalePixels(anchor, 2), owner, &placement);
    DestroyMenu(menu);
    return result - 1;
}

void dropdownText(HWND control, std::wstring label, bool hasOptions) {
    if (hasOptions) label += L"  ▾";
    wchar_t current[384]{};
    GetWindowTextW(control, current, static_cast<int>(std::size(current)));
    if (label != current) SetWindowTextW(control, label.c_str());
}

HWND button(HWND parent, int id, const wchar_t* label, HFONT font) {
    HWND result = CreateWindowExW(0, L"BUTTON", label, WS_CHILD | WS_VISIBLE |
        WS_TABSTOP | BS_OWNERDRAW, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
    theme::styleControl(result, font);
    return result;
}
std::wstring buttonText(HWND window) {
    const int count = GetWindowTextLengthW(window);
    std::wstring result(static_cast<std::size_t>(count + 1), L'\0');
    GetWindowTextW(window, result.data(), count + 1);
    result.resize(static_cast<std::size_t>(count));
    return result;
}
void addTooltip(HWND tooltip, HWND control, const wchar_t* text) {
    TTTOOLINFOW info{};
    info.cbSize = TTTOOLINFOW_V1_SIZE;
    info.uFlags = TTF_SUBCLASS;
    info.hwnd = control;
    info.uId = 1;
    GetClientRect(control, &info.rect);
    info.lpszText = const_cast<wchar_t*>(text);
    SendMessageW(tooltip, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&info));
}

}  // namespace

Workbench::Workbench(WorkbenchArguments arguments)
    : arguments_(std::move(arguments)), backend_(arguments_.backend) { loadLayoutPreferences(); }

bool Workbench::registerClass(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)};
    type.style = CS_HREDRAW | CS_VREDRAW;
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.hIcon = LoadIconW(instance, MAKEINTRESOURCEW(IDI_DYNSYSLAB_APP));
    type.hIconSm = static_cast<HICON>(LoadImageW(instance,
        MAKEINTRESOURCEW(IDI_DYNSYSLAB_APP), IMAGE_ICON,
        GetSystemMetrics(SM_CXSMICON), GetSystemMetrics(SM_CYSMICON), LR_DEFAULTCOLOR));
    type.hbrBackground = CreateSolidBrush(theme::background);
    type.lpszClassName = kClassName;
    return (RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS) &&
           PlotCanvas::registerClass(instance) && InspectorPane::registerClass(instance);
}

int Workbench::run(HINSTANCE instance, int /*showCommand*/) {
    window_ = CreateWindowExW(WS_EX_COMPOSITED, kClassName, L"DynSysLab Viewer", WS_OVERLAPPEDWINDOW |
        WS_CLIPCHILDREN, CW_USEDEFAULT, CW_USEDEFAULT, 1480, 920, nullptr, nullptr,
        instance, this);
    if (!window_) throw std::runtime_error("Unable to create Viewer workbench window");
    theme::configureTitleBar(window_);
    DragAcceptFiles(window_, TRUE);
    if (!arguments_.backgroundCheck) {
        ShowWindow(window_, SW_SHOWMAXIMIZED);
        UpdateWindow(window_);
    } else {
        RECT workspace{};
        if (SystemParametersInfoW(SPI_GETWORKAREA,0,&workspace,0))
            SetWindowPos(window_,nullptr,workspace.left,workspace.top,
                workspace.right-workspace.left,workspace.bottom-workspace.top,SWP_NOACTIVATE|SWP_NOZORDER);
        layout();
        SetTimer(window_,302,30000,nullptr);
    }
    MSG event{};
    while (GetMessageW(&event, nullptr, 0, 0) > 0) {
        redirectWheel(event);
        TranslateMessage(&event); DispatchMessageW(&event);
    }
    return static_cast<int>(event.wParam);
}

void Workbench::redirectWheel(MSG& event) const {
    if (event.message != WM_MOUSEWHEEL) return;
    const auto hovered = WindowFromPoint(event.pt);
    if (hovered && (hovered == plots_.handle() || (pointTrajectoryPlot_ && hovered == pointTrajectoryPlot_->handle())))
        event.hwnd = hovered;
}

HWND Workbench::createPane(HWND parent, int controlId, std::function<void(const std::filesystem::path&)> postprocess) {
    embedded_ = true;
    postprocess_ = std::move(postprocess);
    CreateWindowExW(0, kClassName, L"DynSysLab Viewer", WS_CHILD | WS_CLIPCHILDREN, 0, 0, 1280, 800, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(controlId)), GetModuleHandleW(nullptr), this);
    if (!window_) return nullptr;
    DragAcceptFiles(window_, TRUE);
    actions_ = CreateWindowExW(WS_EX_CONTROLPARENT, L"STATIC", L"", WS_CHILD | WS_CLIPCHILDREN, 0, 0, 0, 0, parent, nullptr,
        GetModuleHandleW(nullptr), nullptr);
    if (!actions_ || !SetWindowSubclass(actions_, actionStrip, 1, reinterpret_cast<DWORD_PTR>(window_))) return nullptr;
    for (HWND action : {help_, save_, copy_, axes_, addPanel_, compare_, compute_, phaseContext_, extractKrom_, buildController_})
        SetParent(action, actions_);
    return window_;
}

bool Workbench::createChildren() {
    setSweepColoursInBackground(true);
    search_ = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"", WS_CHILD | WS_VISIBLE |
        WS_TABSTOP |
        ES_AUTOHSCROLL, 0, 0, 0, 0, window_,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSearchId)),
        GetModuleHandleW(nullptr), nullptr);
    SendMessageW(search_, EM_SETCUEBANNER, TRUE,
        reinterpret_cast<LPARAM>(L"Search archive tree…"));
    theme::styleControl(search_, fonts_.body);
    refresh_ = button(window_, kRefreshId, L"Refresh archive", fonts_.heading);
    sortDate_ = button(window_, kSortDateId, L"Sort by date", fonts_.heading);
    sortTrajectories_ = button(window_, kSortTrajectoriesId,
        L"Sort by trajectory count", fonts_.heading);
    sortSize_ = button(window_, kSortSizeId, L"Sort by total size", fonts_.heading);
    sortTooltip_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr,
        WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, CW_USEDEFAULT, CW_USEDEFAULT,
        CW_USEDEFAULT, CW_USEDEFAULT, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
    addTooltip(sortTooltip_, sortDate_, L"Sort leaves by date (newest first)");
    addTooltip(sortTooltip_, sortTrajectories_,
        L"Sort leaves by number of trajectories (highest first)");
    addTooltip(sortTooltip_, sortSize_,
        L"Sort leaves by total data size (largest first)");
    addTooltip(sortTooltip_, refresh_, L"Refresh the archive index");
    pointTrajectoryClose_ = button(window_, kPointTrajectoryCloseId, L"Close trajectory", fonts_.heading);
    pointTrajectorySave_ = button(window_, kPointTrajectorySaveId, L"Save animation", fonts_.body);
    pointTrajectoryPlay_ = button(window_, kPointTrajectoryPlayId, L"Pause", fonts_.body);
    pointViewReset_ = button(window_, kPointViewResetId, L"Reset view", fonts_.body);
    pointMovieFramesButton_ = button(window_, kPointMovieFramesId, L"Frames", fonts_.body);
    addTooltip(sortTooltip_, pointViewReset_, L"Reset view \u00b7 Restore the views of the torus and of the Poincar\u00e9 section");
    addTooltip(sortTooltip_, pointMovieFramesButton_, L"Number of frames of the animation. Frames already computed are kept.");
    addTooltip(sortTooltip_, pointTrajectoryClose_, L"Close trajectory and restore the full plot");
    addTooltip(sortTooltip_, pointTrajectorySave_, L"Save the animation");
    addTooltip(sortTooltip_, pointTrajectoryPlay_, L"Pause or continue the animation");
    previous_ = button(window_, kPreviousId, L"‹", fonts_.heading);
    next_ = button(window_, kNextId, L"›", fonts_.heading);
    viewSelect_ = button(window_, kViewSelectId, L"", fonts_.caption);
    workerSelect_ = button(window_, kWorkerSelectId, L"All workers  ▾", fonts_.caption);
    addWorker_ = button(window_, kAddWorkerId, L"Add worker", fonts_.body);
    EnableWindow(addWorker_, FALSE);
    workerDefaults_ = button(window_, kWorkerDefaultsId, L"Default workers", fonts_.body);
    sweepEta_ = CreateWindowExW(0, L"STATIC", L"", WS_CHILD | SS_OWNERDRAW, 0, 0, 0, 0,
        window_, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSweepEtaId)), GetModuleHandleW(nullptr), nullptr);
    pageSelect_ = button(window_, kPageSelectId, L"", fonts_.caption);
    previousSheetAxis_ = button(window_, kPreviousSheetAxisId, L"‹", fonts_.heading);
    nextSheetAxis_ = button(window_, kNextSheetAxisId, L"›", fonts_.heading);
    sheetAxisLabel_ = CreateWindowExW(0, L"STATIC", L"", WS_CHILD | SS_CENTER | SS_CENTERIMAGE,
        0, 0, 0, 0, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
    theme::styleControl(sheetAxisLabel_, fonts_.caption);
    copy_ = button(window_, kCopyId, L"Copy plot", fonts_.body);
    save_ = button(window_, kSaveId, L"Save PNG/PDF", fonts_.body);
    axes_ = button(window_, kAxesId, L"Axes", fonts_.body);
    addPanel_ = button(window_, kAddPanelId, L"+ Panel", fonts_.body);
    compare_ = button(window_, kCompareId, L"Compare", fonts_.body);
    compute_ = button(window_, kComputeId, L"Post-process", fonts_.body);
    help_ = button(window_, kHelpId, L"Help / About", fonts_.body);
    phaseContext_ = button(window_, kPhaseContextId, L"Phase context", fonts_.body);
    extractKrom_ = button(window_, kExtractKromId, L"Extract KROM", fonts_.body);
    buildController_ = button(window_, kBuildControllerId, L"Build controller", fonts_.body);
    mainTab_ = button(window_, kMainTabId, L"Main", fonts_.heading);
    observablesTab_ = button(window_, kObservablesTabId, L"+ observables", fonts_.heading);
    selectionContext_ = CreateWindowExW(0, L"STATIC", L"Select training data",
        WS_CHILD | WS_VISIBLE | SS_LEFT | SS_CENTERIMAGE | SS_ENDELLIPSIS,
        0, 0, 0, 0, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
    theme::styleControl(selectionContext_, fonts_.heading);
    if (!sortDate_ || !sortTrajectories_ || !sortSize_ || !sortTooltip_ ||
        !selectionContext_ ||
        !navigation_.create(window_, kNavigationId, fonts_) ||
        !inspector_.create(window_, fonts_) || !plots_.create(window_, plotFonts_) ||
        !plotDragToolbar_.create(window_, plots_, fonts_) || !status_.create(window_, fonts_.caption) ||
        !leftSplitter_.create(window_, kLeftSplitterId) || !storage_.create(window_, fonts_, arguments_.backend.archiveRoot)) return false;
    archiveView_ = archiveViewGeneration();
    navigation_.setCatalog(&catalog_);
    if (arguments_.backgroundCheck) installBackgroundPaintCheck();
    plots_.setSweepStart(arguments_.sweepMode);
    plots_.setMessage(L"Loading archive catalogue",
        L"Reading the Archiver-maintained index…");
    updateExportButtons();
    updatePageSelector();
    SetTimer(window_, kTaskTimer, 80, nullptr);
    if (!arguments_.backgroundCheck) SetTimer(window_, kArchiveWatchTimer, 5000, nullptr);
    if (!arguments_.backgroundCheck)
        SetTimer(window_, kSweepWatchTimer, static_cast<UINT>(arguments_.sweepPollSeconds * 1000.0), nullptr);
    if (startWithDocument()) return true;
    taskActive_ = true;
    task_ = std::async(std::launch::async, [this]() {
        AsyncResult result; result.kind = AsyncResult::Kind::Catalog;
        result.startup = true;
        try { result.catalog = std::make_unique<Catalog>(backend_.loadCatalog()); }
        catch (const std::exception& error) { result.error = wide(error.what()); }
        return result;
    });
    return true;
}

void Workbench::setTreeSort(CatalogTreeSort sort) {
    treeSort_ = sort;
    navigation_.setSort(sort);
    if (selected_ >= 0) navigation_.selectIndex(selected_);
    InvalidateRect(sortDate_, nullptr, FALSE);
    InvalidateRect(sortTrajectories_, nullptr, FALSE);
    InvalidateRect(sortSize_, nullptr, FALSE);
}

void Workbench::initialSelection() {
    int index = -1;
    if (!arguments_.initialSource.empty()) {
        index = catalogItemAt(catalog_, arguments_.initialSource, [this](const CatalogItem& item) { return backend_.resolveSource(item); });
    }
    if (index < 0)
        index = preferredInitialCatalogItem(catalog_, treeSort_);
    if (index < 0 && !catalog_.items.empty()) index = 0;
    if (index >= 0) {
        // TreeView selection sends TVN_SELCHANGED synchronously. The explicit load below
        // is also needed when the item is already selected, so suppress that notification.
        updatingCatalog_ = true;
        navigation_.selectIndex(index);
        updatingCatalog_ = false;
        selectItem(index);
    }
    navigation_.resetHorizontalScroll();
}

void Workbench::paint(HDC target) {
    RECT area{}; GetClientRect(window_, &area);
    const auto ui = theme::metrics(window_);
    HBRUSH background = CreateSolidBrush(theme::background);
    FillRect(target, &area, background);
    DeleteObject(background);
    SetBkMode(target, TRANSPARENT);
    SelectObject(target, fonts_.title);
    SetTextColor(target, theme::text);
    if (!embedded_) TextOutW(target, theme::scalePixels(window_, 16),
        theme::scalePixels(window_, 10), L"DynSysLab Viewer", 16);
    if (embedded_) return;   // the owner has a line below its tabs
    HPEN line = CreatePen(PS_SOLID, 1, theme::border);
    HGDIOBJ previous = SelectObject(target, line);
    MoveToEx(target, 0, ui.headerHeight - 1, nullptr);
    LineTo(target, area.right, ui.headerHeight - 1);
    SelectObject(target, previous); DeleteObject(line);
}

void Workbench::drawButton(const DRAWITEMSTRUCT& item) {
    if (item.CtlID == kSweepEtaId) {
        auto* sweep = plots_.shownSweepPlot();
        const auto fill = CreateSolidBrush(theme::background);
        FillRect(item.hDC, &item.rcItem, fill);
        DeleteObject(fill);
        if (sweep) {
            Gdiplus::Graphics g(item.hDC);
            const auto& r = item.rcItem;
            sweepboard::drawEtaLegend(g, {float(r.left), float(r.top), float(r.right-r.left),
                float(r.bottom-r.top)}, sweep->pageEta(), sweep->systemEta(),
                GetDpiForWindow(window_) / 96.0f, theme::color(theme::text));
        }
        return;
    }
    if (item.CtlID == kMainTabId || item.CtlID == kObservablesTabId) {
        drawFolderTab(item, (item.CtlID == kObservablesTabId) == observablesActive_, fonts_.body);
        return;
    }
    if (item.CtlID == kViewSelectId || item.CtlID == kWorkerSelectId || item.CtlID == kPageSelectId) {
        const auto page = CreateSolidBrush(theme::background);
        FillRect(item.hDC, &item.rcItem, page);
        DeleteObject(page);
        auto words = buttonText(item.hwndItem);
        constexpr std::wstring_view suffix = L"  ▾";
        const bool options = words.size() >= suffix.size() && words.compare(words.size() - suffix.size(), suffix.size(), suffix) == 0;
        if (options) words.resize(words.size() - suffix.size());
        drawInlineChoice(item.hDC, item.rcItem, words, fonts_.body, {(item.itemState & ODS_DISABLED) == 0,
            (item.itemState & ODS_SELECTED) != 0, (item.itemState & ODS_FOCUS) != 0, options}, GetDpiForWindow(window_));
        return;
    }
    const bool checked = (item.CtlID == kSortDateId && treeSort_ == CatalogTreeSort::date) ||
        (item.CtlID == kSortTrajectoriesId &&
         treeSort_ == CatalogTreeSort::trajectoryCount) ||
        (item.CtlID == kSortSizeId && treeSort_ == CatalogTreeSort::totalBytes);
    const bool pressed = (item.itemState & ODS_SELECTED) != 0;
    const bool enabled = (item.itemState & ODS_DISABLED) == 0;
    const COLORREF fill = !enabled ? theme::controlBackground
        : pressed ? theme::accent : checked ? theme::selection : theme::panelRaised;
    HBRUSH brush = CreateSolidBrush(fill); FillRect(item.hDC, &item.rcItem, brush); DeleteObject(brush);
    HBRUSH outline = CreateSolidBrush(checked ? theme::accent : theme::border);
    FrameRect(item.hDC, &item.rcItem, outline);
    DeleteObject(outline);
    SetBkMode(item.hDC, TRANSPARENT);
    SetTextColor(item.hDC, !enabled ? theme::disabled
        : pressed ? theme::panelRaised : checked ? theme::accentStrong : theme::text);
    SelectObject(item.hDC, fonts_.caption);
    std::wstring label = buttonText(item.hwndItem);
    if (item.CtlID == kPointTrajectoryPlayId || item.CtlID == kPointTrajectorySaveId || item.CtlID == kPointViewResetId) {
        drawMovieIcon(item.hDC, item.rcItem, item.CtlID == kPointTrajectorySaveId ? MovieIcon::save : item.CtlID == kPointViewResetId ? MovieIcon::reset
            : pointMoviePaused_ ? MovieIcon::play : MovieIcon::pause, GetTextColor(item.hDC));
        label.clear();
    } else if (item.CtlID == kPointTrajectoryCloseId) label = L"\u00d7";
    else if (item.CtlID == kRefreshId) label = L"\u21BB";
    else if (item.CtlID == kSortDateId) label = L"\u25F7";
    else if (item.CtlID == kSortTrajectoriesId) label = L"\u223F";
    else if (item.CtlID == kSortSizeId) label = L"\u25A4";
    RECT caption = item.rcItem;
    DrawTextW(item.hDC, label.c_str(), -1, &caption,
              DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
    if (item.itemState & ODS_FOCUS) {
        RECT focusBounds = item.rcItem;
        InflateRect(&focusBounds, -theme::scalePixels(window_, 3),
            -theme::scalePixels(window_, 3));
        HPEN focusPen = CreatePen(PS_SOLID, theme::scalePixels(window_, 2), theme::focus);
        HGDIOBJ oldPen = SelectObject(item.hDC, focusPen);
        HGDIOBJ oldBrush = SelectObject(item.hDC, GetStockObject(NULL_BRUSH));
        Rectangle(item.hDC, focusBounds.left, focusBounds.top,
            focusBounds.right, focusBounds.bottom);
        SelectObject(item.hDC, oldBrush); SelectObject(item.hDC, oldPen);
        DeleteObject(focusPen);
    }
}

void Workbench::updateExportButtons() {
    plotDragToolbar_.updateCoordinates();
    // Complex displays and animations add toolbar rows or controls: relayout when they change.
    static int toolbarRows = 0;
    if (plotDragToolbar_.rowCount() != toolbarRows) { toolbarRows = plotDragToolbar_.rowCount(); layout(); }
    updateWorkspaceTabs();
    const BOOL enabled = plots_.hasPayload() ? TRUE : FALSE;
    const bool movie = activeView_ == "system_graphics" && plots_.payloadIdentity()
        && plots_.payloadIdentity()->animation.has_value();
    const auto saveLabel = movie ? L"Save GIF" : L"Save PNG/PDF";
    wchar_t currentSaveLabel[32]{};
    GetWindowTextW(save_, currentSaveLabel, static_cast<int>(std::size(currentSaveLabel)));
    if (std::wstring_view(currentSaveLabel) != saveLabel) SetWindowTextW(save_, saveLabel);
    const bool resolvent = !observablesActive_ && selected_ >= 0 && isResolventView(activeView_);
    if (axisButtonShowsResolventSettings_ != resolvent) {
        axisButtonShowsResolventSettings_ = resolvent;
        SetWindowTextW(axes_, resolvent ? L"Settings" : L"Axes");
    }
    SetWindowTextW(phaseContext_,phaseCancellation_ ? L"Cancel context" : L"Phase context");
    EnableWindow(phaseContext_,phaseCancellation_ || (!taskActive_ && !observablesActive_ && !plots_.isKrom() && !mainSources_.empty() && plots_.phaseSpaceDomain().has_value()));
    EnableWindow(copy_, enabled); EnableWindow(save_, enabled);
    EnableWindow(axes_, enabled && (!resolvent || !taskActive_));
    EnableWindow(addPanel_, selected_ >= 0 && !taskActive_ && !observablesActive_ && !plots_.isKrom() ? TRUE : FALSE);
    bool comparable = false;
    if (enabled && selected_ >= 0 && !activeView_.empty())
        for (std::size_t index = 0; index < catalog_.items.size(); ++index)
            if (static_cast<int>(index) != selected_ && std::find(
                catalog_.items[index].views.begin(), catalog_.items[index].views.end(),
                activeView_) != catalog_.items[index].views.end()) { comparable = true; break; }
    EnableWindow(compare_, comparable && !taskActive_ && !observablesActive_ && !plots_.isKrom() ? TRUE : FALSE);
}

CatalogItem Workbench::activeItem() const {
    auto item = catalog_.items[static_cast<std::size_t>(selected_)];
    if (item.kind == "sweep" && !sweepSheetSource_.empty()) {
        item.source = sweepSheetSource_.u8string();
        item.id = sweepSheetSource_.parent_path().filename().u8string();
    }
    return item;
}

bool Workbench::showSweepSheetControls() {
    const auto* plot = plots_.shownSweepPlot();
    return plot && !plot->volumeShown() && sweepSheets_ && !sweepSheets_->axes.empty()
        && plots_.pageCount() == 1;
}

void Workbench::updateWorkerSelector() {
    const auto label = boardWorker_ == "all" ? L"All workers" : boardWorker_ == "local" ? L"Local" : wide(boardWorker_);
    dropdownText(workerSelect_, label, sweepWorkers_.size() > 1);
}

void Workbench::updatePageSelector() {
    if (sweepEta_) InvalidateRect(sweepEta_, nullptr, FALSE);
    std::vector<std::wstring> choices;
    int page = plots_.page();
    bool previous = plots_.hasPayload() && plots_.pageCount() > 1;
    bool next = previous;
    if (showSweepSheetControls()) {
        const auto& axes = sweepSheets_->axes;
        auto axis = std::find_if(axes.begin(), axes.end(), [&](const auto& entry) {
            return entry.parameter.path == sweepSheetAxis_;
        });
        if (axis == axes.end()) {
            axis = axes.begin();
            sweepSheetAxis_ = axis->parameter.path;
        }
        const auto caption = axis->parameter.path == "system.driver.frequency_hz"
            ? std::wstring(L"Drive frequency ω") : wide(axis->parameter.label);
        wchar_t oldCaption[256]{};
        GetWindowTextW(sheetAxisLabel_, oldCaption, static_cast<int>(std::size(oldCaption)));
        if (caption != oldCaption) SetWindowTextW(sheetAxisLabel_, caption.c_str());
        EnableWindow(previousSheetAxis_, axes.size() > 1);
        EnableWindow(nextSheetAxis_, axes.size() > 1);
        page = -1;
        for (const auto& sheet : axis->choices) {
            if (std::abs(sheet.value - axis->current) <= 1e-12 * std::max(1.0, std::abs(axis->current)))
                page = static_cast<int>(choices.size());
            std::wostringstream name;
            name << std::setprecision(10) << sheet.value * axis->parameter.displayScale;
            choices.push_back(name.str());
        }
        previous = next = page >= 0 && choices.size() > 1;
    } else {
        for (int index = 0; index < plots_.pageCount(); ++index) choices.push_back(plots_.pageLabel(index));
    }
    pageChoices_ = std::move(choices);
    pageChoice_ = page;
    const auto hasPage = page >= 0 && page < static_cast<int>(pageChoices_.size());
    dropdownText(pageSelect_, hasPage ? pageChoices_[page] : L"", pageChoices_.size() > 1);
    EnableWindow(pageSelect_, pageChoices_.size() > 1);
    EnableWindow(previous_, previous);
    EnableWindow(next_, next);
}

void Workbench::changeSheetAxis(int step) {
    if (!showSweepSheetControls()) return;
    const auto& axes = sweepSheets_->axes;
    const auto current = std::find_if(axes.begin(), axes.end(), [&](const auto& axis) {
        return axis.parameter.path == sweepSheetAxis_;
    });
    const auto count = static_cast<int>(axes.size());
    const auto index = static_cast<int>(std::distance(axes.begin(), current));
    sweepSheetAxis_ = axes[(index + step + count) % count].parameter.path;
    updatePageSelector();
}

void Workbench::changeSheet(int index) {
    if (!showSweepSheetControls()) return;
    for (const auto& axis : sweepSheets_->axes) {
        if (axis.parameter.path != sweepSheetAxis_ || index < 0 || index >= static_cast<int>(axis.choices.size())) continue;
        const auto& sheet = axis.choices[index];
        const auto& queued = wantedSheetSource_.empty() ? loadingSheetSource_ : wantedSheetSource_;
        if (!queued.empty() && sheet.source == queued) return;
        if (queued.empty() &&
            std::abs(sheet.value - axis.current) <= 1e-12 * std::max(1.0, std::abs(axis.current))) return;
        wantedSheetSource_ = sheet.source;
        requestSheetPage();
        return;
    }
}

void Workbench::stepPage(int step) {
    if (showSweepSheetControls()) {
        const int count = static_cast<int>(pageChoices_.size());
        if (count > 1 && pageChoice_ >= 0) {
            int current = pageChoice_;
            const auto& queued = wantedSheetSource_.empty() ? loadingSheetSource_ : wantedSheetSource_;
            if (!queued.empty()) for (const auto& axis : sweepSheets_->axes) {
                if (axis.parameter.path != sweepSheetAxis_) continue;
                for (std::size_t i = 0; i < axis.choices.size(); ++i)
                    if (axis.choices[i].source == queued) current = static_cast<int>(i);
            }
            changeSheet((current + step + count) % count);
        }
    } else if (step < 0) plots_.previousPage();
    else plots_.nextPage();
    updatePageSelector();
}

void Workbench::selectItem(int index, bool loadDefault) {
    if (index < 0 || static_cast<std::size_t>(index) >= catalog_.items.size()) return;
    if (index != selected_) {
        if (pointTrajectoryPlot_) closePointTrajectoryPane();
        if (auto* plot = plots_.shownSweepPlot()) plot->retainPreferencesForNextSheet(false);
        resetWorkspace();
        sweepSheetSource_.clear();
        wantedSheetSource_.clear();
        loadingSheetSource_.clear();
        sweepSheetAxis_.clear();
        sweepSheets_.reset();
    }
    selected_ = index;
    const CatalogItem& item = catalog_.items[static_cast<std::size_t>(index)];
    const std::wstring context = item.system.empty()
        ? wide(item.label) : wide(item.system) + L"  /  " + wide(item.label);
    SetWindowTextW(selectionContext_, context.c_str());
    inspector_.setItem(&catalog_, &item);
    updateViewSelector();
    InvalidateRect(window_, nullptr, FALSE);
    if (loadDefault && !availableViews_.empty()) requestView(availableViews_.front());
    else if (loadDefault) {
        activeView_.clear();
        plots_.setMessage(L"No native scientific view is available",
            L"Viewer does not hand archive objects to Windows file associations.");
        updateExportButtons();
        updatePageSelector();
    }
}

void Workbench::updateViewSelector() {
    availableViews_.clear();
    viewChoices_.clear();
    viewChoice_ = -1;
    if (selected_ >= 0) {
        const CatalogItem& item = catalog_.items[static_cast<std::size_t>(selected_)];
        viewChoice_ = 0;
        for (const auto& view : item.views) {
            if (view == activeView_) viewChoice_ = static_cast<int>(availableViews_.size());
            availableViews_.push_back(view);
            const auto found = catalog_.viewLabels.find(view);
            const std::string label = item.kind == "krom" && (view == "koopman_spectrum" || view == "krom_dashboard")
                ? "KROM workspace" : found == catalog_.viewLabels.end() ? view : found->second;
            viewChoices_.push_back(wide(label));
        }
    }
    dropdownText(viewSelect_, viewChoices_.empty() ? L"" : viewChoices_[viewChoice_], viewChoices_.size() > 1);
    EnableWindow(viewSelect_, !viewChoices_.empty());

}

LRESULT Workbench::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    if (messageValue == WM_CREATE) return createChildren() ? 0 : -1;
    if (gesture::altAlone(messageValue, wparam, lparam)) return 0;
    if (messageValue == WM_SIZE) { layout(); return 0; }
    if (messageValue == WM_PAINT) {
        PAINTSTRUCT state{}; HDC target = BeginPaint(window_, &state);
        paint(target); EndPaint(window_, &state); return 0;
    }
    if (messageValue == WM_PRINTCLIENT) { paint(reinterpret_cast<HDC>(wparam)); return 0; }
    if (messageValue == WM_ERASEBKGND) return 1;
    if (messageValue == WM_DRAWITEM) { drawButton(*reinterpret_cast<DRAWITEMSTRUCT*>(lparam)); return TRUE; }
    if (messageValue == kVerticalSplitterMovedMessage && static_cast<int>(wparam) == kLeftSplitterId) {
        // The column follows the cursor; dragged nearly shut it shelves, dragged out it opens there.
        const int width = navigationWidthFromSplitter(static_cast<int>(lparam), theme::metrics(window_).margin,
                                                      HorizontalPaneConstraints{}.gap);
        treeCollapsed_ = width < theme::scalePixels(window_, 24);
        if (!treeCollapsed_) navigationWidth_ = std::max(width, theme::scalePixels(window_, kMinimumTreeWidth));
        layout();
        return 0;
    }
    if (messageValue == kVerticalSplitterToggleMessage && static_cast<int>(wparam) == kLeftSplitterId) {
        treeCollapsed_ = !treeCollapsed_;
        layout();
        saveLayoutPreferences();
        return 0;
    }
    if (messageValue == kVerticalSplitterDragMessage && static_cast<int>(wparam) == kLeftSplitterId) {
        // While dragging, the plot stretches its last frame instead of redrawing every sample.
        splitterDragging_ = lparam != 0;
        plots_.setLiveResize(splitterDragging_);
        if (!splitterDragging_) saveLayoutPreferences();
        return 0;
    }
    if (messageValue == WM_DROPFILES) {
        const auto drop = reinterpret_cast<HDROP>(wparam);
        std::vector<wchar_t> path(DragQueryFileW(drop, 0, nullptr, 0) + 1u);
        DragQueryFileW(drop, 0, path.data(), static_cast<UINT>(path.size()));
        DragFinish(drop);
        openDocument(path.data());
        return 0;
    }
    if (messageValue == WM_TIMER && wparam == kTaskTimer) { pollTask(); return 0; }
    if (messageValue == WM_TIMER && wparam == kPointMovieTimer) { pollPointTrajectory(); return 0; }
    if (messageValue == WM_TIMER && wparam == kArchiveWatchTimer) { watchArchive(); return 0; }
    if (messageValue == WM_TIMER && wparam == kSweepWatchTimer) { watchSweep(); return 0; }
    if (messageValue == WM_TIMER && wparam == 302 && arguments_.backgroundCheck) {
        finishBackgroundCheck(2,L"Desktop startup timed out"); return 0;
    }
    if (messageValue == WM_NOTIFY && reinterpret_cast<NMHDR*>(lparam)->idFrom == kNavigationId &&
        reinterpret_cast<NMHDR*>(lparam)->code == TVN_SELCHANGEDW) {
        if (updatingCatalog_) return 0;
        const int index = navigation_.selectedIndex(); if (index >= 0) selectItem(index); return 0;
    }
    if (messageValue == kSweepBoardLayoutMessage) { layout(); updatePageSelector(); return 0; }
    if (messageValue == kSweepRangeSelectedMessage) {
        if (wparam) {
            if (const auto* plot = plots_.shownSweepPlot()) status_.event(plot->statusContext());
        } else selectSweepRange();
        return 0;
    }
    if (messageValue == kSweepPointSelectedMessage) { selectSweepPoint(); return 0; }
    if (messageValue == kPointSolvedMessage) { pollPointTrajectory(); return 0; }
    if (messageValue == kSweepPointClosedMessage) { if (pointTrajectoryPlot_) closePointTrajectoryPane(); return 0; }
    if (messageValue == kSweepLyapunovMessage) { submitLyapunovBackfill(); return 0; }
    if (messageValue == kSweepConsolidateMessage) { consolidateSweeps(); return 0; }
    if (messageValue == kSweepFindCurvesMessage) { findSweepCurves(); return 0; }
    if (messageValue == kPlotPageChangedMessage) {
        updatePageSelector(); return 0;
    }
    if (messageValue == kPlotSettingsChangedMessage) {
        const auto state = plots_.captureState();
        if (selected_ < 0 || !state.payload) return 0;
        const auto item = catalog_.items[static_cast<std::size_t>(selected_)];
        if (plots_.isKrom() && item.kind == "krom") {
            const auto options = workspaceOptions(*state.payload);
            requestUpdate([this,item,options] { return buildKromWorkspace(backend_.resolveSource(item),options); });
        } else if (plots_.splitWorkspace()) {
            const auto options = workspaceOptions(*state.payload);
            requestUpdate([this,item,options] { return buildSpectrumPayload(backend_.resolveSource(item),options); });
        } else if (state.payload->fourier) {
            const auto view = state.payload->view; const auto settings = *state.payload->fourier;
            requestUpdate([this,item,view,settings] { return backend_.loadPayload(item,view,{},settings); });
        }
        return 0;
    }
    if (messageValue == kPlotCompositionChangedMessage) {
        updateExportButtons(); updatePageSelector(); return 0;
    }
    if (messageValue == WM_COMMAND) {
        const int id = LOWORD(wparam);
        if (storage_.command(id, HIWORD(wparam))) return 0;
        if (id == kSearchId && HIWORD(wparam) == EN_CHANGE) {
            const int count = GetWindowTextLengthW(search_);
            std::wstring value(static_cast<std::size_t>(count + 1), L'\0');
            GetWindowTextW(search_, value.data(), count + 1);
            value.resize(static_cast<std::size_t>(count));
            navigation_.setFilter(value); return 0;
        }
        if (id == kMainTabId) { activateWorkspace(false); return 0; }
        if (id == kSortDateId) { setTreeSort(CatalogTreeSort::date); return 0; }
        if (id == kSortTrajectoriesId) {
            setTreeSort(CatalogTreeSort::trajectoryCount); return 0;
        }
        if (id == kSortSizeId) { setTreeSort(CatalogTreeSort::totalBytes); return 0; }
        if (id == kObservablesTabId) { activateWorkspace(true); return 0; }
        if (id == kPhaseContextId) { requestPhaseContext(); return 0; }
        if (id == kExtractKromId) { extractKrom(); return 0; }
        if (id == kBuildControllerId) { buildController(); return 0; }
        if (id == kRefreshId) { refreshCatalog(); return 0; }
        if (id == kPreviousId) { stepPage(-1); return 0; }
        if (id == kNextId) { stepPage(1); return 0; }
        if (id == kPreviousSheetAxisId) { changeSheetAxis(-1); return 0; }
        if (id == kNextSheetAxisId) { changeSheetAxis(1); return 0; }
        if (id == kPageSelectId && HIWORD(wparam) == BN_CLICKED) {
            // A native popup processes timer messages, so archive publication
            // can update the list of sheets while it is open.
            const int selection = selected_;
            const bool sheets = showSweepSheetControls();
            const auto axisPath = sweepSheetAxis_;
            const auto snapshot = sweepSheets_;
            const auto labels = pageChoices_;
            const int page = chooseDropdown(window_, pageSelect_, labels, pageChoice_);
            if (page < 0 || selection != selected_ || sheets != showSweepSheetControls()) return 0;
            if (!sheets) {
                if (labels == pageChoices_) plots_.setPage(page);
            } else if (axisPath == sweepSheetAxis_) {
                const auto oldAxis = std::find_if(snapshot->axes.begin(), snapshot->axes.end(), [&](const auto& axis) {
                    return axis.parameter.path == axisPath;
                });
                const auto newAxis = std::find_if(sweepSheets_->axes.begin(), sweepSheets_->axes.end(), [&](const auto& axis) {
                    return axis.parameter.path == axisPath;
                });
                if (oldAxis == snapshot->axes.end() || newAxis == sweepSheets_->axes.end()
                    || page >= static_cast<int>(oldAxis->choices.size())) return 0;
                const double value = oldAxis->choices[page].value;
                const auto match = std::find_if(newAxis->choices.begin(), newAxis->choices.end(), [&](const auto& choice) {
                    return std::abs(choice.value - value) <= 1e-12 * std::max(1.0, std::abs(value));
                });
                if (match != newAxis->choices.end()) changeSheet(static_cast<int>(match - newAxis->choices.begin()));
            }
            return 0;
        }
        if (id == kViewSelectId && HIWORD(wparam) == BN_CLICKED && selected_ >= 0) {
            const int selection = selected_;
            const auto views = availableViews_;
            const auto labels = viewChoices_;
            const int view = chooseDropdown(window_, viewSelect_, labels, viewChoice_);
            if (view >= 0 && view < static_cast<int>(views.size()) && selected_ == selection
                && std::find(availableViews_.begin(), availableViews_.end(), views[view]) != availableViews_.end())
                requestView(views[view]);
            return 0;
        }
        if (id == kWorkerSelectId && HIWORD(wparam) == BN_CLICKED) {
            const auto available = sweepWorkers_;
            std::vector<std::wstring> workers;
            int current = -1;
            for (const auto& worker : available) {
                if (worker == boardWorker_) current = static_cast<int>(workers.size());
                workers.push_back(worker == "all" ? L"All workers" : worker == "local" ? L"Local" : wide(worker));
            }
            const int index = chooseDropdown(window_, workerSelect_, workers, current);
            if (index >= 0 && index < static_cast<int>(available.size()) &&
                std::find(sweepWorkers_.begin(), sweepWorkers_.end(), available[index]) != sweepWorkers_.end()) {
                boardWorker_ = available[index];
                updateWorkerSelector();
                if (auto* sweep = plots_.shownSweepPlot()) sweep->setBoardWorker(boardWorker_);
                plotDragToolbar_.updateCoordinates();
                InvalidateRect(plots_.handle(), nullptr, FALSE);
            }
            return 0;
        }
        if (id == kWorkerDefaultsId) { chooseSweepWorkers(); return 0; }
        if (id == kPointTrajectoryCloseId && HIWORD(wparam) == BN_CLICKED) { closePointTrajectoryPane(); return 0; }
        if (id == kPointTrajectorySaveId && HIWORD(wparam) == BN_CLICKED) { savePointTrajectory(); return 0; }
        if (id == kPointTrajectoryPlayId && HIWORD(wparam) == BN_CLICKED) { togglePointMovie(); return 0; }
        if (id == kPointViewResetId && HIWORD(wparam) == BN_CLICKED) { resetPointViews(); return 0; }
        if (id == kPointMovieFramesId && HIWORD(wparam) == BN_CLICKED) { choosePointMovieFrames(); return 0; }
        if (id == kCopyId) { copyPlots(); return 0; }
        if (id == kSaveId) { savePlots(); return 0; }
        if (id == kAxesId) {
            if (axisButtonShowsResolventSettings_) showResolventSettings();
            else (void)showAxisRangeDialog(window_, plots_, fonts_);
            return 0;
        }
        if (id == kAddPanelId) { startAddPanel(); return 0; }
        if (id == kCompareId) { startComparison(); return 0; }
        if (id == kComputeId) { openPostprocessor(); return 0; }
        if (id == kHelpId) {
            showHelpAbout(window_, L"DynSysLab Viewer", arguments_.backend.projectRoot,
                arguments_.backend.archiveRoot); return 0;
        }
    }
    if (messageValue == kInspectorRelationMessage && selected_ >= 0) {
        const auto& relations = catalog_.items[static_cast<std::size_t>(selected_)].relations;
        const std::size_t relation = static_cast<std::size_t>(wparam);
        if (relation < relations.size()) {
            const int index = catalog_.indexOf(relations[relation].target);
            if (index >= 0) { navigation_.selectIndex(index); selectItem(index); }
        }
        return 0;
    }
    if (messageValue == WM_CTLCOLORSTATIC) {
        HDC dc = reinterpret_cast<HDC>(wparam); SetBkColor(dc, theme::background);
        SetTextColor(dc, theme::muted);
        // A solid brush: with none the label never erased its old text (names drawn over each other)
        // nor its background (a black bar where the parent clips children).
        SetDCBrushColor(dc, theme::background); return reinterpret_cast<LRESULT>(GetStockObject(DC_BRUSH));
    }
    if (messageValue == WM_CTLCOLOREDIT) {
        static HBRUSH editBackground = CreateSolidBrush(theme::panelRaised);
        HDC dc = reinterpret_cast<HDC>(wparam); SetBkColor(dc, theme::panelRaised);
        SetTextColor(dc, theme::text); return reinterpret_cast<LRESULT>(editBackground);
    }
    if (messageValue == WM_DESTROY) { if(phaseCancellation_) phaseCancellation_->store(true); KillTimer(window_, kTaskTimer); if (!embedded_) PostQuitMessage(0); return 0; }
    return DefWindowProcW(window_, messageValue, wparam, lparam);
}

LRESULT CALLBACK Workbench::procedure(HWND window, UINT messageValue,
                                      WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<Workbench*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (messageValue == WM_NCCREATE) {
        self = static_cast<Workbench*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    return self ? self->message(messageValue, wparam, lparam) :
                  DefWindowProcW(window, messageValue, wparam, lparam);
}

}  // namespace dsl
