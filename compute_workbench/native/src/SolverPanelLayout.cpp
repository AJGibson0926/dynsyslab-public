#include "dynsyslab_compute/SolverPanel.hpp"
#include "EstimatorPage.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "SolverPageChrome.hpp"
#include "dynsyslab_compute/ScientificParameterGrid.hpp"
#include "dynsyslab_viewer/PointBoard.hpp"
#include "SystemLibraryPanel.hpp"
#include "ClusterToolStrip.hpp"
#include "SystemTray.hpp"
#include "TargetEditor.hpp"

#include <algorithm>
#include <utility>

namespace dsl::compute {
namespace {

void visible(HWND window, bool show) {
    // A hidden root makes IsWindowVisible false even for locally visible
    // controls. Honor the requested page state before the root is shown too.
    if (((GetWindowLongPtrW(window,GWL_STYLE)&WS_VISIBLE)!=0) != show)
        ShowWindow(window, show ? SW_SHOW : SW_HIDE);
}

}  // namespace

bool SolverPanel::hasControl() const {
    return controller_ && selectedText(controller_) != "none";
}

bool SolverPanel::tabButtonActive(int id) const {
    return (id == kSolverSystemPageId && page_ == EditorPage::system)
        || (id == kSolverSpectrumPageId && page_ == EditorPage::spectrum)
        || (id == kSolverControlPageId && page_ == EditorPage::control)
        || (id == kSolverControllerTabId && controlTab_ == ControlTab::controller)
        || (id == kSolverTargetTabId && controlTab_ == ControlTab::target)
        || (id == kSolverStabilityTabId && controlTab_ == ControlTab::stability)
        || (id == kSolverInputMapTabId && controlTab_ == ControlTab::inputMap)
        || (id == kSolverEstimatorPageId && page_ == EditorPage::estimator) || estimator_->tabActive(id);
}

bool SolverPanel::tabButton(int id) {
    return id == kSolverSystemPageId || id == kSolverSpectrumPageId || id == kSolverControlPageId
        || id == kSolverControllerTabId || id == kSolverTargetTabId || id == kSolverStabilityTabId
        || id == kSolverInputMapTabId || id == kSolverEstimatorPageId || EstimatorPage::tabButton(id);
}

void SolverPanel::showPage(EditorPage page) {
    if (page == EditorPage::spectrum && !spectrumKnown()) page = EditorPage::system;
    page_ = page;
    if (page == EditorPage::control && !hasControl()) {   // "Control+": add one
        SendMessageW(controller_, CB_SETCURSEL, 1, 0);
        changeControllerKind();
        return;
    }
    if (page == EditorPage::estimator && !estimator_->active()) {   // "Estimator+": add one
        estimator_->setSystem(systemConfiguration());
        estimator_->add();
    }
    updatePanelPageVisibility();
    if (layoutWidth_ > 0)
        layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
    RECT upper{layoutX_, layoutY_, layoutX_ + layoutWidth_,
        layoutY_ + layoutHeight_};
    RedrawWindow(parent_, &upper, nullptr,
        RDW_INVALIDATE | RDW_ALLCHILDREN);
}

void SolverPanel::openTabsAgain(const std::pair<EditorPage, ControlTab>& tabs) {
    if (!systemChosen_ || libraryOpen_ || (tabs.first == EditorPage::control && !hasControl())
        || (tabs.first == EditorPage::estimator && !estimator_->active())) return;
    controlTab_ = tabs.second;
    showPage(tabs.first);
}

void SolverPanel::updatePanelPageVisibility() {
    for (HWND item : controls_) visible(item, false);
    estimator_->show(false);
    if (!targetShown()) target_->show(false);
    const bool drawable = editorVisible_ && !libraryOpen_ && page_ == EditorPage::system && clusterDrawable();
    clusterTools_->show(drawable);
    if (!drawable) dsl::cancelClusterDrawing(phaseSlices_);
    execution_.show(editorVisible_ && !libraryOpen_ && page_ == EditorPage::system, true);
    visible(systemLibrary_, editorVisible_ && libraryOpen_);
    EnableWindow(plan_, systemChosen_ && !libraryOpen_);
    EnableWindow(run_, systemChosen_ && !libraryOpen_);
    if (!editorVisible_) return;
    if (libraryOpen_) return;
    if (page_ == EditorPage::spectrum && !spectrumKnown()) page_ = EditorPage::system;
    const wchar_t* control = hasControl() ? L"Control" : L"Control+";
    if (windowText(controlPage_) != control) SetWindowTextW(controlPage_, control);
    const wchar_t* estimator = estimator_->active() ? L"Estimator" : L"Estimator+";
    if (windowText(estimatorPage_) != estimator) SetWindowTextW(estimatorPage_, estimator);
    if (page_ == EditorPage::estimator && !estimator_->active()) page_ = EditorPage::system;
    visible(systemPage_, true); visible(spectrumPage_, spectrumKnown()); visible(controlPage_, true); visible(estimatorPage_, true);
    estimator_->setController(hasControl() ? selectedText(controller_) : std::string("none"));
    if (page_ == EditorPage::estimator) {
        estimator_->setSystem(systemConfiguration());
        estimator_->show(true);
        return;
    }
    if (page_ == EditorPage::spectrum) {
        updateSpectrum();
        visible(spectrumPanel_.handle(), true);
        return;
    }
    if (page_ == EditorPage::control) {
        visible(controllerSeparator_, true);
        updateControllerControls();
        return;
    }
    visible(addCluster_, clusterDrawable());
    visible(traySplitter_.handle(), true); visible(tray_->handle(), trayOpen());
    for (HWND item : {systemSeparator_, labels_[1], preset_, parameterSummary_,
         phaseHeading_, phaseSlices_, icMode_, icButton_}) visible(item, true);
    for (HWND item : {dimensional_, dimensionless_}) visible(item, bothCoordinates_);
    const bool pde = systemIndex() < registry_->systems.size()
        && registry_->systems[systemIndex()].family == "pde";
    for (HWND item : {pdePartition_, pdePartitionShapeLabel_, pdePartitionShape_,
         pdeGhostWidthLabel_, pdeGhostWidth_, pdeLocalWorkersLabel_,
         pdeLocalWorkers_}) visible(item, pde);
}

void SolverPanel::showEditor(bool visible) {
    editorVisible_ = visible;
    updatePanelPageVisibility();
    if (layoutWidth_ > 0) {
        RECT upper{layoutX_, layoutY_, layoutX_ + layoutWidth_,
            layoutY_ + layoutHeight_};
        RedrawWindow(parent_, &upper, nullptr,
            RDW_INVALIDATE | RDW_ALLCHILDREN);
    }
}

void SolverPanel::layoutEditor(int x, int y, int width, int height) {
    layoutX_ = x; layoutY_ = y; layoutWidth_ = width; layoutHeight_ = height;
    if (libraryOpen_) {
        editorBounds_ = RECT{x, y, x + width, y + height};
        MoveWindow(systemLibrary_, x, y, width, height, TRUE);
        return;
    }
    const int gap = scalePixels(parent_, 8);
    const int inner = scalePixels(parent_, 10);
    const int labelH = scalePixels(parent_, 15);
    const int headerH = scalePixels(parent_, 19);
    const int rowH = scalePixels(parent_, 27);
    const int tabH = scalePixels(parent_, 29);
    const int tabW = scalePixels(parent_, 104);
    auto inlineField = [&](int label, HWND window, int px, int py, int pw,
                           int captionW) {
        MoveWindow(labels_[static_cast<std::size_t>(label)], px,
            py + (rowH - labelH) / 2, captionW, labelH, TRUE);
        moveFieldControl(window, px + captionW, py, pw - captionW, rowH);
    };

    int tabX = x;
    const auto placeTab = [&](HWND tab, int tabWidth) {
        MoveWindow(tab, tabX, y, tabWidth, tabH, TRUE);
        tabX += tabWidth + scalePixels(parent_, 3);
    };
    placeTab(systemPage_, tabW);
    if (spectrumKnown()) placeTab(spectrumPage_, scalePixels(parent_, 158));
    placeTab(controlPage_, tabW);
    placeTab(estimatorPage_, tabW);
    const int frameY = y + tabH - 1;
    editorBounds_ = RECT{x, frameY, x + width, y + height};
    const int bodyX = x + inner;
    const int bodyY = frameY + inner;
    const int bodyW = std::max(1, width - 2 * inner);
    int bodyH = std::max(1, y + height - inner - bodyY);

    if (page_ == EditorPage::spectrum) {
        MoveWindow(spectrumPanel_.handle(), bodyX, bodyY, bodyW, bodyH, TRUE);
        return;
    }
    if (page_ == EditorPage::control) {
        layoutControllerArea(bodyX, bodyY, bodyW, bodyH);
        return;
    }
    if (page_ == EditorPage::estimator) {
        estimator_->layout(bodyX, bodyY, bodyW, bodyH);
        return;
    }

    // At the bottom, the numerical method of this system.
    const int solverH = std::min(execution_.height(bodyW), bodyH / 3);
    execution_.layout(bodyX, bodyY + bodyH - solverH, bodyW, solverH);
    bodyH = std::max(1, bodyH - solverH - gap);

    // Top row: the parameter preset at the right, and the cluster tools before it.
    const auto px = [&](int size) { return scalePixels(parent_, size); };
    const int presetW = std::min(px(330), std::max(px(120), bodyW * 2 / 5));
    inlineField(1, preset_, bodyX + bodyW - presetW, bodyY, presetW, px(44));

    const bool pde = systemIndex() < registry_->systems.size()
        && registry_->systems[systemIndex()].family == "pde";
    const int timeGap = px(7);
    int timeRow = bodyY + bodyH - px(2) - ((bothCoordinates_ ? 1 : 0) + (pde ? 1 : 0)) * (rowH + timeGap);

    // The initial conditions in square plots, as many side by side as there is room for; the parameters below them.
    // Above them the shapes and laws a cluster is drawn with, and beside these their names and settings.
    const bool tools = clusterDrawable();
    const int phaseTop = bodyY + rowH + px(2);
    const int toolsW = tools ? clusterTools_->iconWidth() + gap : 0;
    if (tools) clusterTools_->layout(bodyX, bodyY, bodyW - presetW - gap, rowH, px(2));
    const int columnH = std::max(px(80), timeRow - gap - phaseTop);
    const int gridH = std::clamp(scientificParameterGridContentHeight(parameterSummary_, bodyW), std::min(px(60), columnH / 2), columnH * 52 / 100);
    const int boardH = std::max(px(60), columnH - rowH - px(4) - gap - gridH);
    // The tray takes what one plot leaves; beside several it has its share of the width, and they scroll in the rest.
    const int splitterW = px(8), minimumTray = px(240);
    const int one = dsl::pointBoardWidth(phaseSlices_, boardH, std::max(px(60), bodyW - splitterW - (trayOpen() ? minimumTray : 0)));
    const int share = trayShare_ > 0 ? int(trayShare_ * bodyW) : severalPlanes() ? bodyW * 45 / 100 : bodyW - one - splitterW;
    const int trayW = trayOpen() ? std::clamp(share, std::min(minimumTray, bodyW / 2), std::max(bodyW / 2, bodyW - px(260))) : 0;
    const int boardW = dsl::pointBoardWidth(phaseSlices_, boardH, bodyW - trayW - splitterW);
    traySplitter_.setCollapsed(!trayOpen());
    traySplitter_.move(trayW ? bodyX + bodyW - trayW - splitterW : bodyX + bodyW - splitterW, phaseTop + rowH + px(4), splitterW, boardH);
    if (trayW) MoveWindow(tray_->handle(), bodyX + bodyW - trayW, phaseTop + rowH + px(4), trayW, boardH, TRUE);
    const int buttonW = px(84), modeW = px(90);
    const int headingW = std::min(bodyW, std::max(boardW, toolsW + px(250) + modeW + buttonW + 2 * gap));
    MoveWindow(phaseHeading_, bodyX + toolsW, phaseTop + (rowH - headerH) / 2,
        std::max(1, headingW - toolsW - buttonW - modeW - 2 * gap), headerH, TRUE);
    moveFieldControl(icMode_, bodyX + headingW - buttonW - gap - modeW, phaseTop, modeW, rowH);
    MoveWindow(icButton_, bodyX + headingW - buttonW, phaseTop, buttonW, rowH, TRUE);
    MoveWindow(phaseSlices_, bodyX, phaseTop + rowH + px(4), boardW, boardH, TRUE);
    MoveWindow(parameterSummary_, bodyX, phaseTop + columnH - gridH, bodyW, gridH, TRUE);
    if (pde) {
        const int toggleW = bodyW * 24 / 100;
        MoveWindow(pdePartition_, bodyX, timeRow, toggleW, rowH, TRUE);
        const int remainingX = bodyX + toggleW + gap;
        const int remainingW = bodyW - toggleW - gap;
        const int third = (remainingW - 2 * gap) / 3;
        auto pdeField = [&](HWND label, HWND field, int px, int pw,
                            int captionW) {
            MoveWindow(label, px, timeRow + (rowH - labelH) / 2,
                captionW, labelH, TRUE);
            moveFieldControl(field, px + captionW, timeRow,
                pw - captionW, rowH);
        };
        pdeField(pdePartitionShapeLabel_, pdePartitionShape_, remainingX,
            third, scalePixels(parent_, 78));
        pdeField(pdeGhostWidthLabel_, pdeGhostWidth_, remainingX + third + gap,
            third, scalePixels(parent_, 62));
        pdeField(pdeLocalWorkersLabel_, pdeLocalWorkers_,
            remainingX + 2 * (third + gap), remainingW - 2 * (third + gap),
            scalePixels(parent_, 48));
        timeRow += rowH + timeGap;
    }
    const int coordinateW = std::min(px(124), bodyW / 2);
    MoveWindow(dimensional_, bodyX, timeRow, coordinateW - px(6), rowH, TRUE);
    MoveWindow(dimensionless_, bodyX + coordinateW, timeRow, coordinateW, rowH, TRUE);
    MoveWindow(systemSeparator_, bodyX, bodyY + bodyH, bodyW, 1, TRUE);
}

bool SolverPanel::severalPlanes() const {
    return registry_ && systemIndex() < registry_->systems.size() && registry_->systems[systemIndex()].stateDimension > 2;
}

void SolverPanel::toggleTray() {
    auto& open = trayOpen_[severalPlanes()];
    open = !open;
    updatePanelPageVisibility();
    if (layoutWidth_ > 0) layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
    nextPreview_ = 0;
    updateTray();
}

void SolverPanel::moveTray(int x) {
    const int right = editorBounds_.right - scalePixels(parent_, 10), width = editorBounds_.right - editorBounds_.left - scalePixels(parent_, 20);
    if (width <= 0) return;
    trayShare_ = std::clamp(double(right - x) / width, 0.05, 0.9);
    if (trayShare_ < 0.1) { trayShare_ = 0; if (trayOpen()) toggleTray(); return; }
    if (!trayOpen()) { toggleTray(); return; }
    layoutEditor(layoutX_, layoutY_, layoutWidth_, layoutHeight_);
}

// Compares the job with the one previewed, a few times a second at most and seldom for a job that is long to write.
void SolverPanel::updateTray() {
    const auto started = GetTickCount64();
    if (!editorVisible_ || libraryOpen_ || page_ != EditorPage::system || !systemChosen_ || !trayOpen() || started < nextPreview_
        || clusterTools_->drawing() || systemIndex() >= registry_->systems.size()) return;
    const auto& system = registry_->systems[systemIndex()];
    std::string job;
    std::wstring why;
    if (tray_->tab() == SystemTray::Tab::preview) {
        if (system.family != "ode" && system.family != "dde") why = L"A preview is made of systems of ordinary and delay equations.";
        else try { job = previewJob(jobJson("Preview")); } catch (const std::exception& error) { why = dsl::wide(error.what()); }
    }
    try { tray_->show(systemConfiguration(), job, why); } catch (const std::exception&) {}   // parameters being typed: the next look asks again
    nextPreview_ = GetTickCount64() + std::max<ULONGLONG>(350, 20 * (GetTickCount64() - started));
}

void SolverPanel::paintEditorFrame(HDC dc) const {
    if (editorVisible_ && !libraryOpen_) drawSolverEditorFrame(dc, editorBounds_);
}

void SolverPanel::focusSystem() {
    if (libraryOpen_) { focusSystemLibrary(systemLibrary_); return; }
    showPage(EditorPage::system);
    SetFocus(preset_);
}

}  // namespace dsl::compute
