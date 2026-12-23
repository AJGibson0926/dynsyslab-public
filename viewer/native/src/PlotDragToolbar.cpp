#include "dynsyslab_viewer/PlotDragToolbar.hpp"

#include "SweepBoard.hpp"
#include "SweepPlot.hpp"
#include "PhaseContext.hpp"
#include <dynsyslab/core/JobStore.hpp>

#include <commctrl.h>
#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <chrono>
#include <thread>
#include <string>
#include <vector>

namespace dsl {
namespace {
constexpr wchar_t kClassName[] = L"DynSysLabPlotDragToolbar";
constexpr int kDimensionalId = 3;
constexpr int kDimensionlessId = 4;
constexpr int kFirstFrameId = 20, kBackFrameId = 21, kPlayId = 22, kForwardFrameId = 23, kStopId = 24;
constexpr int kFourierId = 30;
constexpr UINT_PTR kFrameTimer = 1;
constexpr UINT_PTR kBoardActionTimer = 2;
constexpr UINT_PTR kPriorityDragTimer = 3;

enum JobMenu : UINT { pauseSweep = 1, resumeSweep, prioritizeSweep, deprioritizeSweep,
                      retryBroken, recoverRemote, chunkDetails, assignPriority };

BoardActionResult applySweepAction(const std::string& database, const std::string& sweepId, UINT action, int targetPriority) {
    try {
        namespace fs = std::filesystem;
        using dynsyslab::core::JobStatus;
        if (!fs::is_regular_file(fs::u8path(database))) return L"The sweep queue is unavailable.";
        dynsyslab::core::JobStore store(fs::u8path(database));
        const auto array = "array-" + sweepId;
        const auto ids = store.arrayJobIds(array);
        if (ids.empty()) return L"No scheduler jobs were found for this sweep.";
        std::size_t changed = 0;
        std::optional<int> priority;
        const auto prioritize = [&](int value) {
            changed = store.setPriority(ids, value);
            priority = value;
        };
        const auto pendingPriority = [&]() -> std::optional<int> {
            for (const auto& item : store.arrayCounts()) if (item.arrayId == array) return item.pendingPriority;
            return {};
        };
        if ((action == prioritizeSweep || action == deprioritizeSweep || action == assignPriority) && !pendingPriority())
            return L"This sweep has no waiting chunks, so there is nothing to reorder. Resume it first.";
        switch (action) {
        case pauseSweep: changed = store.pauseJobs(ids); break;
        case resumeSweep: {
            // Also submits the chunks an interrupted submission left out, which no job stands for yet.
            const auto root = fs::u8path(database).parent_path().parent_path();
            const auto reply = callCampaignControl(sweepId, "resume", root);
            changed = static_cast<std::size_t>(reply.at("changed").number(0.0));
            break;
        }
        case prioritizeSweep:
        case deprioritizeSweep: {
            using sweepboard::PriorityLevel;
            const auto level = sweepboard::priorityLevel(pendingPriority().value_or(0));
            const int next = std::clamp(static_cast<int>(level) + (action == prioritizeSweep ? -1 : 1),
                static_cast<int>(PriorityLevel::high), static_cast<int>(PriorityLevel::low));
            if (next != static_cast<int>(level)) prioritize(sweepboard::queuePriority(static_cast<PriorityLevel>(next)));
            break;
        }
        case assignPriority: prioritize(targetPriority); break;
        case retryBroken: changed = store.retryJobs(ids, "manual retry from Viewer"); break;
        case recoverRemote: changed = store.recoverRemoteLeases(120.0, 3, array); break;
        case chunkDetails: {
            std::wstring details;
            std::size_t shown = 0, affected = 0;
            for (const auto& id : ids) {
                const auto job = store.findSummary(id);
                if (!job || job->status == JobStatus::completed) continue;
                const bool issue = job->status == JobStatus::failed || job->status == JobStatus::quarantined
                    || job->status == JobStatus::running || (job->status == JobStatus::queued && job->attempts);
                if (!issue) continue;
                ++affected;
                if (shown >= 12) continue;
                ++shown;
                details += L"Chunk " + std::to_wstring(job->arrayIndex + 1) + L" · "
                    + sweepboard::utf16(dynsyslab::core::jobStatusName(job->status)) + L" · attempt "
                    + std::to_wstring(job->attempts);
                if (!job->host.empty()) details += L" · " + sweepboard::utf16(job->host);
                if (!job->message.empty()) details += L"\n" + sweepboard::utf16(job->message.substr(0, 700));
                details += L"\n\n";
            }
            if (affected > shown) details += std::to_wstring(affected - shown) + L" additional chunks.";
            return details.empty() ? L"The scheduler reports no active or failed attempts for this sweep." : details;
        }
        }
        if (changed) return {std::wstring(), priority};
        return L"No chunks were eligible for that action.";
    } catch (const std::exception& error) {
        return sweepboard::utf16(error.what());
    }
}

int sweepScrollHeight(HWND toolbar) {
    return theme::scalePixels(toolbar, 10);
}

// Keep the real Windows scroll control for its keyboard and accessibility
// semantics. Paint the rail and thumb in the same palette as the job cards.
LRESULT CALLBACK paintSweepScrollbar(HWND window, UINT message, WPARAM wparam,
                                     LPARAM lparam, UINT_PTR, DWORD_PTR data) {
    if (message == WM_ERASEBKGND) return 1;
    if (message != WM_PAINT && message != WM_PRINTCLIENT)
        return DefSubclassProc(window, message, wparam, lparam);
    PAINTSTRUCT paint{};
    const auto target = message == WM_PAINT ? BeginPaint(window, &paint) : reinterpret_cast<HDC>(wparam);
    RECT area{};
    GetClientRect(window, &area);
    auto& buffer = *reinterpret_cast<GdiBackBuffer*>(data);
    const auto dc = message == WM_PAINT ? buffer.target(target, area.right, area.bottom) : target;
    const auto background = CreateSolidBrush(theme::background);
    FillRect(dc, &area, background);
    DeleteObject(background);
    SCROLLINFO info{sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS};
    if (GetScrollInfo(window, SB_CTL, &info) && info.nPage) {
        const int margin = std::min(int(area.right) / 4, GetSystemMetricsForDpi(SM_CXHSCROLL, GetDpiForWindow(window)));
        const int track = int(area.right) - 2 * margin;
        const int extent = std::max(1, info.nMax - info.nMin + 1);
        const int thumb = std::clamp(MulDiv(track, int(info.nPage), extent), std::min(track, 16), track);
        const int offset = MulDiv(track - thumb, info.nPos - info.nMin, std::max(1, extent - int(info.nPage)));
        const auto rounded = [&](int left, int right, int height, COLORREF color) {
            const int top = (area.bottom - height) / 2;
            const auto brush = CreateSolidBrush(color);
            const auto oldBrush = SelectObject(dc, brush);
            const auto oldPen = SelectObject(dc, GetStockObject(NULL_PEN));
            RoundRect(dc, left, top, right, top + height, height, height);
            SelectObject(dc, oldPen);
            SelectObject(dc, oldBrush);
            DeleteObject(brush);
        };
        rounded(margin, margin + track, std::max(1, int(area.bottom) / 4), theme::border);
        rounded(margin + offset, margin + offset + thumb, std::max(2, int(area.bottom) / 2),
                GetFocus() == window ? theme::accentStrong : theme::muted);
    }
    if (message == WM_PAINT) {
        if (dc != target) buffer.present(target, paint.rcPaint);
        EndPaint(window, &paint);
    }
    return 0;
}
}

void PlotDragToolbar::changeFourier(int control) {
    auto settings = canvas_->fourier();
    if (!settings) return;
    static const std::vector<std::string> shapes{"hann", "gaussian", "blackman", "hamming", "rectangular"};
    if (control == 0) settings->windowLength /= 1.5;
    if (control == 1) settings->windowLength *= 1.5;
    if (control == 2) settings->overlap = std::max(0.0, settings->overlap - 0.125);
    if (control == 3) settings->overlap = std::min(0.9375, settings->overlap + (settings->overlap < 0.875 ? 0.125 : 0.0625));
    if (control == 4) {
        const auto at = std::find(shapes.begin(), shapes.end(), settings->window) - shapes.begin();
        settings->window = shapes[static_cast<std::size_t>(at + 1) % shapes.size()];
    }
    if (control == 5) settings->component = (settings->component + 1) % std::max<std::size_t>(1, settings->components);
    canvas_->setFourier(*settings);
}

void PlotDragToolbar::setPlaying(bool playing) {
    const auto animation = canvas_ ? canvas_->animation() : std::nullopt;
    playing_ = playing && animation && canvas_->pageCount() > 1;
    if (playing_) SetTimer(window_, kFrameTimer, static_cast<UINT>(std::max(20.0, animation->frameSeconds * 1000)), nullptr);
    else KillTimer(window_, kFrameTimer);
    if (play_) SetWindowTextW(play_, playing_ ? L"Pause" : L"Play");
}

void PlotDragToolbar::advanceFrame() {
    const auto animation = canvas_->animation();
    if (!animation) { setPlaying(false); return; }
    int next = canvas_->page() + 1;
    if (next >= canvas_->pageCount()) {
        if (!animation->loop) { setPlaying(false); return; }
        next = 0;
    }
    canvas_->setPage(next);
}

bool PlotDragToolbar::create(HWND parent, PlotCanvas& canvas, const theme::Fonts& fonts) {
    canvas_ = &canvas; fonts_ = &fonts;
    const auto instance = GetModuleHandleW(nullptr);
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS)
        return false;
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"Plot drag mode",
        WS_CHILD | WS_VISIBLE | WS_CLIPCHILDREN | WS_CLIPSIBLINGS,
        0, 0, 0, 0, parent, nullptr, instance, this);
    return window_ != nullptr;
}

void PlotDragToolbar::updateCoordinates() {
    if (!canvas_ || !dimensional_) return;
    const bool sweep = canvas_->shownSweepPlot() != nullptr;
    // A choice only where the plot has both: an eigenvalue plot has no such coordinates, and most systems have one set.
    const bool both = !sweep && !canvas_->splitWorkspace() && canvas_->canDisplayCoordinates("dimensional") && canvas_->canDisplayCoordinates("dimensionless");
    for (const auto control : {dimensionless_, dimensional_}) ShowWindow(control, both ? SW_SHOWNA : SW_HIDE);
    const bool functions = !canvas_->splitWorkspace() || showsEigenfunctions();
    // In a spectrum workspace only what the panels have is shown: an angle has no scale, a measure is not complex.
    const auto view = canvas_->splitWorkspace() ? canvas_->eigenpairView() : std::nullopt;
    const bool psi = !view || view->measure.empty() || view->measure == "value", angle = view && psi && canvas_->complexDisplay() == "phase-contours";
    for (const auto control : scales_) ShowWindow(control, sweep || !functions || angle ? SW_HIDE : SW_SHOWNA);
    const char* scaleNames[] = {"auto","linear","log","symlog"};
    for (int i = 0; i < 4; ++i)
        SendMessageW(scales_[i],BM_SETCHECK,canvas_->valueScaling() == scaleNames[i] ? BST_CHECKED : BST_UNCHECKED,0);
    const auto current = canvas_->displayCoordinates();
    const bool krom = canvas_->splitWorkspace();
    const auto display = canvas_->complexDisplay();
    for (const auto h : {phaseContours_,realImaginary_,magnitudePhase_,domainColoring_})
        ShowWindow(h,functions && psi && (krom || !display.empty()) ? SW_SHOWNA : SW_HIDE);
    for (const auto h : {allModes_,noModes_}) ShowWindow(h,krom ? SW_SHOWNA : SW_HIDE);
    SendMessageW(phaseContours_,BM_SETCHECK,display == "phase-contours" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(realImaginary_,BM_SETCHECK,display == "real-imaginary" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(magnitudePhase_,BM_SETCHECK,display == "magnitude-phase" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(domainColoring_,BM_SETCHECK,display == "domain-coloring" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(dimensional_, BM_SETCHECK, current == "dimensional" ? BST_CHECKED : BST_UNCHECKED, 0);
    SendMessageW(dimensionless_, BM_SETCHECK, current == "dimensionless" ? BST_CHECKED : BST_UNCHECKED, 0);
    updateEigenpairs();
    const auto animation = canvas_->animation();
    const auto fourier = canvas_->fourier();
    for (int i = 0; i < 6; ++i) ShowWindow(fourier_[i], fourier && (i < 5 || animation) ? SW_SHOWNA : SW_HIDE);
    if (fourier) SetWindowTextW(fourier_[4], wide(fourier->window).c_str());
    for (const auto h : {first_, back_, play_, forward_, stop_}) ShowWindow(h, animation ? SW_SHOWNA : SW_HIDE);
    layout();
    if (sweep) PostMessageW(GetParent(window_), kSweepBoardLayoutMessage, 0, 0);
    InvalidateRect(window_, nullptr, FALSE);
    if (canvas_->payloadIdentity() != animated_) {  // a new payload: autoplay animations
        animated_ = canvas_->payloadIdentity();
        setPlaying(animation && animation->autoplay);
    }
}

int PlotDragToolbar::preferredHeight(int width) const {
    const auto ui = theme::metrics(window_);
    const int rows = rowCount(width);
    const int defaultHeight = rows ? ui.toolbarHeight * rows + ui.compactGap : 0;
    const auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep) return defaultHeight;
    return theme::scalePixels(window_, sweep->runsOpen() ? 91 : 28);
}

void PlotDragToolbar::scrollBoard(int position) {
    boardScroll_ = std::clamp(position, 0, boardScrollLimit_);
    if (boardBar_) {
        SetScrollPos(boardBar_, SB_CTL, boardScroll_, FALSE);
        InvalidateRect(boardBar_, nullptr, FALSE);
    }
    InvalidateRect(window_, &board_, FALSE);
}

void PlotDragToolbar::layout() {
    RECT area{}; GetClientRect(window_, &area);
    const int gap = theme::metrics(window_).compactGap;
    const int rows = std::max(1, rowCount(area.right)), height = std::max(1, static_cast<int>(area.bottom) / rows - gap);
    arrange(area.right, [&](HWND control, int row, int x, int width) { MoveWindow(control, x, row * (height + gap), width, height, TRUE); });
    placeTips();
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    board_ = sweep ? area : RECT{};
    boardScrollLimit_ = 0;
    bool scrollVisible = false;
    if (sweep && sweep->runsOpen() && !sweep->runs().empty() && area.right > 0) {
        const auto dpi = GetDpiForWindow(window_);
        const auto dc = GetDC(window_);
        if (dc) {
            sweepboard::BoardSize size;
            {
                Gdiplus::Graphics g(dc);
                size = sweepboard::boardSize(g, sweep->runs(), sweep->jobs(), true, dpi / 96.0f, true);
            }
            ReleaseDC(window_, dc);
            boardScrollLimit_ = std::max(0, int(std::ceil(size.width)) - int(area.right));
            if (boardScrollLimit_ > 0) {
                const int bar = sweepScrollHeight(window_);
                board_.bottom = std::max(0L, board_.bottom - bar);
                RECT position{};
                GetWindowRect(boardBar_, &position);
                MapWindowPoints(HWND_DESKTOP, window_, reinterpret_cast<POINT*>(&position), 2);
                const RECT wanted{0, board_.bottom, area.right, board_.bottom + bar};
                if (!EqualRect(&position, &wanted))
                    MoveWindow(boardBar_, 0, board_.bottom, area.right, bar, FALSE);
                SCROLLINFO info{sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS};
                info.nMax = int(std::ceil(size.width)) - 1;
                info.nPage = static_cast<UINT>(area.right);
                info.nPos = std::min(boardScroll_, boardScrollLimit_);
                SetScrollInfo(boardBar_, SB_CTL, &info, FALSE);
                scrollVisible = true;
            }
        }
    }
    const bool wasVisible = (GetWindowLongPtrW(boardBar_, GWL_STYLE) & WS_VISIBLE) != 0;
    if (wasVisible != scrollVisible) ShowWindow(boardBar_, scrollVisible ? SW_SHOWNA : SW_HIDE);
    scrollBoard(boardScroll_);
}

void PlotDragToolbar::paint(HDC target) {
    RECT area{}; GetClientRect(window_, &area);
    const auto brush = CreateSolidBrush(theme::background);
    FillRect(target, &area, brush); DeleteObject(brush);
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || board_.right - board_.left < 80) return;
    Gdiplus::Graphics g(target);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    auto palette = sweepboard::lightPalette();
    palette.cell = theme::color(theme::panelRaised); palette.frame = theme::color(theme::border);
    palette.ink = theme::color(theme::text); palette.sub = theme::color(theme::muted);
    const float scale = static_cast<float>(GetDpiForWindow(window_)) / 96.0f;
    const auto border = CreateSolidBrush(theme::border);
    FrameRect(target, &board_, border);
    DeleteObject(border);
    if (sweep->runs().empty()) {
        const std::wstring label = sweep->runsOpen()
            ? L"Job board  \u25be   No active sweeps for this sheet and worker filter"
            : L"Job board  \u25b8   No active sweeps for this sheet and worker filter";
        const float labelWidth = sweepboard::measurePlain(g, label, 12*scale);
        sweepboard::plainText(g, label, 8*scale + labelWidth/2, 11*scale, 12*scale,
            palette.sub, Gdiplus::StringAlignmentCenter, Gdiplus::StringAlignmentCenter);
        return;
    }
    sweepboard::drawBoard(g, Gdiplus::RectF(static_cast<float>(board_.left), static_cast<float>(board_.top),
                                            static_cast<float>(board_.right - board_.left), static_cast<float>(board_.bottom - board_.top)),
                          sweep->runs(), sweep->jobs(), sweep->runsOpen(), scale, palette, true,
                          static_cast<float>(boardScroll_), &cardScroll_,
                          dropPriority_ ? std::optional(sweepboard::priorityLevel(*dropPriority_)) : std::nullopt);
}

bool PlotDragToolbar::scrollJobCard(POINT local, int delta) {
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || !sweep->runsOpen() || !PtInRect(&board_, local)) return false;
    const auto dc = GetDC(window_);
    if (!dc) return false;
    std::optional<sweepboard::BoardCardHit> card;
    {
        Gdiplus::Graphics graphics(dc);
        card = sweepboard::boardCardAt(graphics, sweep->runs(), sweep->jobs(),
            {float(local.x-board_.left+boardScroll_), float(local.y-board_.top)}, GetDpiForWindow(window_)/96.0f, true, float(board_.right-board_.left));
    }
    ReleaseDC(window_, dc);
    if (!card || !card->hiddenRows) return false;
    cardWheelRemainder_ += delta;
    const int steps = cardWheelRemainder_ / WHEEL_DELTA;
    cardWheelRemainder_ %= WHEEL_DELTA;
    auto& row = cardScroll_[sweep->runs()[card->index].sweepId];
    row = static_cast<std::size_t>(std::clamp(int(row)-steps, 0, int(card->hiddenRows)));
    InvalidateRect(window_, &board_, FALSE);
    return true;
}

bool PlotDragToolbar::showJobMenu(POINT screen) {
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || !sweep->runsOpen() || sweep->runs().empty()) return false;
    const auto database = sweep->queueDatabase();
    if (database.empty()) return false;
    POINT local = screen;
    ScreenToClient(window_, &local);
    if (!PtInRect(&board_, local)) return false;
    const float scale = GetDpiForWindow(window_) / 96.0f;
    if (local.y - board_.top < 15 * scale) return false;
    const auto dc = GetDC(window_);
    if (!dc) return false;
    std::optional<sweepboard::BoardCardHit> card;
    {
        Gdiplus::Graphics graphics(dc);
        card = sweepboard::boardCardAt(graphics, sweep->runs(), sweep->jobs(),
            Gdiplus::PointF(float(local.x - board_.left + boardScroll_),
                            float(local.y - board_.top)), scale, true, float(board_.right-board_.left));
    }
    ReleaseDC(window_, dc);
    if (!card) return false;
    const auto selected = sweep->runs()[card->index];
    const auto menu = CreatePopupMenu();
    if (!menu) return false;
    const UINT flags = MF_STRING | (boardAction_.valid() ? MF_GRAYED : 0);
    AppendMenuW(menu, flags, pauseSweep, L"Pause sweep");
    AppendMenuW(menu, flags, resumeSweep, L"Resume sweep");
    const auto priority = sweepboard::priorityLevel(selected.priority);
    AppendMenuW(menu, flags | (priority == sweepboard::PriorityLevel::high ? MF_GRAYED : 0),
        prioritizeSweep, L"Prioritize sweep");
    AppendMenuW(menu, flags | (priority == sweepboard::PriorityLevel::low ? MF_GRAYED : 0),
        deprioritizeSweep, L"Deprioritize sweep");
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, flags, retryBroken, L"Retry failed or quarantined chunks");
    AppendMenuW(menu, flags, recoverRemote, L"Recover stale remote chunks");
    AppendMenuW(menu, flags, chunkDetails, L"Show chunk details");
    const UINT choice = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_RIGHTBUTTON,
        screen.x, screen.y, 0, window_, nullptr);
    DestroyMenu(menu);
    if (choice) queueJobAction(selected.sweepId, choice);
    return true;
}

void PlotDragToolbar::queueJobAction(const std::string& sweepId, unsigned choice, int targetPriority) {
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || boardAction_.valid() || sweepId.empty()) return;
    const auto database = sweep->queueDatabase();
    if (database.empty()) return;
    std::packaged_task<BoardActionResult()> task([database, id = sweepId, choice, targetPriority] {
        return applySweepAction(database, id, choice, targetPriority);
    });
    boardAction_ = task.get_future();
    boardActionSweep_ = sweepId;
    std::thread(std::move(task)).detach();
    SetTimer(window_, kBoardActionTimer, 120, nullptr);
}

LRESULT PlotDragToolbar::message(UINT messageValue, WPARAM wparam, LPARAM lparam) {
    if (messageValue == WM_CREATE) {
        boardBar_ = CreateWindowExW(0, L"SCROLLBAR", L"Scroll sweep jobs horizontally", WS_CHILD | WS_TABSTOP | SBS_HORZ,
            0, 0, 0, 0, window_, nullptr, GetModuleHandleW(nullptr), nullptr);
        if (boardBar_) SetWindowSubclass(boardBar_, paintSweepScrollbar, 1, reinterpret_cast<DWORD_PTR>(&boardScrollBuffer_));
        auto button = [&](int id, const wchar_t* label, bool first, bool pushLike = true) {
            const auto result = CreateWindowExW(0, L"BUTTON", label,
                WS_CHILD | WS_VISIBLE | WS_TABSTOP
                    | (pushLike ? BS_RADIOBUTTON | BS_PUSHLIKE : BS_AUTORADIOBUTTON)
                    | (first ? WS_GROUP : 0),
                0, 0, 0, 0, window_, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)),
                GetModuleHandleW(nullptr), nullptr);
            if (pushLike) theme::styleToggleButton(result, fonts_->body);
            else theme::styleControl(result, fonts_->body);
            return result;
        };
        dimensionless_ = button(kDimensionlessId, L"Dimensionless", true, false);
        dimensional_ = button(kDimensionalId, L"Dimensional", false, false);
        phaseContours_ = button(4,L"Phase + |\x03C8| contours",true,false);
        realImaginary_ = button(5,L"Real / Imaginary",false,false);
        magnitudePhase_ = button(6,L"Magnitude / Phase",false,false);
        domainColoring_ = button(7,L"Domain coloring",false,false);
        allModes_ = button(8,L"All",true);
        noModes_ = button(9,L"None",false);
        for (const auto h : {allModes_,noModes_}) SetWindowLongPtrW(h,GWL_STYLE,
            (GetWindowLongPtrW(h,GWL_STYLE) & ~BS_TYPEMASK) | BS_PUSHBUTTON);
        const wchar_t* scales[] = {L"Auto scale",L"Linear",L"Log",L"Symmetric log"};
        for (int i = 0; i < 4; ++i) scales_[i] = button(10+i,scales[i],i == 0,false);
        const auto push = [&](int id, const wchar_t* label) {
            const auto h = CreateWindowExW(0, L"BUTTON", label, WS_CHILD | WS_TABSTOP | BS_PUSHBUTTON, 0, 0, 0, 0, window_,
                reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), nullptr);
            theme::styleControl(h, fonts_->body);
            return h;
        };
        first_ = push(kFirstFrameId, L"|<");
        back_ = push(kBackFrameId, L"<");
        play_ = push(kPlayId, L"Play");
        forward_ = push(kForwardFrameId, L">");
        stop_ = push(kStopId, L"Stop");
        const wchar_t* windows[] = {L"Shorter",L"Longer",L"Overlap -",L"Overlap +",L"hann",L"Next state"};
        for (int i = 0; i < 6; ++i) fourier_[i] = push(kFourierId + i, windows[i]);
        createEigenpairs();
        if (!dimensionless_ || !dimensional_) return -1;
        updateCoordinates();
        return 0;
    }
    if (messageValue == WM_COMMAND && eigenpairCommand(LOWORD(wparam), HIWORD(wparam))) return 0;
    if (messageValue == WM_COMMAND && HIWORD(wparam) == BN_CLICKED) {
        if (LOWORD(wparam) == kDimensionalId) canvas_->setDisplayCoordinates("dimensional");
        if (LOWORD(wparam) == kDimensionlessId) canvas_->setDisplayCoordinates("dimensionless");
        if (LOWORD(wparam) == 4) canvas_->setComplexDisplay("phase-contours");
        if (LOWORD(wparam) == 5) canvas_->setComplexDisplay("real-imaginary");
        if (LOWORD(wparam) == 6) canvas_->setComplexDisplay("magnitude-phase");
        if (LOWORD(wparam) == 7) canvas_->setComplexDisplay("domain-coloring");
        if (LOWORD(wparam) == 8) canvas_->selectAllKromModes(true);
        if (LOWORD(wparam) == 9) canvas_->selectAllKromModes(false);
        if (LOWORD(wparam) == kFirstFrameId) { setPlaying(false); canvas_->setPage(0); }
        if (LOWORD(wparam) == kBackFrameId) {
            setPlaying(false);
            canvas_->setPage(canvas_->page() > 0 ? canvas_->page() - 1 : canvas_->pageCount() - 1);
        }
        if (LOWORD(wparam) == kPlayId) setPlaying(!playing_);
        if (LOWORD(wparam) == kForwardFrameId) {
            setPlaying(false);
            canvas_->setPage(canvas_->page() + 1 < canvas_->pageCount() ? canvas_->page() + 1 : 0);
        }
        if (LOWORD(wparam) == kStopId) { setPlaying(false); canvas_->setPage(0); }
        if (LOWORD(wparam) >= kFourierId && LOWORD(wparam) < kFourierId + 6) changeFourier(LOWORD(wparam) - kFourierId);
        if (LOWORD(wparam) >= 10 && LOWORD(wparam) <= 13) {
            const char* scales[] = {"auto","linear","log","symlog"};
            canvas_->setValueScaling(scales[LOWORD(wparam)-10]);
        }
        updateCoordinates();
        return 0;
    }
    if (messageValue == WM_TIMER && wparam == kFrameTimer) { advanceFrame(); return 0; }
    if (messageValue == WM_TIMER && wparam == kBoardActionTimer) {
        if (boardAction_.valid() && boardAction_.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            KillTimer(window_, kBoardActionTimer);
            const auto result = boardAction_.get();
            if (auto* sweep = canvas_->shownSweepPlot(); sweep && result.priority) {
                sweep->setRunPriority(boardActionSweep_, *result.priority);
                InvalidateRect(window_, &board_, FALSE);
            }
            if (!result.message.empty()) MessageBoxW(window_, result.message.c_str(), L"Sweep jobs", MB_OK | MB_ICONINFORMATION);
        }
        return 0;
    }
    if (messageValue == WM_TIMER && wparam == kPriorityDragTimer) {
        if (dropPriority_ && boardScrollLimit_ > 0) {
            POINT cursor{};
            GetCursorPos(&cursor);
            ScreenToClient(window_, &cursor);
            const int edge = theme::scalePixels(window_, 24);
            const auto before = boardScroll_;
            if (cursor.y >= board_.top && cursor.y < board_.bottom) {
                if (cursor.x < board_.left+edge) scrollBoard(boardScroll_-edge);
                else if (cursor.x >= board_.right-edge) scrollBoard(boardScroll_+edge);
            }
            if (before != boardScroll_)
                SendMessageW(window_, WM_MOUSEMOVE, MK_LBUTTON, MAKELPARAM(cursor.x, cursor.y));
        }
        return 0;
    }
    if (messageValue == WM_DESTROY) {
        KillTimer(window_, kFrameTimer);
        KillTimer(window_, kBoardActionTimer);
        KillTimer(window_, kPriorityDragTimer);
    }
    if (messageValue == WM_CONTEXTMENU && showJobMenu({GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)})) return 0;
    if (messageValue == WM_SIZE) { layout(); return 0; }
    if (messageValue == WM_LBUTTONDOWN) {
        const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        auto* sweep = canvas_->shownSweepPlot();
        if (PtInRect(&board_, point) && sweep) {
            if (!sweep->runsOpen() || point.y < theme::scalePixels(window_, 15)) {
                canvas_->toggleSweepBoard();
                layout();
                PostMessageW(GetParent(window_), kSweepBoardLayoutMessage, 0, 0);
            } else {
                const auto dc = GetDC(window_);
                std::optional<sweepboard::BoardCardHit> card;
                if (dc) {
                    {
                        Gdiplus::Graphics graphics(dc);
                        card = sweepboard::boardCardAt(graphics, sweep->runs(), sweep->jobs(),
                            {float(point.x-board_.left+boardScroll_), float(point.y-board_.top)},
                            GetDpiForWindow(window_)/96.0f, true, float(board_.right-board_.left));
                    }
                    ReleaseDC(window_, dc);
                }
                if (card && card->pageDelta) {
                    sweepboard::flipCardPage(card->group, card->members, card->pageDelta);
                    InvalidateRect(window_, &board_, FALSE);
                } else if (card && card->onTitle && !sweep->queueDatabase().empty() && !boardAction_.valid()) {
                    draggedSweep_ = sweep->runs()[card->index].sweepId;
                    priorityDragStart_ = point;
                    SetCapture(window_);
                    SetTimer(window_, kPriorityDragTimer, 80, nullptr);
                } else if (boardScrollLimit_ > 0) {
                    boardDragging_ = true;
                    boardDragX_ = point.x;
                    boardDragScroll_ = boardScroll_;
                    SetCapture(window_);
                }
            }
        }
        return 0;
    }
    if (messageValue == WM_MOUSEMOVE && !draggedSweep_.empty()) {
        const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (!dropPriority_ && std::abs(point.x-priorityDragStart_.x) < theme::scalePixels(window_, 5)
            && std::abs(point.y-priorityDragStart_.y) < theme::scalePixels(window_, 5)) return 0;
        auto* sweep = canvas_->shownSweepPlot();
        const auto dc = GetDC(window_);
        if (sweep && dc) {
            {
                Gdiplus::Graphics graphics(dc);
                const auto tier = sweepboard::boardPriorityAt(graphics, sweep->runs(), sweep->jobs(),
                    float(point.x-board_.left+boardScroll_), GetDpiForWindow(window_)/96.0f,
                    float(board_.right-board_.left));
                dropPriority_ = sweepboard::queuePriority(tier);
            }
            InvalidateRect(window_, &board_, FALSE);
        }
        if (dc) ReleaseDC(window_, dc);
        return 0;
    }
    if (messageValue == WM_MOUSEMOVE && boardDragging_) {
        scrollBoard(boardDragScroll_ + boardDragX_ - GET_X_LPARAM(lparam));
        return 0;
    }
    if (messageValue == WM_LBUTTONUP && (boardDragging_ || !draggedSweep_.empty())) {
        const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (dropPriority_ && PtInRect(&board_, point)) {
            if (const auto* sweep = canvas_->shownSweepPlot()) {
                const auto run = std::find_if(sweep->runs().begin(), sweep->runs().end(),
                    [&](const auto& item) { return item.sweepId == draggedSweep_; });
                if (run != sweep->runs().end()
                    && sweepboard::priorityLevel(run->priority) != sweepboard::priorityLevel(*dropPriority_))
                    queueJobAction(draggedSweep_, assignPriority, *dropPriority_);
            }
        }
        boardDragging_ = false;
        draggedSweep_.clear();
        dropPriority_.reset();
        if (GetCapture() == window_) ReleaseCapture();
        InvalidateRect(window_, &board_, FALSE);
        return 0;
    }
    if (messageValue == WM_CAPTURECHANGED) {
        KillTimer(window_, kPriorityDragTimer);
        boardDragging_ = false;
        auto repaint = dropPriority_.has_value();
        draggedSweep_.clear();
        dropPriority_.reset();
        if (repaint) InvalidateRect(window_, &board_, FALSE);
    }
    if (messageValue == WM_MOUSEWHEEL || messageValue == WM_MOUSEHWHEEL) {
        POINT local{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        ScreenToClient(window_, &local);
        const int delta = GET_WHEEL_DELTA_WPARAM(wparam);
        if (messageValue == WM_MOUSEWHEEL && !(GET_KEYSTATE_WPARAM(wparam) & MK_SHIFT)
            && scrollJobCard(local, delta)) return 0;
        if (boardScrollLimit_ && PtInRect(&board_, local)) {
            const int pixels = delta * theme::scalePixels(window_, 96) / WHEEL_DELTA;
            scrollBoard(boardScroll_ + (messageValue == WM_MOUSEHWHEEL ? pixels : -pixels));
            return 0;
        }
    }
    if (messageValue == WM_HSCROLL && reinterpret_cast<HWND>(lparam) == boardBar_) {
        const int line = theme::scalePixels(window_, 32), page = std::max(line, int(board_.right) - line);
        switch (LOWORD(wparam)) {
        case SB_LINELEFT: scrollBoard(boardScroll_ - line); break;
        case SB_LINERIGHT: scrollBoard(boardScroll_ + line); break;
        case SB_PAGELEFT: scrollBoard(boardScroll_ - page); break;
        case SB_PAGERIGHT: scrollBoard(boardScroll_ + page); break;
        case SB_LEFT: scrollBoard(0); break;
        case SB_RIGHT: scrollBoard(boardScrollLimit_); break;
        case SB_THUMBTRACK:
        case SB_THUMBPOSITION: {
            SCROLLINFO info{sizeof(info), SIF_TRACKPOS};
            if (GetScrollInfo(boardBar_, SB_CTL, &info)) scrollBoard(info.nTrackPos);
            break;
        }
        }
        return 0;
    }
    if (messageValue == WM_PAINT) {
        PAINTSTRUCT state{}; const auto target = BeginPaint(window_, &state);
        RECT area{};
        GetClientRect(window_, &area);
        const auto staging = boardBuffer_.target(target, area.right, area.bottom);
        paint(staging);
        if (staging != target) boardBuffer_.present(target, state.rcPaint);
        EndPaint(window_, &state);
        return 0;
    }
    if (messageValue == WM_PRINTCLIENT) { paint(reinterpret_cast<HDC>(wparam)); return 0; }
    if (messageValue == WM_ERASEBKGND) return 1;
    if (messageValue == WM_CTLCOLORSTATIC || messageValue == WM_CTLCOLORBTN) {
        const auto target = reinterpret_cast<HDC>(wparam);
        SetTextColor(target, theme::muted); SetBkColor(target, theme::background);
        SetDCBrushColor(target, theme::background);
        return reinterpret_cast<LRESULT>(GetStockObject(DC_BRUSH));
    }
    return DefWindowProcW(window_, messageValue, wparam, lparam);
}

LRESULT CALLBACK PlotDragToolbar::procedure(HWND window, UINT message,
                                           WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<PlotDragToolbar*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<PlotDragToolbar*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    return self ? self->message(message, wparam, lparam)
                : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
