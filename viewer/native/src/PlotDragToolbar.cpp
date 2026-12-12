#include "dynsyslab_viewer/PlotDragToolbar.hpp"

#include "SweepBoard.hpp"
#include "SweepPlot.hpp"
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
constexpr int kArrangeId = 1;
constexpr int kPanId = 2;
constexpr int kDimensionalId = 3;
constexpr int kDimensionlessId = 4;
constexpr int kFirstFrameId = 20, kBackFrameId = 21, kPlayId = 22, kForwardFrameId = 23, kStopId = 24;
constexpr int kFourierId = 30;
constexpr UINT_PTR kFrameTimer = 1;
constexpr UINT_PTR kBoardActionTimer = 2;

enum JobMenu : UINT { pauseSweep = 1, resumeSweep, prioritizeSweep, deprioritizeSweep,
                      retryBroken, recoverRemote, chunkDetails };

std::wstring applySweepAction(const std::string& database, const std::string& sweepId, UINT action) {
    try {
        namespace fs = std::filesystem;
        using dynsyslab::core::JobStatus;
        if (!fs::is_regular_file(fs::u8path(database))) return L"The sweep queue is unavailable.";
        dynsyslab::core::JobStore store(fs::u8path(database));
        const auto array = "array-" + sweepId;
        const auto ids = store.arrayJobIds(array);
        if (ids.empty()) return L"No scheduler jobs were found for this sweep.";
        std::size_t changed = 0;
        switch (action) {
        case pauseSweep: changed = store.pauseJobs(ids); break;
        case resumeSweep: {
            std::vector<std::string> paused;
            for (const auto& id : ids)
                if (const auto state = store.state(id); state && state->first == JobStatus::paused)
                    paused.push_back(id);
            changed = store.resumeJobs(paused, "resumed from Viewer");
            break;
        }
        case prioritizeSweep: changed = store.shiftPriority(ids, 10); break;
        case deprioritizeSweep: changed = store.shiftPriority(ids, -10); break;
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
        return changed ? std::wstring() : L"No chunks were eligible for that action.";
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

void PlotDragToolbar::setMode(PlotBackgroundDragMode mode) {
    canvas_->setBackgroundDragMode(mode);
    const bool arrange = mode == PlotBackgroundDragMode::rearrange_panels;
    SendMessageW(arrange_, BM_SETCHECK, arrange ? BST_CHECKED : BST_UNCHECKED, 0);
    SendMessageW(pan_, BM_SETCHECK, arrange ? BST_UNCHECKED : BST_CHECKED, 0);

}

void PlotDragToolbar::updateCoordinates() {
    if (!canvas_ || !dimensional_) return;
    const bool sweep = canvas_->shownSweepPlot() != nullptr;
    for (const auto control : {arrange_, pan_, dimensionless_, dimensional_})
        ShowWindow(control, sweep ? SW_HIDE : SW_SHOWNA);
    for (const auto control : scales_) ShowWindow(control, sweep ? SW_HIDE : SW_SHOWNA);
    layout();
    if (sweep) PostMessageW(GetParent(window_), kSweepBoardLayoutMessage, 0, 0);
    InvalidateRect(window_, nullptr, FALSE);
    const char* scaleNames[] = {"auto","linear","log","symlog"};
    for (int i = 0; i < 4; ++i)
        SendMessageW(scales_[i],BM_SETCHECK,canvas_->valueScaling() == scaleNames[i] ? BST_CHECKED : BST_UNCHECKED,0);
    const auto current = canvas_->displayCoordinates();
    const bool krom = canvas_->isKrom();
    const auto display = canvas_->complexDisplay();
    for (const auto h : {realImaginary_,magnitudePhase_,domainColoring_})
        ShowWindow(h,krom || !display.empty() ? SW_SHOWNA : SW_HIDE);
    for (const auto h : {allModes_,noModes_}) ShowWindow(h,krom ? SW_SHOWNA : SW_HIDE);
    SendMessageW(realImaginary_,BM_SETCHECK,display == "real-imaginary" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(magnitudePhase_,BM_SETCHECK,display == "magnitude-phase" ? BST_CHECKED : BST_UNCHECKED,0);
    SendMessageW(domainColoring_,BM_SETCHECK,display == "domain-coloring" ? BST_CHECKED : BST_UNCHECKED,0);
    EnableWindow(dimensional_, canvas_->canDisplayCoordinates("dimensional"));
    EnableWindow(dimensionless_, canvas_->canDisplayCoordinates("dimensionless"));
    SendMessageW(dimensional_, BM_SETCHECK, current == "dimensional" ? BST_CHECKED : BST_UNCHECKED, 0);
    SendMessageW(dimensionless_, BM_SETCHECK, current == "dimensionless" ? BST_CHECKED : BST_UNCHECKED, 0);
    const auto animation = canvas_->animation();
    const auto fourier = canvas_->fourier();
    for (int i = 0; i < 6; ++i) ShowWindow(fourier_[i], fourier && (i < 5 || animation) ? SW_SHOWNA : SW_HIDE);
    if (fourier) SetWindowTextW(fourier_[4], wide(fourier->window).c_str());
    for (const auto h : {first_, back_, play_, forward_, stop_}) ShowWindow(h, animation ? SW_SHOWNA : SW_HIDE);
    if (canvas_->payloadIdentity() != animated_) {  // a new payload: autoplay animations
        animated_ = canvas_->payloadIdentity();
        setPlaying(animation && animation->autoplay);
    }
}

int PlotDragToolbar::preferredHeight(int width) const {
    const auto ui = theme::metrics(window_);
    const int defaultHeight = ui.toolbarHeight * rowCount() + ui.compactGap;
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || !sweep->runsOpen() || sweep->runs().empty()) return defaultHeight;
    const auto dc = GetDC(window_);
    if (!dc) return defaultHeight;
    const auto dpi = GetDpiForWindow(window_);
    sweepboard::BoardSize size;
    {
        Gdiplus::Graphics g(dc);
        size = sweepboard::boardSize(g, sweep->runs(), sweep->jobs(), true, dpi / 96.0f);
    }
    ReleaseDC(window_, dc);
    const int bar = size.width > width ? sweepScrollHeight(window_) : 0;
    return std::max(defaultHeight, static_cast<int>(std::ceil(size.height)) + bar + ui.compactGap);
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
    const auto ui = theme::metrics(window_);
    const int gap = ui.compactGap;
    const int width = std::min(theme::scalePixels(window_, 128),
        std::max(1, static_cast<int>(area.right - gap * 4) / 4));
    const int height = std::max(1, static_cast<int>(area.bottom) / rowCount() - gap);
    MoveWindow(arrange_, 0, 0, width, height, TRUE);
    MoveWindow(pan_, width + gap, 0, width, height, TRUE);
    MoveWindow(dimensionless_, (width + gap) * 2 + gap, 0, width, height, TRUE);
    MoveWindow(dimensional_, (width + gap) * 3 + gap, 0, width, height, TRUE);
    const int frameWidth = std::min(theme::scalePixels(window_, 64), width / 2 + gap);
    int frameX = (width + gap) * 4 + gap * 3;
    for (const auto h : {first_, back_, play_, forward_, stop_}) { MoveWindow(h, frameX, 0, frameWidth, height, TRUE); frameX += frameWidth + gap; }
    const int modeWidth = std::min(theme::scalePixels(window_,164),std::max(1,static_cast<int>(area.right-gap*5)/4));
    const int scaleY = (rowCount()-1)*(height+gap);
    for (int i = 0; i < 4; ++i) MoveWindow(scales_[i],i*(modeWidth+gap),scaleY,modeWidth,height,TRUE);
    const int y = height+gap;
    for (int i = 0; i < 6; ++i) MoveWindow(fourier_[i],i*(width+gap),y,width,height,TRUE);
    MoveWindow(realImaginary_,0,y,modeWidth,height,TRUE);
    MoveWindow(magnitudePhase_,modeWidth+gap,y,modeWidth,height,TRUE);
    MoveWindow(domainColoring_,2*(modeWidth+gap),y,modeWidth,height,TRUE);
    MoveWindow(allModes_,3*(modeWidth+gap),y,modeWidth/2,height,TRUE);
    MoveWindow(noModes_,3*(modeWidth+gap)+modeWidth/2+gap,y,modeWidth/2,height,TRUE);
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    board_ = sweep ? area : RECT{};
    boardScrollLimit_ = boardVerticalLimit_ = 0;
    ShowWindow(boardBar_, SW_HIDE);
    if (sweep && sweep->runsOpen() && !sweep->runs().empty() && area.right > 0) {
        const auto dpi = GetDpiForWindow(window_);
        const auto dc = GetDC(window_);
        if (dc) {
            sweepboard::BoardSize size;
            {
                Gdiplus::Graphics g(dc);
                size = sweepboard::boardSize(g, sweep->runs(), sweep->jobs(), true, dpi / 96.0f);
            }
            ReleaseDC(window_, dc);
            boardScrollLimit_ = std::max(0, int(std::ceil(size.width)) - int(area.right));
            if (boardScrollLimit_ > 0) {
                const int bar = sweepScrollHeight(window_);
                board_.bottom = std::max(0L, board_.bottom - bar);
                MoveWindow(boardBar_, 0, board_.bottom, area.right, bar, TRUE);
                SCROLLINFO info{sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS};
                info.nMax = int(std::ceil(size.width)) - 1;
                info.nPage = static_cast<UINT>(area.right);
                info.nPos = std::min(boardScroll_, boardScrollLimit_);
                SetScrollInfo(boardBar_, SB_CTL, &info, TRUE);
                ShowWindow(boardBar_, SW_SHOWNA);
            }
            boardVerticalLimit_ = std::max(0, int(std::ceil(size.height)) - int(board_.bottom));
        }
    }
    boardVertical_ = std::clamp(boardVertical_, 0, boardVerticalLimit_);
    scrollBoard(boardScroll_);
}

void PlotDragToolbar::paint(HDC target) {
    RECT area{}; GetClientRect(window_, &area);
    const auto brush = CreateSolidBrush(theme::background);
    FillRect(target, &area, brush); DeleteObject(brush);
    auto* sweep = canvas_ ? canvas_->shownSweepPlot() : nullptr;
    if (!sweep || sweep->runs().empty() || board_.right - board_.left < 80) return;
    Gdiplus::Graphics g(target);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    auto palette = sweepboard::lightPalette();
    palette.cell = theme::color(theme::panelRaised); palette.frame = theme::color(theme::border);
    palette.ink = theme::color(theme::text); palette.sub = theme::color(theme::muted);
    const float scale = static_cast<float>(GetDpiForWindow(window_)) / 96.0f;
    sweepboard::drawBoard(g, Gdiplus::RectF(static_cast<float>(board_.left), static_cast<float>(board_.top),
                                            static_cast<float>(board_.right - board_.left), static_cast<float>(board_.bottom - board_.top)),
                          sweep->runs(), sweep->jobs(), sweep->runsOpen(), scale, palette, true,
                          static_cast<float>(boardScroll_), static_cast<float>(boardVertical_));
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
    std::optional<std::size_t> card;
    {
        Gdiplus::Graphics graphics(dc);
        card = sweepboard::boardCardAt(graphics, sweep->runs(), sweep->jobs(),
            Gdiplus::PointF(float(local.x - board_.left + boardScroll_),
                            float(local.y - board_.top + boardVertical_)), scale);
    }
    ReleaseDC(window_, dc);
    if (!card) return false;
    const auto selected = sweep->runs()[*card];
    const auto menu = CreatePopupMenu();
    if (!menu) return false;
    const UINT flags = MF_STRING | (boardAction_.valid() ? MF_GRAYED : 0);
    AppendMenuW(menu, flags, pauseSweep, L"Pause sweep");
    AppendMenuW(menu, flags, resumeSweep, L"Resume paused sweep");
    AppendMenuW(menu, flags, prioritizeSweep, L"Prioritize sweep");
    AppendMenuW(menu, flags, deprioritizeSweep, L"Deprioritize sweep");
    AppendMenuW(menu, MF_SEPARATOR, 0, nullptr);
    AppendMenuW(menu, flags, retryBroken, L"Retry failed or quarantined chunks");
    AppendMenuW(menu, flags, recoverRemote, L"Recover stale remote chunks");
    AppendMenuW(menu, flags, chunkDetails, L"Show chunk details");
    const UINT choice = TrackPopupMenu(menu, TPM_RETURNCMD | TPM_NONOTIFY | TPM_RIGHTBUTTON,
        screen.x, screen.y, 0, window_, nullptr);
    DestroyMenu(menu);
    if (!choice || boardAction_.valid()) return true;
    std::packaged_task<std::wstring()> task([database, id = selected.sweepId, choice] {
        return applySweepAction(database, id, choice);
    });
    boardAction_ = task.get_future();
    std::thread(std::move(task)).detach();
    SetTimer(window_, kBoardActionTimer, 120, nullptr);
    return true;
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
        arrange_ = button(kArrangeId, L"Move plots", true);
        pan_ = button(kPanId, L"Pan curves", false);
        dimensionless_ = button(kDimensionlessId, L"Dimensionless", true, false);
        dimensional_ = button(kDimensionalId, L"Dimensional", false, false);
        realImaginary_ = button(5,L"Real / Imaginary",true,false);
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
        if (!arrange_ || !pan_ || !dimensionless_ || !dimensional_) return -1;
        updateCoordinates();
        setMode(canvas_->backgroundDragMode());
        return 0;
    }
    if (messageValue == WM_COMMAND && HIWORD(wparam) == BN_CLICKED) {
        if (LOWORD(wparam) == kArrangeId) setMode(PlotBackgroundDragMode::rearrange_panels);
        if (LOWORD(wparam) == kPanId) setMode(PlotBackgroundDragMode::pan_curves);
        if (LOWORD(wparam) == kDimensionalId) canvas_->setDisplayCoordinates("dimensional");
        if (LOWORD(wparam) == kDimensionlessId) canvas_->setDisplayCoordinates("dimensionless");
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
            const auto details = boardAction_.get();
            if (!details.empty()) MessageBoxW(window_, details.c_str(), L"Sweep jobs", MB_OK | MB_ICONINFORMATION);
        }
        return 0;
    }
    if (messageValue == WM_DESTROY) {
        KillTimer(window_, kFrameTimer);
        KillTimer(window_, kBoardActionTimer);
    }
    if (messageValue == WM_CONTEXTMENU && showJobMenu({GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)})) return 0;
    if (messageValue == WM_SIZE) { layout(); return 0; }
    if (messageValue == WM_LBUTTONDOWN) {
        const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        auto* sweep = canvas_->shownSweepPlot();
        if (PtInRect(&board_, point) && sweep && !sweep->runs().empty()) {
            if (!sweep->runsOpen() || point.y < theme::scalePixels(window_, 15)) {
                canvas_->toggleSweepBoard();
                layout();
                PostMessageW(GetParent(window_), kSweepBoardLayoutMessage, 0, 0);
            } else if (boardScrollLimit_ > 0) {
                boardDragging_ = true;
                boardDragX_ = point.x;
                boardDragScroll_ = boardScroll_;
                SetCapture(window_);
            }
        }
        return 0;
    }
    if (messageValue == WM_MOUSEMOVE && boardDragging_) {
        scrollBoard(boardDragScroll_ + boardDragX_ - GET_X_LPARAM(lparam));
        return 0;
    }
    if (messageValue == WM_LBUTTONUP && boardDragging_) {
        boardDragging_ = false;
        if (GetCapture() == window_) ReleaseCapture();
        return 0;
    }
    if (messageValue == WM_CAPTURECHANGED) boardDragging_ = false;
    if ((messageValue == WM_MOUSEWHEEL || messageValue == WM_MOUSEHWHEEL) && (boardScrollLimit_ || boardVerticalLimit_)) {
        const int delta = GET_WHEEL_DELTA_WPARAM(wparam) * theme::scalePixels(window_, 96) / WHEEL_DELTA;
        if (messageValue == WM_MOUSEWHEEL && boardVerticalLimit_ && !(GET_KEYSTATE_WPARAM(wparam) & MK_SHIFT)) {
            boardVertical_ = std::clamp(boardVertical_ - delta, 0, boardVerticalLimit_);
            InvalidateRect(window_, &board_, FALSE);
        } else scrollBoard(boardScroll_ + (messageValue == WM_MOUSEHWHEEL ? delta : -delta));
        return 0;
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
