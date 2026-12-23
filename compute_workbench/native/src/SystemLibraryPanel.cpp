#include "SystemLibraryPanel.hpp"

#include "SystemLibraryEntries.hpp"
#include "SystemLibraryIcons.hpp"
#include "SystemLibraryLayout.hpp"
#include "SystemLibraryDetails.hpp"
#include "dynsyslab_compute/PanelCommon.hpp"

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <windowsx.h>
#include <string_view>
#include <utility>

#ifdef _MSC_VER
#pragma comment(linker, R"(/manifestdependency:"type='win32' name='Microsoft.Windows.Common-Controls' version='6.0.0.0' processorArchitecture='*' publicKeyToken='6595b64144ccf1df' language='*'")")
#endif

namespace dsl::compute {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabSystemLibrary";
constexpr wchar_t kViewportClass[] = L"DynSysLabSystemLibraryViewport";
constexpr int kArtWidth = 176;
constexpr int kArtHeight = 106;
constexpr int kCellWidth = kArtWidth + 28, kCellHeight = kArtHeight + 68;
constexpr int kInset = 14;   // of the first card and of the section titles
constexpr UINT_PTR kPreviewSlide = 1, kPreviewWait = 2;
constexpr ULONGLONG kSlideMs = 135;
constexpr WORD kFromKeyboard = 1;   // of WM_COMMAND, as for an accelerator
constexpr COLORREF kGridFill = RGB(235, 242, 247);
constexpr COLORREF kCardFill = RGB(255, 255, 255);
constexpr COLORREF kCardOutline = RGB(190, 205, 217);
constexpr COLORREF kSectionRule = RGB(150, 174, 192);
constexpr COLORREF kSelectedFill = RGB(229, 245, 249);
constexpr COLORREF kSelectedOutline = RGB(17, 117, 131);

int sectionOf(const SystemDefinition& system) {
    return static_cast<int>(systemLibrarySectionOf(system.name, system.family));
}

std::wstring description(const SystemDefinition& system) {
    if (!system.description.empty()) return dsl::wide(system.description);
    std::wstring detail = dsl::wide(system.label) + L" · "
        + dsl::wide(system.family) + L" · " + std::to_wstring(system.stateDimension)
        + (system.stateDimension == 1 ? L" state variable" : L" state variables");
    for (const auto& preset : system.presets)
        if (!preset.description.empty()) return detail + L"\r\n" + dsl::wide(preset.description);
    return detail;
}

struct State {
    HWND window{}, viewport{}, grid{}, cancel{};
    HIMAGELIST images{};
    SystemLibraryDetails details;
    const dsl::theme::Fonts& fonts;
    std::function<void(std::string)> onChoose;
    std::function<void()> onCancel;
    std::vector<SystemDefinition> systems;
    bool canCancel{}, selectionPending{};
    int previewIndex = -1;
    bool clicking{};             // while the browser handles a press of the button
    RECT divider{};              // between the browser and the description; dragged to share out the height
    int grab = -1;               // where the divider is held, from its top
    int pressed{};               // where it was taken, to tell a click from a drag
    bool raised{}, dragged{};    // whether the description is up; folded, its divider stays at the bottom
    double open{};               // how far the description has come up
    SystemLibraryPlacement placement;
    std::vector<RECT> art;       // each system's picture, by its index
    int scroll{}, page{}, placedWidth{};
    ULONGLONG slideStarted{};
    State(HWND owner, const dsl::theme::Fonts& sharedFonts,
        const std::function<void(std::string)>& choose, const std::function<void()>& dismiss)
        : window(owner), fonts(sharedFonts), onChoose(choose), onCancel(dismiss) {}
    ~State() { if (images) ImageList_Destroy(images); }
};

State* value(HWND window) {
    return reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA));
}

// The grid shows the whole library at its full height; the viewport around it scrolls.
void scrollTo(State& state, int y) {
    state.scroll = std::clamp(y, 0, std::max(0, state.placement.height - state.page));
    const SCROLLINFO info{sizeof(info), SIF_PAGE | SIF_RANGE | SIF_POS | SIF_DISABLENOSCROLL, 0,
        std::max(0, state.placement.height - 1), static_cast<UINT>(std::max(1, state.page)), state.scroll, 0};
    SetScrollInfo(state.viewport, SB_VERT, &info, TRUE);
    SetWindowPos(state.grid, nullptr, 0, -state.scroll, 0, 0, SWP_NOSIZE | SWP_NOZORDER | SWP_NOACTIVATE);
}

RECT cardOf(const State& state, int index) {
    if (index < 0 || static_cast<std::size_t>(index) >= state.art.size()) return {};
    const auto px = [&](int size) { return scalePixels(state.window, size); };
    const RECT& art = state.art[static_cast<std::size_t>(index)];
    return {art.left - px(6), art.top - px(6), art.right + px(6), art.bottom + px(49)};
}

// The list repaints an item's picture and the first lines of its name when its state changes; the card reaches further.
void repaintCard(const State& state, int index) {
    if (const RECT card = cardOf(state, index); !IsRectEmpty(&card)) InvalidateRect(state.grid, &card, FALSE);
}

void reveal(State& state, int index) {
    const RECT card = cardOf(state, index);
    if (IsRectEmpty(&card) || state.page <= 0) return;
    const int margin = scalePixels(state.window, 8);
    if (card.top - margin < state.scroll) {
        // The first row of a section comes with the section's title.
        const auto& headers = state.placement.headers;
        const auto header = std::find_if(headers.rbegin(), headers.rend(), [&](const auto& h) { return h.y < card.top; });
        const bool titled = header != headers.rend() && card.top - header->y < state.page / 3;
        scrollTo(state, titled ? header->y : card.top - margin);
    } else if (card.bottom + margin > state.scroll + state.page) scrollTo(state, card.bottom + margin - state.page);
}

std::vector<SystemLibrarySectionCards> librarySections(const std::vector<SystemDefinition>& systems) {
    std::vector<SystemLibrarySectionCards> sections;
    std::string family;
    // The library's data is read once for the layout: each system's section and place.
    std::vector<int> placeOf(systems.size());
    std::vector<std::size_t> ranks(systems.size());
    for (std::size_t k = 0; k < systems.size(); ++k) { placeOf[k] = sectionOf(systems[k]); ranks[k] = systemLibraryRank(systems[k].name); }
    const auto rank = [&](int index) { return ranks[static_cast<std::size_t>(index)]; };
    const auto all = systemLibrarySections();
    for (std::size_t s = 0; s < all.size(); ++s) {
        const auto& section = all[s];
        SystemLibraryBlock block{section.title, {}};
        for (std::size_t k = 0; k < systems.size(); ++k)
            if (placeOf[k] == static_cast<int>(s)) block.items.push_back(static_cast<int>(k));
        if (block.items.empty()) continue;
        std::stable_sort(block.items.begin(), block.items.end(), [&](int a, int b) { return rank(a) < rank(b); });
        if (sections.empty() || section.family != family) sections.push_back({section.familyTitle, {}});
        family = section.family;
        sections.back().blocks.push_back(std::move(block));
    }
    return sections;
}

void placeCards(State& state) {
    RECT view{}; GetWindowRect(state.viewport, &view);
    const auto px = [&](int size) { return scalePixels(state.window, size); };
    const int width = std::max(1, static_cast<int>(view.right - view.left)
        - GetSystemMetricsForDpi(SM_CXVSCROLL, GetDpiForWindow(state.window)));
    state.page = view.bottom - view.top;
    if (width != state.placedWidth) {
        state.placedWidth = width;
        SystemLibraryMetrics metrics;
        metrics.width = width - 2 * px(kInset);
        metrics.cellWidth = px(kCellWidth); metrics.cellHeight = px(kCellHeight);
        metrics.blockGap = px(20); metrics.bandGap = px(6); metrics.sectionGap = px(10); metrics.headerHeight = px(36);
        const HDC dc = GetDC(state.window);
        const auto old = SelectObject(dc, state.fonts.body);
        metrics.captionHeight = [&](const std::wstring& text, int across) {
            RECT area{0, 0, across - px(kCellWidth - kArtWidth), 0};
            DrawTextW(dc, text.c_str(), -1, &area, DT_CALCRECT | DT_WORDBREAK | DT_NOPREFIX);
            return static_cast<int>(area.bottom) + px(10);
        };
        state.placement = placeSystemLibrary(librarySections(state.systems), metrics);
        SelectObject(dc, old);
        ReleaseDC(state.window, dc);
        state.art.assign(state.systems.size(), RECT{});
        for (const auto& cell : state.placement.cells) {
            const int x = px(kInset) + cell.x + px(6), y = cell.y + px(8);
            state.art[static_cast<std::size_t>(cell.item)] = {x, y, x + px(kArtWidth), y + px(kArtHeight)};
            ListView_SetItemPosition32(state.grid, cell.item, x, y);
        }
        InvalidateRect(state.grid, nullptr, FALSE);
    }
    SetWindowPos(state.grid, nullptr, 0, -state.scroll, width, std::max(state.page, state.placement.height), SWP_NOZORDER | SWP_NOACTIVATE);
    scrollTo(state, state.scroll);
}

int detailHeight = 0;   // of the description, at 100% scale, as last dragged; 0: not dragged yet

// The description of the selected system comes up from the bottom, and the browser above it gets shorter.
void layout(State& state) {
    RECT area{}; GetClientRect(state.window, &area);
    const auto px = [&](int width) { return scalePixels(state.window, width); };
    const int padding = px(8), buttonHeight = px(30), top = padding;
    const int width = std::max(0, static_cast<int>(area.right) - 2 * padding);
    const int bottom = std::max(top, static_cast<int>(area.bottom) - padding);
    int browserBottom = state.canCancel ? bottom - buttonHeight - px(8) : bottom;
    if (state.previewIndex >= 0) {
        const int available = std::max(0, browserBottom - top);
        const int gap = px(14), least = std::min(px(90), available / 2);
        // One row of cards always stays in sight; unless it was dragged smaller, the description takes the rest.
        const int most = std::max(least, available - gap - px(kArtHeight + 71));
        const int height = detailHeight ? std::clamp(px(detailHeight), least, most) : most;
        const int shown = static_cast<int>(height * state.open);
        MoveWindow(state.details.window(), padding, browserBottom - shown, width, shown, TRUE);
        state.details.layout(std::max(0, width - 2), std::max(0, height - 2));   // inside its border
        const int edge = browserBottom - shown;
        browserBottom = edge - gap;
        const RECT divider{padding, browserBottom, padding + width, edge};
        if (!EqualRect(&divider, &state.divider)) {
            InvalidateRect(state.window, &state.divider, TRUE);
            state.divider = divider;
            InvalidateRect(state.window, &state.divider, TRUE);
        }
    } else state.divider = {};
    MoveWindow(state.viewport, padding, top, width, std::max(0, browserBottom - top), TRUE);
    placeCards(state);
    MoveWindow(state.cancel, padding, bottom - buttonHeight, px(99), buttonHeight, TRUE);
}

// Brings the description up, or folds it down to its divider.
void raise(State& state, bool up, bool animate) {
    if (up == state.raised && !(up && state.open < 1)) { layout(state); return; }
    state.raised = up;
    if (!up && GetFocus() && IsChild(state.details.window(), GetFocus())) SetFocus(state.grid);
    if (!animate) state.open = up ? 1 : 0;
    layout(state);
    if (up) reveal(state, state.previewIndex);
    if (animate) {
        state.slideStarted = GetTickCount64();
        SetTimer(state.window, kPreviewSlide, 16, nullptr);
    } else KillTimer(state.window, kPreviewSlide);
    if (up || !animate) ShowWindow(state.details.window(), up ? SW_SHOWNA : SW_HIDE);
    InvalidateRect(state.window, &state.divider, TRUE);
}

void syncSelection(State& state, bool animate) {
    const auto prior = state.previewIndex;
    const auto selected = ListView_GetNextItem(state.grid, -1, LVNI_SELECTED);
    if (selected == prior) return;
    const auto started = std::chrono::steady_clock::now();
    state.previewIndex = selected;
    if (selected >= 0) {
        state.details.select(state.systems.at(static_cast<std::size_t>(selected)));
        raise(state, true, animate);
    } else {
        raise(state, false, false);
    }
    InvalidateRect(state.grid, nullptr, FALSE);
    if (GetEnvironmentVariableW(L"DYNSYSLAB_PROFILE_SYSTEM_LIBRARY", nullptr, 0)) {
        const auto ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started);
        std::fprintf(stderr, "System library selection %.2f ms (%s)\n", ms.count(),
            selected < 0 ? "close preview" : prior < 0 ? "open preview and reflow" : "update preview");
    }
}

HWND action(State& state, int id, const wchar_t* text, DWORD style) {
    HWND button = CreateWindowExW(0, L"BUTTON", text, WS_CHILD | WS_VISIBLE | WS_TABSTOP | style,
        0, 0, 0, 0, state.window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)),
        GetModuleHandleW(nullptr), nullptr);
    dsl::theme::styleControl(button, state.fonts.body);
    return button;
}

// The grid's window onto the library: it scrolls, and passes the grid's notifications on to the panel.
LRESULT CALLBACK viewportProcedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = value(GetParent(window));
    if (message == WM_NOTIFY || message == WM_COMMAND) return SendMessageW(GetParent(window), message, wparam, lparam);
    if (state && message == WM_MOUSEWHEEL) {
        UINT lines = 3;
        SystemParametersInfoW(SPI_GETWHEELSCROLLLINES, 0, &lines, 0);
        const int step = lines == WHEEL_PAGESCROLL ? state->page : static_cast<int>(lines) * scalePixels(window, 32);
        scrollTo(*state, state->scroll - MulDiv(GET_WHEEL_DELTA_WPARAM(wparam), step, WHEEL_DELTA));
        return 0;
    }
    if (state && message == WM_VSCROLL) {
        SCROLLINFO info{sizeof(info), SIF_TRACKPOS, 0, 0, 0, 0, 0};
        GetScrollInfo(window, SB_VERT, &info);
        const int line = scalePixels(window, 48);
        switch (LOWORD(wparam)) {
        case SB_LINEUP: scrollTo(*state, state->scroll - line); break;
        case SB_LINEDOWN: scrollTo(*state, state->scroll + line); break;
        case SB_PAGEUP: scrollTo(*state, state->scroll - state->page); break;
        case SB_PAGEDOWN: scrollTo(*state, state->scroll + state->page); break;
        case SB_TOP: scrollTo(*state, 0); break;
        case SB_BOTTOM: scrollTo(*state, state->placement.height); break;
        case SB_THUMBTRACK: case SB_THUMBPOSITION: scrollTo(*state, info.nTrackPos); break;
        default: break;
        }
        return 0;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

LRESULT CALLBACK libraryKeys(HWND window, UINT message, WPARAM wparam, LPARAM lparam,
    UINT_PTR, DWORD_PTR reference) {
    auto& state = *reinterpret_cast<State*>(reference);
    if (message == WM_MOUSEWHEEL) return SendMessageW(state.viewport, message, wparam, lparam);
    if (message == WM_KEYDOWN && (wparam == VK_PRIOR || wparam == VK_NEXT)) {
        scrollTo(state, state.scroll + (wparam == VK_NEXT ? state.page : -state.page));
        return 0;
    }
    // Native hit testing only covers the image and its text. Extend it to the
    // entire painted card, including the whitespace around the caption.
    if (message == WM_LBUTTONDBLCLK && ListView_GetNextItem(window, -1, LVNI_SELECTED) >= 0) {
        SendMessageW(state.window, WM_COMMAND, MAKEWPARAM(IDOK, BN_CLICKED), 0);
        return 0;
    }
    if (message == WM_LBUTTONDOWN && !state.clicking) {
        state.clicking = true;
        const auto result = libraryKeys(window, message, wparam, lparam, 0, reference);
        state.clicking = false;
        if (!state.raised && state.previewIndex >= 0 && ListView_GetNextItem(window, -1, LVNI_SELECTED) == state.previewIndex) {
            state.selectionPending = true;
            SetTimer(state.window, kPreviewWait, GetDoubleClickTime() + 20, nullptr);
        }
        return result;
    }
    if (message == WM_LBUTTONDOWN || message == WM_LBUTTONDBLCLK) {
        const POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        LVHITTESTINFO hit{};
        hit.pt = point;
        if (ListView_HitTest(window, &hit) < 0) {
            const auto count = ListView_GetItemCount(window);
            for (int item = 0; item < count; ++item) {
                const auto card = cardOf(state, item);
                if (!PtInRect(&card, point)) continue;
                SetFocus(window);
                ListView_SetItemState(window, item, LVIS_SELECTED | LVIS_FOCUSED, LVIS_SELECTED | LVIS_FOCUSED);
                if (message == WM_LBUTTONDBLCLK)
                    SendMessageW(state.window, WM_COMMAND, MAKEWPARAM(IDOK, BN_CLICKED), 0);
                return 0;
            }
        }
    }
    if (message == WM_KEYDOWN && (wparam == VK_RETURN || wparam == VK_ESCAPE)) {
        SendMessageW(state.window, WM_COMMAND, MAKEWPARAM(wparam == VK_RETURN ? IDOK : IDCANCEL, kFromKeyboard), 0);
        return 0;
    }
    return DefSubclassProc(window, message, wparam, lparam);
}

bool createChildren(State& state) {
    state.viewport = CreateWindowExW(WS_EX_CONTROLPARENT, kViewportClass, L"", WS_CHILD | WS_VISIBLE | WS_CLIPCHILDREN | WS_VSCROLL,
        0, 0, 0, 0, state.window, nullptr, GetModuleHandleW(nullptr), nullptr);
    if (!state.viewport) return false;
    state.grid = CreateWindowExW(0, WC_LISTVIEWW, L"Systems",
        WS_CHILD | WS_VISIBLE | WS_TABSTOP | LVS_ICON | LVS_SINGLESEL | LVS_SHOWSELALWAYS
            | LVS_NOSCROLL | LVS_SHAREIMAGELISTS,
        0, 0, 0, 0, state.viewport, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSystemLibraryGridId)),
        GetModuleHandleW(nullptr), nullptr);
    state.cancel = action(state, IDCANCEL, L"Cancel", BS_PUSHBUTTON);
    if (!state.grid || !state.cancel || !state.details.create(state.window, state.fonts))
        return false;
    dsl::theme::styleControl(state.grid, state.fonts.body);
    SetWindowSubclass(state.grid, libraryKeys, 1, reinterpret_cast<DWORD_PTR>(&state));
    ListView_SetExtendedListViewStyle(state.grid, LVS_EX_DOUBLEBUFFER | LVS_EX_INFOTIP);
    ListView_SetBkColor(state.grid, kGridFill);
    ListView_SetTextColor(state.grid, dsl::theme::text);
    ListView_SetTextBkColor(state.grid, dsl::theme::panelRaised);
    const HWND tooltip = ListView_GetToolTips(state.grid);
    if (tooltip) SendMessageW(tooltip, TTM_SETMAXTIPWIDTH, 0, scalePixels(state.window, 385));
    ListView_SetIconSpacing(state.grid, scalePixels(state.window, kCellWidth),
        scalePixels(state.window, kCellHeight));
    ShowWindow(state.cancel, SW_HIDE);
    return true;
}

void drawCard(const State& state, HDC dc, int index) {
    const RECT card = cardOf(state, index);
    if (IsRectEmpty(&card)) return;
    const RECT& art = state.art[static_cast<std::size_t>(index)];
    if (!RectVisible(dc, &card)) return;
    const auto px = [&](int n) { return scalePixels(state.grid, n); };
    const auto flags = ListView_GetItemState(state.grid, index, LVIS_SELECTED | LVIS_FOCUSED);
    const bool selected = (flags & LVIS_SELECTED) != 0;
    const bool focused = (flags & LVIS_FOCUSED) && GetFocus() == state.grid;
    const int saved = SaveDC(dc);
    const auto brush = static_cast<HBRUSH>(GetStockObject(DC_BRUSH));
    SetDCBrushColor(dc, selected ? kSelectedFill : kCardFill);
    FillRect(dc, &card, brush);
    SetDCBrushColor(dc, selected ? kSelectedOutline : kCardOutline);
    FrameRect(dc, &card, brush);
    if (focused && (SendMessageW(state.grid, WM_QUERYUISTATE, 0, 0) & UISF_HIDEFOCUS) == 0) {
        RECT focus = card;
        InflateRect(&focus, -px(3), -px(3));
        DrawFocusRect(dc, &focus);
    }
    ImageList_Draw(state.images, index, dc, art.left, art.top, ILD_TRANSPARENT);
    RECT label{art.left + px(5), art.bottom + px(6), art.right - px(5), card.bottom - px(5)};
    SelectObject(dc, state.fonts.body);
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, dsl::theme::text);
    const auto name = dsl::wide(state.systems[static_cast<std::size_t>(index)].label);
    DrawTextW(dc, name.c_str(), -1, &label, DT_CENTER | DT_TOP | DT_WORDBREAK | DT_END_ELLIPSIS | DT_NOPREFIX);
    RestoreDC(dc, saved);
}

// The sections' titles on their rules, the classes' titles, and the lines between the classes.
void drawSections(const State& state, HDC dc) {
    const auto px = [&](int n) { return scalePixels(state.grid, n); };
    const int saved = SaveDC(dc), inset = px(kInset), hair = std::max(1, px(1));
    const auto brush = static_cast<HBRUSH>(GetStockObject(DC_BRUSH));
    SetBkMode(dc, TRANSPARENT);
    SelectObject(dc, state.fonts.heading);
    SetTextColor(dc, kSelectedOutline);
    SetDCBrushColor(dc, kSectionRule);
    for (const auto& header : state.placement.headers) {
        RECT text{inset, header.y, inset + header.width, header.y + header.height - px(4)}, size = text;
        DrawTextW(dc, header.text.c_str(), -1, &size, DT_CALCRECT | DT_SINGLELINE | DT_NOPREFIX);
        DrawTextW(dc, header.text.c_str(), -1, &text, DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS | DT_NOPREFIX);
        const int middle = (text.top + text.bottom) / 2;
        const RECT rule{size.right + px(12), middle, inset + header.width, middle + hair};
        if (rule.right > rule.left) FillRect(dc, &rule, brush);
    }
    SelectObject(dc, state.fonts.body);
    SetTextColor(dc, dsl::theme::muted);
    for (const auto& caption : state.placement.captions) {
        RECT text{inset + caption.x, caption.y, inset + caption.x + caption.width - px(kCellWidth - kArtWidth), caption.y + caption.height};
        DrawTextW(dc, caption.text.c_str(), -1, &text, DT_WORDBREAK | DT_NOPREFIX);
    }
    for (const auto& line : state.placement.separators) {
        const int x = inset + line.x - px(8);   // the cell's spare width is on its right
        const RECT bar{x, line.top, x + hair, line.bottom - px(6)};
        FillRect(dc, &bar, brush);
    }
    RestoreDC(dc, saved);
}

LRESULT drawGrid(const State& state, const NMLVCUSTOMDRAW& event) {
    const auto& draw = event.nmcd;
    if (draw.dwDrawStage == CDDS_PREPAINT) return CDRF_NOTIFYITEMDRAW | CDRF_NOTIFYPOSTPAINT;
    // Post-paint is outside the native image-and-label clipping rectangle.
    if (draw.dwDrawStage == CDDS_POSTPAINT) {
        drawSections(state, draw.hdc);
        for (int index = 0; index < static_cast<int>(state.systems.size()); ++index)
            drawCard(state, draw.hdc, index);
    }
    if (draw.dwDrawStage == CDDS_ITEMPREPAINT && event.dwItemType == LVCDI_ITEM)
        return CDRF_SKIPDEFAULT;
    return CDRF_DODEFAULT;
}

// A line with a pull-tab in its middle: a drag sizes the description, a click folds it or brings it back.
void drawDivider(const State& state, HDC dc) {
    if (IsRectEmpty(&state.divider)) return;
    const auto px = [&](int size) { return scalePixels(state.window, size); };
    const auto fill = [&](const RECT& area, COLORREF color) {
        SetDCBrushColor(dc, color);
        FillRect(dc, &area, static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
    };
    const RECT& r = state.divider;
    const int y = (r.top + r.bottom) / 2, x = (r.left + r.right) / 2;
    const bool held = state.grab >= 0;
    fill({r.left, y - 1, r.right, y + 1}, held ? dsl::theme::accent : dsl::theme::border);
    fill({x - px(28), y - px(5), x + px(28), y + px(5)}, held ? dsl::theme::accent : dsl::theme::muted);
    const int wide = px(4), high = px(2) * (state.raised ? 1 : -1);   // a chevron: down folds the description, up brings it back
    const HGDIOBJ pen = SelectObject(dc, CreatePen(PS_SOLID, std::max(1, px(1)), RGB(255, 255, 255)));
    const POINT arrow[]{{x - wide, y - high}, {x, y + high}, {x + wide + 1, y - high - (high > 0 ? 1 : -1)}};
    Polyline(dc, arrow, 3);
    DeleteObject(SelectObject(dc, pen));
}

void accept(State& state, int index) {
    KillTimer(state.window, kPreviewWait);
    if (index >= 0 && static_cast<std::size_t>(index) < state.systems.size())
        state.onChoose(state.systems[static_cast<std::size_t>(index)].name);
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = value(window);
    if (message == WM_NCCREATE) {
        const auto& initial = *static_cast<const State*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        state = new State(window, initial.fonts, initial.onChoose, initial.onCancel);
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    }
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    if (message == WM_CREATE) return createChildren(*state) ? 0 : -1;
    if (message == WM_NCDESTROY) {
        SetWindowLongPtrW(window, GWLP_USERDATA, 0);
        delete state;
        return DefWindowProcW(window, message, wparam, lparam);
    }
    if (message == WM_SIZE && state->grid) { layout(*state); return 0; }
    if (message == WM_ERASEBKGND || message == WM_PRINTCLIENT) {
        const auto result = DefWindowProcW(window, WM_ERASEBKGND, wparam, 0);
        drawDivider(*state, reinterpret_cast<HDC>(wparam));
        return result;
    }
    if (message == WM_SETCURSOR && LOWORD(lparam) == HTCLIENT) {
        POINT at{};
        GetCursorPos(&at);
        ScreenToClient(window, &at);
        if (state->grab >= 0 || PtInRect(&state->divider, at)) { SetCursor(LoadCursorW(nullptr, IDC_SIZENS)); return TRUE; }
    }
    if (message == WM_LBUTTONDOWN) {
        const POINT at{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (PtInRect(&state->divider, at)) {
            state->grab = at.y - state->divider.top;
            state->pressed = at.y;
            state->dragged = false;
            SetCapture(window);
            InvalidateRect(window, &state->divider, TRUE);
        }
        return 0;
    }
    if (message == WM_MOUSEMOVE && state->grab >= 0) {
        if (!state->dragged && std::abs(GET_Y_LPARAM(lparam) - state->pressed) < GetSystemMetrics(SM_CYDRAG)) return 0;
        state->dragged = true;
        RECT details{};
        GetWindowRect(state->details.window(), &details);
        MapWindowPoints(HWND_DESKTOP, window, reinterpret_cast<POINT*>(&details), 2);
        if (!state->raised || state->open < 1) raise(*state, true, false);   // pulled up from the bottom
        const int edge = GET_Y_LPARAM(lparam) - state->grab + static_cast<int>(state->divider.bottom - state->divider.top);
        detailHeight = std::max(1, MulDiv(details.bottom - edge, 96, static_cast<int>(GetDpiForWindow(window))));
        layout(*state);
        return 0;
    }
    if (message == WM_LBUTTONUP && state->grab >= 0) {
        const bool click = !state->dragged;
        ReleaseCapture();
        if (click) raise(*state, !state->raised, IsWindowVisible(window) != FALSE);
        return 0;
    }
    if (message == WM_CAPTURECHANGED && state->grab >= 0) {
        state->grab = -1;
        InvalidateRect(window, &state->divider, TRUE);
        reveal(*state, state->previewIndex);
        return 0;
    }
    if (message == kSystemLibrarySelectionChanged) {
        if (std::exchange(state->selectionPending, false)) syncSelection(*state, IsWindowVisible(window) != FALSE);
        return 0;
    }
    if (message == WM_TIMER && wparam == kPreviewWait) {
        KillTimer(window, kPreviewWait);
        if (!std::exchange(state->selectionPending, false) || !IsWindowVisible(window)) return 0;
        syncSelection(*state, true);
        if (state->previewIndex >= 0 && !state->raised) raise(*state, true, true);   // a click on the system whose description is folded
        reveal(*state, state->previewIndex);
        return 0;
    }
    if (message == WM_TIMER && wparam == kPreviewSlide) {
        const double t = std::min(1.0, double(GetTickCount64() - state->slideStarted) / kSlideMs);
        const double eased = 1.0 - (1.0 - t) * (1.0 - t);
        state->open = state->raised ? eased : 1.0 - eased;
        layout(*state);
        reveal(*state, state->previewIndex);   // the chosen card stays in sight as the browser gets shorter
        if (t == 1.0) {
            KillTimer(window, kPreviewSlide);
            if (!state->raised) ShowWindow(state->details.window(), SW_HIDE);
        }
        return 0;
    }
    if (message == WM_COMMAND && LOWORD(wparam) == IDCANCEL) {
        if (HIWORD(wparam) == kFromKeyboard && state->raised) raise(*state, false, true);   // Esc folds the description first
        else if (state->canCancel) state->onCancel();
        return 0;
    }
    if (message == WM_COMMAND && LOWORD(wparam) == IDOK) {
        accept(*state, ListView_GetNextItem(state->grid, -1, LVNI_SELECTED));
        return 0;
    }
    if (message == WM_NOTIFY) {
        const auto* header = reinterpret_cast<NMHDR*>(lparam);
        if (header && header->hwndFrom == state->grid) {
            if (header->code == NM_CUSTOMDRAW)
                return drawGrid(*state, *reinterpret_cast<const NMLVCUSTOMDRAW*>(lparam));
            if (header->code == NM_DBLCLK) {
                accept(*state, reinterpret_cast<NMITEMACTIVATE*>(lparam)->iItem);
                return 0;
            }
            if (header->code == NM_RETURN) {
                accept(*state, ListView_GetNextItem(state->grid, -1, LVNI_SELECTED));
                return 0;
            }
            if (header->code == NM_SETFOCUS || header->code == NM_KILLFOCUS)
                repaintCard(*state, ListView_GetNextItem(state->grid, -1, LVNI_FOCUSED));
            if (header->code == LVN_ITEMCHANGED) {
                const auto& change = *reinterpret_cast<const NMLISTVIEW*>(lparam);
                if (change.uChanged & LVIF_STATE) repaintCard(*state, change.iItem);
                if ((change.uChanged & LVIF_STATE) && (change.uNewState & ~change.uOldState & LVIS_FOCUSED) && !state->clicking) reveal(*state, change.iItem);
                if ((change.uChanged & LVIF_STATE) && ((change.uOldState ^ change.uNewState) & LVIS_SELECTED)) {
                    // A click waits with the description until it cannot become a double click.
                    const bool pending = std::exchange(state->selectionPending, true);
                    if (state->clicking) SetTimer(window, kPreviewWait, GetDoubleClickTime() + 20, nullptr);
                    else if (!pending)
                        PostMessageW(window, kSystemLibrarySelectionChanged, 0, 0);
                }
                return 0;
            }
            if (header->code == LVN_GETINFOTIPW) {
                auto& tip = *reinterpret_cast<NMLVGETINFOTIPW*>(lparam);
                if (tip.cchTextMax > 0 && tip.iItem >= 0
                    && static_cast<std::size_t>(tip.iItem) < state->systems.size()) {
                    const auto detail = description(state->systems[static_cast<std::size_t>(tip.iItem)]);
                    lstrcpynW(tip.pszText, detail.c_str(), tip.cchTextMax);
                }
                return 0;
            }
        }
    }
    if (message == WM_CTLCOLORSTATIC) {
        static HBRUSH brush = CreateSolidBrush(dsl::theme::background);
        HDC dc = reinterpret_cast<HDC>(wparam);
        SetBkColor(dc, dsl::theme::background);
        SetTextColor(dc, dsl::theme::text);
        return reinterpret_cast<LRESULT>(brush);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace

HWND createSystemLibraryPanel(HWND owner, const dsl::theme::Fonts& fonts,
    std::function<void(std::string)> choose, std::function<void()> cancel) {
    const INITCOMMONCONTROLSEX controls{sizeof(INITCOMMONCONTROLSEX), ICC_LISTVIEW_CLASSES};
    if (!InitCommonControlsEx(&controls)) return nullptr;
    const HINSTANCE module = GetModuleHandleW(nullptr);
    WNDCLASSEXW type{sizeof(type)};
    type.lpfnWndProc = procedure;
    type.hInstance = module;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    static HBRUSH background = CreateSolidBrush(dsl::theme::background);
    type.hbrBackground = background;
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return nullptr;
    type.lpfnWndProc = viewportProcedure;
    type.hbrBackground = nullptr;   // the grid covers it
    type.lpszClassName = kViewportClass;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return nullptr;
    State initial(nullptr, fonts, choose, cancel);
    return CreateWindowExW(WS_EX_CONTROLPARENT, kClassName, L"System library",
        WS_CHILD | WS_CLIPCHILDREN, 0, 0, 0, 0, owner,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSolverLibraryId)), module, &initial);
}

void updateSystemLibrary(HWND pane, const std::vector<SystemDefinition>& systems) {
    auto* state = value(pane);
    if (!state) return;
    const auto same = [](const auto& previous, const auto& current) {
        return previous.name == current.name && previous.label == current.label
            && previous.family == current.family && description(previous) == description(current);
    };
    if (std::equal(state->systems.begin(), state->systems.end(), systems.begin(), systems.end(), same))
        return;
    const int prior = ListView_GetNextItem(state->grid, -1, LVNI_SELECTED);
    const std::string identifier = prior >= 0 ? state->systems.at(static_cast<std::size_t>(prior)).name : std::string{};
    SendMessageW(state->grid, WM_SETREDRAW, FALSE, 0);
    ListView_DeleteAllItems(state->grid);
    syncSelection(*state, false);
    state->systems = systems;
    state->placedWidth = state->scroll = 0;
    const auto images = createSystemLibraryIcons(pane, scalePixels(pane, kArtWidth),
        scalePixels(pane, kArtHeight), systems);
    ListView_SetImageList(state->grid, images, LVSIL_NORMAL);
    if (state->images) ImageList_Destroy(state->images);
    state->images = images;
    for (std::size_t index = 0; index < systems.size(); ++index) {
        auto label = dsl::wide(systems[index].label);
        LVITEMW item{};
        item.mask = LVIF_TEXT | LVIF_IMAGE;
        item.iItem = static_cast<int>(index);
        item.pszText = label.data();
        item.iImage = item.iItem;
        ListView_InsertItem(state->grid, &item);
    }
    selectInSystemLibrary(pane, identifier, state->canCancel);
    SendMessageW(state->grid, WM_SETREDRAW, TRUE, 0);
    InvalidateRect(state->grid, nullptr, FALSE);
}

void selectInSystemLibrary(HWND pane, const std::string& identifier, bool canCancel) {
    auto* state = value(pane);
    if (!state) return;
    state->canCancel = canCancel;
    const auto found = std::find_if(state->systems.begin(), state->systems.end(),
        [&](const auto& system) { return system.name == identifier; });
    ListView_SetItemState(state->grid, -1, 0, LVIS_SELECTED | LVIS_FOCUSED);
    const auto count = static_cast<int>(state->systems.size());
    if (found != state->systems.end()) {
        const auto row = static_cast<int>(found - state->systems.begin());
        ListView_SetItemState(state->grid, row, LVIS_SELECTED | LVIS_FOCUSED, LVIS_SELECTED | LVIS_FOCUSED);
        reveal(*state, row);
    } else if (count) {
        std::vector<std::pair<int, std::size_t>> order;
        for (const auto& system : state->systems) order.emplace_back(sectionOf(system), systemLibraryRank(system.name));
        const auto row = static_cast<int>(std::min_element(order.begin(), order.end()) - order.begin());
        ListView_SetItemState(state->grid, row, LVIS_FOCUSED, LVIS_FOCUSED);
        scrollTo(*state, 0);
    }
    ShowWindow(state->cancel, canCancel ? SW_SHOW : SW_HIDE);
    state->selectionPending = false;
    syncSelection(*state, false);
    layout(*state);
}

HWND systemLibraryGrid(HWND pane) { const auto* state = value(pane); return state ? state->grid : nullptr; }
RECT systemLibraryCard(HWND pane, int index) { const auto* state = value(pane); return state ? cardOf(*state, index) : RECT{}; }
void revealInSystemLibrary(HWND pane, int index) { if (auto* state = value(pane)) reveal(*state, index); }

void focusSystemLibrary(HWND pane) {
    if (auto* state = value(pane); state && IsWindowVisible(pane)) SetFocus(state->grid);
}

}  // namespace dsl::compute
