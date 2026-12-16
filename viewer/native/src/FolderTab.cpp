#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/Theme.hpp"
#include <string>
namespace dsl {
namespace {
std::wstring windowText(HWND window) {
    std::wstring result(GetWindowTextLengthW(window) + 1, L'\0');
    const auto size = GetWindowTextW(window, result.data(), static_cast<int>(result.size()));
    result.resize(size); return result;
}
void selectAndDelete(HDC dc, HGDIOBJ object, HGDIOBJ prior) {
    SelectObject(dc, prior); DeleteObject(object);
}
// The text from the bottom up, cut to the room there is.
void drawUpward(HDC dc, std::wstring text, const RECT& area, HFONT font) {
    LOGFONTW shape{};
    GetObjectW(font, sizeof(shape), &shape);
    shape.lfEscapement = shape.lfOrientation = 900;
    const auto upright = SelectObject(dc, font);
    const int room = area.bottom - area.top;
    SIZE size{};
    const auto measure = [&] { GetTextExtentPoint32W(dc, text.c_str(), static_cast<int>(text.size()), &size); return static_cast<int>(size.cx); };
    if (measure() > room) {
        text += L'\u2026';
        while (text.size() > 1 && measure() > room) text.erase(text.size() - 2, 1);
    }
    const auto turned = CreateFontIndirectW(&shape);
    SelectObject(dc, turned);
    const auto align = SetTextAlign(dc, TA_LEFT | TA_TOP);
    TextOutW(dc, (area.left + area.right - size.cy) / 2, (area.top + area.bottom + size.cx) / 2, text.c_str(), static_cast<int>(text.size()));
    SetTextAlign(dc, align);
    selectAndDelete(dc, turned, upright);
}
}

void drawFolderTab(const DRAWITEMSTRUCT& item, bool active, HFONT font) {
    const RECT bounds = item.rcItem;
    const HDC dc = item.hDC;
    HBRUSH background = CreateSolidBrush(theme::background);
    FillRect(dc, &bounds, background);
    DeleteObject(background);

    // Drawn along (u) and across (v) the row of tabs; v grows towards the page. The slanted end is at the right, or at the bottom.
    const bool vertical = bounds.bottom - bounds.top > bounds.right - bounds.left;
    const int along = (vertical ? bounds.bottom - bounds.top : bounds.right - bounds.left) - 1;
    const int across = (vertical ? bounds.right - bounds.left : bounds.bottom - bounds.top) - 1;
    const auto at = [&](int u, int v) {
        return vertical ? POINT{bounds.left + v, bounds.top + u} : POINT{bounds.left + u, bounds.top + v};
    };
    const int diagonal = 12, radius = 8;
    const auto outline = [&] {
        const auto line = [&](int u, int v) { const auto p = at(u, v); LineTo(dc, p.x, p.y); };
        const auto start = at(0, across);
        MoveToEx(dc, start.x, start.y, nullptr);
        line(0, radius);
        const POINT shoulder[]{at(0, 4), at(3, 1), at(radius, 1)};
        PolyBezierTo(dc, shoulder, 3);
        line(along - diagonal - 4, 1);
        line(along - diagonal, 3);
        line(along, across);
    };
    BeginPath(dc);
    outline();
    CloseFigure(dc);
    EndPath(dc);
    const COLORREF color = active ? theme::panelRaised : theme::panel;
    const auto fill = CreateSolidBrush(color);
    const auto noPen = SelectObject(dc, GetStockObject(NULL_PEN));
    const auto oldBrush = SelectObject(dc, fill);
    FillPath(dc);
    selectAndDelete(dc, fill, oldBrush);
    SelectObject(dc, noPen);

    const auto border = CreatePen(PS_SOLID, 1, active ? theme::accent : theme::border);
    const auto oldPen = SelectObject(dc, border);
    outline();
    if (!active) { const auto p = at(0, across); LineTo(dc, p.x, p.y); }   // the open tab has no line to its page
    selectAndDelete(dc, border, oldPen);

    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, theme::text);
    if (vertical) {
        drawUpward(dc, windowText(item.hwndItem), {bounds.left, bounds.top + radius, bounds.right, bounds.bottom - diagonal}, font);
        return;
    }
    SelectObject(dc, font);
    RECT text{bounds.left + radius, bounds.top, bounds.right - diagonal, bounds.bottom};
    DrawTextW(dc, windowText(item.hwndItem).c_str(), -1, &text, DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
}

}
