#include "SystemLibraryDetails.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"

#include "dynsyslab_viewer/FolderTab.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"

#include <commctrl.h>
#include <richedit.h>
#include <shellapi.h>
#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>

namespace dsl::compute {
namespace {

constexpr int kEquationSize = 19, kBarWidth = 5;   // pixels at 100%
constexpr float kInlinePoints = 11.6f;                // beside text of 11 points

// The description, or what the registry says about a system that has none.
SystemLibraryArticle describe(const SystemDefinition& system) {
    const auto text = systemLibraryArticleText(system.name);
    SystemLibraryArticle article;
    if (!text.empty()) article = systemLibraryArticle(text, systemLibraryReferences());
    else {
        article.rtf = "\\pard\\sa110 ";
        appendRtfText(article.rtf, system.description);
        article.rtf += "\\par ";
        if (!system.presets.empty()) { appendRtfText(article.rtf, system.presets.front().description); article.rtf += "\\par "; }
    }
    article.rtf = "{\\rtf1\\ansi\\uc1{\\fonttbl{\\f0 Segoe UI;}}"
        "{\\colortbl;\\red22\\green47\\blue63;\\red19\\green108\\blue118;}"
        "\\viewkind4\\pard\\cf1\\f0\\fs22 " + article.rtf + "}";
    return article;
}

// A formula as a picture: the whole of it in a display, standing on the baseline in a line.
struct FormulaPicture { std::unique_ptr<Gdiplus::Bitmap> image; int ascent{}; };
FormulaPicture drawFormula(Gdiplus::Graphics& measure, const SystemLibraryFormula& formula, float size, float room) {
    const auto canvas = [](int width, int height) { return std::make_unique<Gdiplus::Bitmap>(width, height, PixelFormat24bppRGB); };
    FormulaPicture out;
    dsl::MathTextExtent line;
    int width, height;
    if (formula.display) {
        const auto full = dsl::measureDisplayMath(measure, formula.tex, size);
        const float fit = std::min(1.f, room / std::max(1.f, full.Width));
        width = std::max(1, int(std::ceil(full.Width * fit)) + 4);
        height = out.ascent = std::max(1, int(std::ceil(full.Height * fit)) + 4);
    } else {
        line = dsl::measureInlineMath(measure, formula.tex, size);
        if (line.width > room) { size *= room / line.width; line = dsl::measureInlineMath(measure, formula.tex, size); }
        width = std::max(1, int(std::ceil(line.width)) + 2);
        out.ascent = std::max(1, int(std::ceil(line.above)) + 1);
        height = out.ascent + std::max(1, int(std::ceil(line.below)) + 1);
    }
    out.image = canvas(width, height);
    Gdiplus::Graphics graphics(out.image.get());
    graphics.Clear(Gdiplus::Color(255, 255, 255));
    graphics.SetTextRenderingHint(Gdiplus::TextRenderingHintAntiAliasGridFit);
    graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    if (formula.display) dsl::drawDisplayMath(graphics, formula.tex, {0, 0, float(width), float(height)}, size, dsl::theme::text);
    else dsl::drawInlineMath(graphics, formula.tex, 1, float(out.ascent), size, dsl::theme::text);
    return out;
}

DWORD CALLBACK readRtf(DWORD_PTR cookie, LPBYTE buffer, LONG requested, LONG* read) {
    auto& remaining = *reinterpret_cast<std::string_view*>(cookie);
    const auto size = std::min(remaining.size(), static_cast<std::size_t>(requested));
    std::memcpy(buffer, remaining.data(), size);
    remaining.remove_prefix(size);
    *read = static_cast<LONG>(size);
    return 0;
}

}  // namespace

bool SystemLibraryDetails::create(HWND parent, const dsl::theme::Fonts& fonts) {
    static const HMODULE richEdit = LoadLibraryW(L"Msftedit.dll");
    if (!richEdit) return false;
    const HINSTANCE module = GetModuleHandleW(nullptr);
    window_ = CreateWindowExW(WS_EX_CONTROLPARENT, L"STATIC", L"",
        WS_CHILD | WS_BORDER | WS_CLIPCHILDREN, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSystemLibraryDetailsId)), module, nullptr);
    if (!window_) return false;
    SetWindowSubclass(window_, subclass, 1, reinterpret_cast<DWORD_PTR>(this));
    title_ = makeLabel(window_, L"", fonts.heading);
    body_ = CreateWindowExW(0, MSFTEDIT_CLASS, L"", WS_CHILD | WS_VISIBLE | WS_TABSTOP | WS_VSCROLL
        | ES_MULTILINE | ES_READONLY | ES_AUTOVSCROLL | ES_NOHIDESEL | ES_DISABLENOSCROLL,
        0, 0, 0, 0, window_, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSystemLibraryDescriptionId)), module, nullptr);
    hint_ = makeLabel(window_, L"Double-click or press Enter to choose", fonts.caption);
    SetWindowLongPtrW(hint_, GWL_STYLE, GetWindowLongPtrW(hint_, GWL_STYLE) | SS_RIGHT);
    if (body_) SetWindowSubclass(body_, followText, 1, reinterpret_cast<DWORD_PTR>(this));
    if (body_) SendMessageW(body_, EM_SETEVENTMASK, 0, ENM_LINK);
    if (body_) SendMessageW(body_, EM_SETBKGNDCOLOR, FALSE, RGB(255, 255, 255));
    return title_ && body_ && hint_;
}

void SystemLibraryDetails::select(const SystemDefinition& system) {
    const auto label = dsl::wide(system.label);
    SetWindowTextW(title_, label.c_str());
    article_ = describe(system);
    if (RECT area{}; GetClientRect(body_, &area) && area.right > 0) write();
}

// The text, then the formulas as pictures in their places, then the links.
void SystemLibraryDetails::write() {
    auto view = std::string_view(article_.rtf);
    EDITSTREAM stream{reinterpret_cast<DWORD_PTR>(&view), 0, readRtf};
    SendMessageW(body_, WM_SETREDRAW, FALSE, 0);
    SendMessageW(body_, EM_SETREADONLY, FALSE, 0);
    SendMessageW(body_, EM_SETUNDOLIMIT, 0, 0);
    SendMessageW(body_, EM_STREAMIN, SF_RTF, reinterpret_cast<LPARAM>(&stream));
    RECT area{};
    GetClientRect(body_, &area);
    writtenWidth_ = area.right;
    GETTEXTLENGTHEX length{GTL_NUMCHARS, 1200};
    std::wstring text(static_cast<std::size_t>(std::max<LRESULT>(0, SendMessageW(body_, EM_GETTEXTLENGTHEX, reinterpret_cast<WPARAM>(&length), 0))) + 1, L'\0');
    GETTEXTEX all{static_cast<DWORD>(text.size() * sizeof(wchar_t)), GT_DEFAULT, 1200, nullptr, nullptr};
    text.resize(static_cast<std::size_t>(SendMessageW(body_, EM_GETTEXTEX, reinterpret_cast<WPARAM>(&all), reinterpret_cast<LPARAM>(text.data()))));
    const auto choose = [&](std::size_t first, std::size_t last) {
        CHARRANGE range{static_cast<LONG>(first), static_cast<LONG>(last)};
        SendMessageW(body_, EM_EXSETSEL, 0, reinterpret_cast<LPARAM>(&range));
    };
    {
        const int dpi = static_cast<int>(GetDpiForWindow(window_));
        const float room = float(std::max(40L, area.right - scalePixels(window_, 30)));
        HDC dc = GetDC(body_);
        Gdiplus::Graphics measure(dc);
        constexpr CLSID png{0x557cf406, 0x1a04, 0x11d3, {0x9a, 0x73, 0x00, 0x00, 0xf8, 0x1e, 0xf3, 0x2e}};   // GDI+'s PNG encoder
        std::size_t at = 0;
        for (const auto& formula : article_.formulas) {
            at = text.find(kFormulaPlaceholder, at);
            if (at == std::wstring::npos) break;
            const float size = formula.display ? float(scalePixels(window_, kEquationSize)) : kInlinePoints * float(dpi) / 72;
            const auto picture = drawFormula(measure, formula, size, room);
            IStream* file = nullptr;
            if (SUCCEEDED(CreateStreamOnHGlobal(nullptr, TRUE, &file))) {
                if (picture.image->Save(file, &png) == Gdiplus::Ok) {
                    file->Seek({}, STREAM_SEEK_SET, nullptr);
                    const auto metric = [&](int pixels) { return MulDiv(pixels, 2540, dpi); };
                    RICHEDIT_IMAGE_PARAMETERS image{metric(static_cast<int>(picture.image->GetWidth())),
                        metric(static_cast<int>(picture.image->GetHeight())), metric(picture.ascent), TA_BASELINE, formula.tex.c_str(), file};
                    choose(at, at + 1);
                    SendMessageW(body_, EM_INSERTIMAGE, 0, reinterpret_cast<LPARAM>(&image));
                }
                file->Release();
            }
            ++at;
        }
        ReleaseDC(body_, dc);
    }
    for (std::size_t at = 0; (at = text.find(L"https://", at)) != std::wstring::npos;) {
        const auto end = std::min(text.find_first_of(L" \r\n", at), text.size());
        CHARFORMAT2W link{};
        link.cbSize = sizeof(link);
        link.dwMask = link.dwEffects = CFM_LINK;
        choose(at, end);
        SendMessageW(body_, EM_SETCHARFORMAT, SCF_SELECTION, reinterpret_cast<LPARAM>(&link));
        at = end;
    }
    SendMessageW(body_, EM_SETREADONLY, TRUE, 0);
    SendMessageW(body_, EM_SETSEL, 0, 0);
    SendMessageW(body_, EM_SCROLLCARET, 0, 0);
    SendMessageW(body_, WM_SETREDRAW, TRUE, 0);
    InvalidateRect(body_, nullptr, TRUE);
}

void SystemLibraryDetails::follow(const ENLINK& link) const {
    if (link.msg != WM_LBUTTONUP) return;
    std::wstring address(static_cast<std::size_t>(link.chrg.cpMax - link.chrg.cpMin) + 1, L'\0');
    TEXTRANGEW range{link.chrg, address.data()};
    address.resize(static_cast<std::size_t>(SendMessageW(body_, EM_GETTEXTRANGE, 0, reinterpret_cast<LPARAM>(&range))));
    if (address.rfind(L"https://", 0) == 0) ShellExecuteW(GetAncestor(window_, GA_ROOT), L"open", address.c_str(), nullptr, nullptr, SW_SHOWNORMAL);
}

// The name, and below it the equations and the text.
void SystemLibraryDetails::layout(int width, int height) {
    const auto px = [&](int value) { return scalePixels(window_, value); };
    const int inset = px(10), inside = std::max(1, width - 2 * inset), row = px(24), hint = std::min(px(240), inside / 2), cross = px(22), top = inset + row + px(4);
    MoveWindow(title_, inset, inset, std::max(1, inside - hint - cross), row, TRUE);
    if (const RECT place{inset + inside - cross + px(4), inset, inset + inside + px(4), inset + cross}; !EqualRect(&place, &cross_)) {
        InvalidateRect(window_, &cross_, TRUE);
        cross_ = place;
        InvalidateRect(window_, &cross_, TRUE);
    }
    MoveWindow(hint_, inset + inside - hint - cross, inset + px(3), hint, px(18), TRUE);
    // The text has a thin bar of its own at the right; the system's is cut off.
    const int native = GetSystemMetricsForDpi(SM_CXVSCROLL, GetDpiForWindow(window_));
    const RECT text{inset, top, inset + inside - px(kBarWidth + 6), std::max(top, height - px(4))};
    const RECT bar{inset + inside - px(kBarWidth), text.top, inset + inside, text.bottom};
    if (!EqualRect(&bar, &bar_)) {
        bar_ = bar;
        MoveWindow(body_, text.left, text.top, text.right - text.left + native, text.bottom - text.top, TRUE);
        SetWindowRgn(body_, CreateRectRgn(0, 0, text.right - text.left, text.bottom - text.top), TRUE);
        InvalidateRect(window_, nullptr, TRUE);
    }
    RECT area{};
    GetClientRect(body_, &area);
    if (!article_.rtf.empty() && std::abs(area.right - writtenWidth_) > px(20)) write();   // the equations are fitted to the width
}

RECT SystemLibraryDetails::thumb(SCROLLINFO& info) const {
    info = {sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS};
    GetScrollInfo(body_, SB_VERT, &info);
    const int range = info.nMax - info.nMin + 1, room = bar_.bottom - bar_.top;
    if (static_cast<int>(info.nPage) >= range || range <= 0) return {};
    const int length = std::max(scalePixels(window_, 24), MulDiv(room, static_cast<int>(info.nPage), range));
    const int travel = std::max(1, range - static_cast<int>(info.nPage));
    const int y = bar_.top + MulDiv(room - length, std::clamp(info.nPos - info.nMin, 0, travel), travel);
    return {bar_.left, y, bar_.right, y + length};
}

void SystemLibraryDetails::paint(HDC dc) const {
    RECT area{};
    GetClientRect(window_, &area);
    FillRect(dc, &area, static_cast<HBRUSH>(GetStockObject(WHITE_BRUSH)));
    dsl::drawCross(dc, cross_, closing_ ? dsl::theme::accent : dsl::theme::muted);
    SCROLLINFO info{};
    const RECT grip = thumb(info);
    if (IsRectEmpty(&grip)) return;
    const auto brush = static_cast<HBRUSH>(GetStockObject(DC_BRUSH));
    SetDCBrushColor(dc, dsl::theme::panel);
    FillRect(dc, &bar_, brush);
    SetDCBrushColor(dc, grip_ >= 0 ? dsl::theme::accent : dsl::theme::borderStrong);
    FillRect(dc, &grip, brush);
}

void SystemLibraryDetails::scrollTo(int thumbTop) {
    SCROLLINFO info{};
    const RECT grip = thumb(info);
    const int room = (bar_.bottom - bar_.top) - (grip.bottom - grip.top);
    if (IsRectEmpty(&grip) || room <= 0) return;
    const int travel = info.nMax - info.nMin + 1 - static_cast<int>(info.nPage);
    POINT place{0, info.nMin + MulDiv(std::clamp(thumbTop - static_cast<int>(bar_.top), 0, room), travel, room)};
    SendMessageW(body_, EM_SETSCROLLPOS, 0, reinterpret_cast<LPARAM>(&place));
    InvalidateRect(window_, &bar_, TRUE);
}

// However the text was scrolled, it is drawn anew, and the bar with it.
LRESULT CALLBACK SystemLibraryDetails::followText(HWND window, UINT message, WPARAM wparam, LPARAM lparam,
        UINT_PTR, DWORD_PTR data) {
    auto& details = *reinterpret_cast<SystemLibraryDetails*>(data);
    if (message == WM_KEYDOWN && (wparam == VK_RETURN || wparam == VK_ESCAPE)) {   // as in the browser
        PostMessageW(GetParent(details.window_), WM_COMMAND, MAKEWPARAM(wparam == VK_RETURN ? IDOK : IDCANCEL, 1), 0);
        return 0;
    }
    const auto result = DefSubclassProc(window, message, wparam, lparam);
    if (message == WM_PAINT) {
        SCROLLINFO info{};
        const RECT now = details.thumb(info);
        if (!EqualRect(&now, &details.drawn_)) { details.drawn_ = now; InvalidateRect(details.window_, &details.bar_, TRUE); }
    }
    if (message == WM_NCDESTROY) RemoveWindowSubclass(window, followText, 1);
    return result;
}

LRESULT CALLBACK SystemLibraryDetails::subclass(HWND window, UINT message, WPARAM wparam, LPARAM lparam,
        UINT_PTR, DWORD_PTR data) {
    auto& details = *reinterpret_cast<SystemLibraryDetails*>(data);
    if (message == WM_CTLCOLORSTATIC) {
        const auto dc = reinterpret_cast<HDC>(wparam);
        SetBkColor(dc, RGB(255, 255, 255));
        SetTextColor(dc, dsl::theme::text);
        return reinterpret_cast<LRESULT>(GetStockObject(WHITE_BRUSH));
    }
    if (message == WM_NOTIFY && reinterpret_cast<const NMHDR*>(lparam)->code == EN_LINK) {
        details.follow(*reinterpret_cast<const ENLINK*>(lparam));
        return 0;
    }
    if (message == WM_ERASEBKGND) { details.paint(reinterpret_cast<HDC>(wparam)); return TRUE; }
    if (message == WM_PAINT) {   // a static control's own painting would cover the cross and the scroll bar
        PAINTSTRUCT paint{};
        const HDC dc = BeginPaint(window, &paint);
        details.paint(dc);
        EndPaint(window, &paint);
        return 0;
    }
    if (message == WM_PRINTCLIENT) { details.paint(reinterpret_cast<HDC>(wparam)); return 0; }
    if (message == WM_NCHITTEST) return HTCLIENT;   // a static control lets the mouse through
    if (message == WM_LBUTTONDOWN) {
        const POINT at{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (PtInRect(&details.cross_, at)) {
            details.closing_ = true;
            SetCapture(window);
            InvalidateRect(window, &details.cross_, TRUE);
            return 0;
        }
        RECT reach{details.bar_};
        InflateRect(&reach, scalePixels(window, 5), 0);
        SCROLLINFO info{};
        const RECT grip = details.thumb(info);
        if (!PtInRect(&reach, at) || IsRectEmpty(&grip)) return 0;
        details.grip_ = at.y >= grip.top && at.y < grip.bottom ? at.y - grip.top : (grip.bottom - grip.top) / 2;
        SetCapture(window);
        details.scrollTo(at.y - details.grip_);
        return 0;
    }
    if (message == WM_MOUSEMOVE && details.grip_ >= 0) { details.scrollTo(GET_Y_LPARAM(lparam) - details.grip_); return 0; }
    if (message == WM_LBUTTONUP && details.closing_) {
        ReleaseCapture();
        const POINT at{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        if (PtInRect(&details.cross_, at)) PostMessageW(GetParent(window), WM_COMMAND, MAKEWPARAM(IDCANCEL, 1), 0);   // as Esc
        return 0;
    }
    if (message == WM_LBUTTONUP && details.grip_ >= 0) { ReleaseCapture(); return 0; }
    if (message == WM_CAPTURECHANGED) {
        details.closing_ = false;
        InvalidateRect(window, &details.cross_, TRUE);
        details.grip_ = -1; InvalidateRect(window, &details.bar_, TRUE); return 0; }
    if (message == WM_NCDESTROY) RemoveWindowSubclass(window, subclass, 1);
    return DefSubclassProc(window, message, wparam, lparam);
}

}  // namespace dsl::compute
