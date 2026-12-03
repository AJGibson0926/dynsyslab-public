#include "AssistantTranscript.hpp"

#include <shellapi.h>
#include <windowsx.h>

#include <algorithm>
#include <cwctype>

namespace dsl::compute {
namespace {
constexpr wchar_t kClass[] = L"DynSysLabAssistantTranscript";
constexpr float kMargin = 16, kGap = 10, kBubblePad = 9;

float dpiScale(HWND window) { return float(GetDpiForWindow(window)) / 96.0f; }

std::wstring trim(const std::wstring& s) {
    const auto a = s.find_first_not_of(L" \t"), b = s.find_last_not_of(L" \t");
    return a == std::wstring::npos ? std::wstring{} : s.substr(a, b - a + 1);
}

// Inline Markdown markers that read as noise in plain text: **bold**, __bold__, `code`.
std::wstring plain(std::wstring s) {
    for (const wchar_t* marker : {L"**", L"__"})
        for (std::size_t at; (at = s.find(marker)) != std::wstring::npos;) s.erase(at, 2);
    s.erase(std::remove(s.begin(), s.end(), L'`'), s.end());
    return s;
}

// Light Markdown: fenced code and table rows in a fixed-width font, # headings, - / * / 1. list items with a hanging indent;
// consecutive plain lines are one paragraph.
struct Parsed { std::wstring text; int style; float indent; };
std::vector<Parsed> parseMarkdown(const std::wstring& source) {
    std::vector<Parsed> out;
    std::wstring paragraph, code;
    bool fenced = false;
    const auto flush = [&] { if (!trim(paragraph).empty()) out.push_back({plain(trim(paragraph)), 0, 0}); paragraph.clear(); };
    std::size_t start = 0;
    while (start <= source.size()) {
        const auto end = std::min(source.find(L'\n', start), source.size());
        std::wstring line = source.substr(start, end - start);
        if (!line.empty() && line.back() == L'\r') line.pop_back();
        start = end + 1;
        const auto t = trim(line);
        if (t.rfind(L"```", 0) == 0) {
            if (fenced) { out.push_back({code, 3, 0}); code.clear(); }
            else flush();
            fenced = !fenced;
        } else if (fenced) {
            code += (code.empty() ? L"" : L"\n") + line;
        } else if (t.empty()) {
            flush();
        } else if (t[0] == L'#') {
            flush();
            out.push_back({plain(trim(t.substr(t.find_first_not_of(L'#')))), 2, 0});
        } else if (t[0] == L'|') {
            flush();
            if (t.find_first_not_of(L"|-: ") != std::wstring::npos) out.push_back({t, 3, 0});   // skip the |---| rule
        } else if (t.rfind(L"- ", 0) == 0 || t.rfind(L"* ", 0) == 0 || (std::iswdigit(t[0]) && t.find(L". ") != std::wstring::npos
                                                                         && t.find(L". ") < 4)) {
            flush();
            const float indent = float(line.find_first_not_of(L" ")) / 2.0f;
            const bool numbered = std::iswdigit(t[0]) != 0;
            out.push_back({numbered ? plain(t) : L"•  " + plain(t.substr(2)), 0, 14.0f + 14.0f * indent});
        } else {
            paragraph += (paragraph.empty() ? L"" : L" ") + t;
        }
        if (end == source.size()) break;
    }
    if (fenced && !code.empty()) out.push_back({code, 3, 0});
    flush();
    return out;
}

std::unique_ptr<Gdiplus::Font> font(int style, float scale) {
    const float size = (style == 2 ? 12.5f : style == 3 ? 9.5f : 10.5f) * scale;
    const wchar_t* family = style == 3 ? L"Consolas" : L"Segoe UI";
    return std::make_unique<Gdiplus::Font>(family, size, style == 1 || style == 2 ? Gdiplus::FontStyleBold : Gdiplus::FontStyleRegular,
                                           Gdiplus::UnitPoint);
}

}  // namespace

bool AssistantTranscript::registerClass(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)}; type.lpfnWndProc = procedure; type.hInstance = instance;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW); type.lpszClassName = kClass;
    return RegisterClassExW(&type) || GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

HWND AssistantTranscript::create(HWND parent, int id) {
    window_ = CreateWindowExW(0, kClass, L"", WS_CHILD | WS_VISIBLE | WS_VSCROLL, 0, 0, 10, 10, parent,
                              reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), GetModuleHandleW(nullptr), this);
    return window_;
}

void AssistantTranscript::add(AssistantEntry entry) {
    RECT client{}; GetClientRect(window_, &client);
    const bool atEnd = scroll_ + (client.bottom - client.top) >= content_ - 4;
    entries_.push_back(std::move(entry));
    laidWidth_ = -1;   // lay out again (only the new entry changes, but widths are cheap to recompute)
    InvalidateRect(window_, nullptr, FALSE);
    HDC dc = GetDC(window_);
    { Gdiplus::Graphics graphics(dc); layout(graphics, client.right - client.left); }
    ReleaseDC(window_, dc);
    if (atEnd) scrollTo(content_);
    updateScroll();
}

void AssistantTranscript::clear() { entries_.clear(); laid_.clear(); laidWidth_ = -1; scroll_ = 0; InvalidateRect(window_, nullptr, TRUE); }

void AssistantTranscript::layoutEntry(Gdiplus::Graphics& graphics, std::size_t index, int width) {
    const float scale = dpiScale(window_);
    const auto& e = entries_[index];
    Laid laid;
    using K = AssistantEntry::Kind;
    if (e.kind == K::image) {
        if (!laid_.empty() && index < laid_.size() && laid_[index].bitmap) laid.bitmap = laid_[index].bitmap;
        else laid.bitmap = std::shared_ptr<Gdiplus::Bitmap>(Gdiplus::Bitmap::FromFile(e.image.c_str()));
        if (laid.bitmap && laid.bitmap->GetLastStatus() == Gdiplus::Ok && laid.bitmap->GetWidth() > 0) {
            const float maximum = std::min(float(width) - 2 * kMargin * scale, 760.0f * scale);
            const float w = std::min(maximum, float(laid.bitmap->GetWidth()));
            laid.imageWidth = w; laid.imageHeight = w * float(laid.bitmap->GetHeight()) / float(laid.bitmap->GetWidth());
            laid.height = laid.imageHeight + 18 * scale;   // the file name beneath
        } else {
            laid.bitmap.reset();
            laid.blocks.push_back({L"(figure " + e.image.filename().wstring() + L" could not be read)", 0, 0});
        }
    } else if (e.kind == K::assistant) {
        for (auto& p : parseMarkdown(e.text)) laid.blocks.push_back({p.text, p.style, p.indent});
    } else {
        laid.blocks.push_back({e.text, e.kind == K::user ? 0 : e.kind == K::tool ? 3 : 0, 0});
    }
    const float bubble = e.kind == K::user ? 0.72f : 1.0f;
    const float textWidth = (float(width) - 2 * kMargin * scale) * bubble - (e.kind == K::user ? 2 * kBubblePad * scale : 0);
    for (const auto& b : laid.blocks) {
        const auto f = font(b.style, scale);
        Gdiplus::RectF box;
        graphics.MeasureString(b.text.c_str(), -1, f.get(), Gdiplus::RectF(0, 0, std::max(40.0f, textWidth - b.indent * scale), 100000), &box);
        const float h = box.Height + (b.style == 3 ? 8 * scale : 0) + 4 * scale;
        laid.heights.push_back(h);
        laid.height += h;
    }
    if (e.kind == K::user) laid.height += 2 * kBubblePad * scale;
    if (index < laid_.size()) laid_[index] = std::move(laid); else laid_.push_back(std::move(laid));
}

void AssistantTranscript::layout(Gdiplus::Graphics& graphics, int width) {
    if (width == laidWidth_ && laid_.size() == entries_.size()) return;
    if (width != laidWidth_) for (std::size_t i = 0; i < laid_.size(); ++i) layoutEntry(graphics, i, width);
    for (std::size_t i = laid_.size(); i < entries_.size(); ++i) layoutEntry(graphics, i, width);
    laidWidth_ = width;
    const float scale = dpiScale(window_);
    float total = kMargin * scale;
    for (const auto& l : laid_) total += l.height + kGap * scale;
    content_ = int(total + kMargin * scale);
}

void AssistantTranscript::paint(HDC target) {
    RECT client{}; GetClientRect(window_, &client);
    const int w = client.right, h = client.bottom;
    if (w <= 0 || h <= 0) return;
    Gdiplus::Bitmap buffer(w, h, PixelFormat32bppARGB);
    Gdiplus::Graphics g(&buffer);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    g.SetInterpolationMode(Gdiplus::InterpolationModeHighQualityBicubic);
    g.Clear(Gdiplus::Color(255, 250, 250, 252));
    layout(g, w);
    const float scale = dpiScale(window_);
    imageHits_.clear();
    float y = kMargin * scale - float(scroll_);
    using K = AssistantEntry::Kind;
    Gdiplus::SolidBrush ink(Gdiplus::Color(255, 31, 35, 40)), muted(Gdiplus::Color(255, 110, 116, 126)),
        red(Gdiplus::Color(255, 176, 32, 40)), codeFill(Gdiplus::Color(255, 238, 240, 244)), userFill(Gdiplus::Color(255, 221, 233, 252));
    for (std::size_t i = 0; i < entries_.size() && i < laid_.size(); ++i) {
        const auto& e = entries_[i]; const auto& l = laid_[i];
        if (y > h) break;
        if (y + l.height < 0) { y += l.height + kGap * scale; continue; }
        if (e.kind == K::image && l.bitmap) {
            const float x = kMargin * scale;
            g.DrawImage(l.bitmap.get(), Gdiplus::RectF(x, y, l.imageWidth, l.imageHeight));
            RECT hit{LONG(x), LONG(y), LONG(x + l.imageWidth), LONG(y + l.imageHeight)};
            imageHits_.push_back({hit, e.image});
            const auto f = font(0, scale * 0.85f);
            g.DrawString((e.image.filename().wstring() + L"  (click to open)").c_str(), -1, f.get(), Gdiplus::PointF(x, y + l.imageHeight + 2 * scale), &muted);
        } else {
            float x = kMargin * scale, by = y;
            const float full = float(w) - 2 * kMargin * scale;
            if (e.kind == K::user) {
                const float bw = full * 0.72f;
                x = float(w) - kMargin * scale - bw;
                Gdiplus::GraphicsPath path; const float r = 10 * scale;
                path.AddArc(x, y, 2 * r, 2 * r, 180, 90); path.AddArc(x + bw - 2 * r, y, 2 * r, 2 * r, 270, 90);
                path.AddArc(x + bw - 2 * r, y + l.height - 2 * r, 2 * r, 2 * r, 0, 90); path.AddArc(x, y + l.height - 2 * r, 2 * r, 2 * r, 90, 90);
                g.FillPath(&userFill, &path);
                x += kBubblePad * scale; by += kBubblePad * scale;
            }
            const float textWidth = (e.kind == K::user ? full * 0.72f - 2 * kBubblePad * scale : full);
            for (std::size_t b = 0; b < l.blocks.size(); ++b) {
                const auto& block = l.blocks[b];
                const auto f = font(block.style, scale);
                const auto* brush = e.kind == K::error ? &red : (e.kind == K::tool || e.kind == K::cost || e.kind == K::notice) ? &muted : &ink;
                if (block.style == 3 && e.kind != K::tool) g.FillRectangle(&codeFill, x, by, textWidth, l.heights[b] - 2 * scale);
                const float pad = block.style == 3 && e.kind != K::tool ? 4 * scale : 0;
                g.DrawString(block.text.c_str(), -1, f.get(),
                             Gdiplus::RectF(x + block.indent * scale + pad, by + pad, textWidth - block.indent * scale - 2 * pad, l.heights[b]), nullptr, brush);
                by += l.heights[b];
            }
        }
        y += l.height + kGap * scale;
    }
    Gdiplus::Graphics screen(target);
    screen.DrawImage(&buffer, 0, 0);
}

void AssistantTranscript::updateScroll() {
    RECT client{}; GetClientRect(window_, &client);
    SCROLLINFO info{sizeof(info), SIF_RANGE | SIF_PAGE | SIF_POS, 0, std::max(0, content_ - 1), UINT(client.bottom), scroll_};
    SetScrollInfo(window_, SB_VERT, &info, TRUE);
}

void AssistantTranscript::scrollTo(int y) {
    RECT client{}; GetClientRect(window_, &client);
    scroll_ = std::clamp(y, 0, std::max(0, content_ - int(client.bottom)));
    updateScroll();
    InvalidateRect(window_, nullptr, FALSE);
}

LRESULT AssistantTranscript::message(UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_PAINT: { PAINTSTRUCT ps; HDC dc = BeginPaint(window_, &ps); paint(dc); EndPaint(window_, &ps); return 0; }
    case WM_ERASEBKGND: return 1;
    case WM_SIZE: laidWidth_ = -1; InvalidateRect(window_, nullptr, FALSE); {
        HDC dc = GetDC(window_); { Gdiplus::Graphics g(dc); layout(g, LOWORD(lparam)); } ReleaseDC(window_, dc); }
        scrollTo(scroll_); return 0;
    case WM_MOUSEWHEEL: scrollTo(scroll_ - GET_WHEEL_DELTA_WPARAM(wparam) * int(48 * dpiScale(window_)) / WHEEL_DELTA); return 0;
    case WM_VSCROLL: {
        SCROLLINFO info{sizeof(info), SIF_ALL}; GetScrollInfo(window_, SB_VERT, &info);
        int y = scroll_;
        switch (LOWORD(wparam)) {
        case SB_LINEUP: y -= 40; break; case SB_LINEDOWN: y += 40; break;
        case SB_PAGEUP: y -= int(info.nPage); break; case SB_PAGEDOWN: y += int(info.nPage); break;
        case SB_THUMBTRACK: case SB_THUMBPOSITION: y = info.nTrackPos; break;
        case SB_TOP: y = 0; break; case SB_BOTTOM: y = content_; break;
        }
        scrollTo(y); return 0;
    }
    case WM_LBUTTONUP: {
        const POINT p{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        for (const auto& [rect, path] : imageHits_)
            if (PtInRect(&rect, p)) { ShellExecuteW(window_, L"open", path.c_str(), nullptr, nullptr, SW_SHOWNORMAL); break; }
        return 0;
    }
    case WM_SETCURSOR: {
        POINT p; GetCursorPos(&p); ScreenToClient(window_, &p);
        for (const auto& [rect, path] : imageHits_) if (PtInRect(&rect, p)) { SetCursor(LoadCursorW(nullptr, IDC_HAND)); return TRUE; }
        break;
    }
    }
    return DefWindowProcW(window_, message, wparam, lparam);
}

LRESULT CALLBACK AssistantTranscript::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    if (message == WM_NCCREATE) {
        auto* self = static_cast<AssistantTranscript*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    auto* self = reinterpret_cast<AssistantTranscript*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    return self ? self->message(message, wparam, lparam) : DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl::compute
