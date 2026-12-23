#include "TorusLegend.hpp"
#include "TorusOrbitStyle.hpp"
#include "SweepBoard.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"

#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <utility>

namespace dsl {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabTorusLegend";
constexpr float kTopRow = 26, kRow = 20;
constexpr int kMostBifurcations = 4;
constexpr int kMostOthers = 8;   // lines of other orbits; what is left is counted

std::wstring number(double value, int digits) {
    std::wostringstream out;
    out << std::setprecision(digits) << value;
    return out.str();
}

std::wstring multiplierText(const TorusSectionData::Orbit& orbit) {
    std::wstring text = L"\\mu=";
    for (std::size_t i = 0; i < orbit.multipliers.size(); ++i) {
        const auto m = orbit.multipliers[i];
        if (i) text += L",\\ ";
        if (std::abs(m.imag()) > 1e-9 * (1 + std::abs(m)))
            text += number(m.real(), 3) + (m.imag() < 0 ? L"-" : L"+") + number(std::abs(m.imag()), 3) + L"i";
        else text += number(m.real(), 4);
    }
    return text;
}

// What the multipliers say about the bifurcation the orbit is part of.
std::wstring meaning(const TorusSectionData::Orbit& orbit) {
    const auto name = [](const std::string& kind) -> std::wstring {
        if (kind == "flip") return L"a period doubling }(\\mu=-1)";
        if (kind == "fold") return L"a fold or pitchfork }(\\mu=+1)";
        return L"a Neimark-Sacker bifurcation }(|\\mu|=1)";
    };
    if (!orbit.critical.empty()) return L"\\text{near " + name(orbit.critical);
    if (!orbit.instability.empty()) return L"\\text{unstable since " + name(orbit.instability);
    return L"";
}

bool showsDirections(const TorusSectionData& data) {
    return data.display->directions && std::any_of(data.orbits.begin(), data.orbits.end(), [&](const auto& orbit) {
        return !orbit.directions.empty() && ((orbit.selected && data.selectedDrawn()) || data.drawn(orbit));
    });
}

// The bifurcations listed: the nearest ones to the parameter shown, one line for mirror images, in the order of the parameter.
std::vector<std::size_t> listedBifurcations(const TorusSectionData& data) {
    std::vector<std::size_t> out;
    if (!data.display->bifurcations) return out;
    for (std::size_t i = 0; i < data.bifurcations.size(); ++i) {
        const auto& b = data.bifurcations[i];
        if (std::none_of(out.begin(), out.end(), [&](std::size_t k) { const auto& a = data.bifurcations[k];
                return a.kind == b.kind && a.period == b.period && std::abs(a.parameter - b.parameter) < 1e-7 * (1 + std::abs(b.parameter)); }))
            out.push_back(i);
    }
    const auto away = [&](std::size_t i) { return std::abs(data.bifurcations[i].parameter - data.parameter); };
    std::stable_sort(out.begin(), out.end(), [&](std::size_t a, std::size_t b) { return away(a) < away(b); });
    if (out.size() > std::size_t(kMostBifurcations)) out.resize(std::size_t(kMostBifurcations));
    std::sort(out.begin(), out.end());
    return out;
}

std::wstring bifurcationText(const TorusSectionData& data, const TorusSectionData::Bifurcation& b) {
    const auto space = data.axis.find_last_of(' ');   // the symbol is the axis label's last word
    const auto name = space == std::string::npos ? data.axis : data.axis.substr(space + 1);
    const auto period = std::to_wstring(b.period);
    const std::wstring kind = b.kind == "flip" ? L"Flip of period " + period + L" to " + std::to_wstring(2 * b.period)
        : b.kind == "fold" ? L"Saddle-node of period " + period : L"Pitchfork of period " + period;
    const double off = b.parameter - data.parameter;
    std::wstring text = L"\text{" + kind + L" at }";
    if (!name.empty()) text += sweepboard::utf16(sweepMathLabel(name)) + L"=";
    text += number(b.parameter, 10);
    if (std::abs(off) < 1e-8 * (1 + std::abs(b.parameter))) return text + L"\text{ (shown)}";
    return text;
}

std::vector<Gdiplus::Color> distinct(std::size_t count, const std::function<Gdiplus::Color(std::size_t)>& colorOf) {
    std::vector<Gdiplus::Color> out;
    for (std::size_t k = 0; k < count && out.size() < 8; ++k) {
        const auto color = colorOf(k);
        if (std::none_of(out.begin(), out.end(), [&](const auto& c) { return c.GetValue() == color.GetValue(); })) out.push_back(color);
    }
    return out;
}

std::wstring orbitText(const TorusSectionData::Orbit& orbit) {
    const std::wstring kind = orbit.stability == "sink" ? L"stable" : orbit.stability == "saddle" ? L"unstable (saddle)"
        : orbit.stability == "source" ? L"unstable (source)" : L"neutral";
    std::wstring text = L"\\text{Period " + std::to_wstring(orbit.period) + L", " + kind + L"},\\ " + multiplierText(orbit);
    if (const auto note = meaning(orbit); !note.empty()) text += L",\\ " + note;
    return text;
}

}  // namespace

const TorusLegend::Option TorusLegend::kOptions[6]{
    {&TorusDisplay::all, L"All attractors", true},
    {&TorusDisplay::unstable, L"Unstable orbits", true},
    {&TorusDisplay::bifurcations, L"Bifurcations", true},
    {&TorusDisplay::basins, L"Basins", true},
    {&TorusDisplay::directions, L"Directions", false},
    {&TorusDisplay::phases, L"All phases", false}};

bool TorusLegend::create(HWND parent, std::shared_ptr<TorusDisplay> display, std::function<void(bool)> changed,
                         std::function<void(double, double)> go) {
    display_ = std::move(display);
    changed_ = std::move(changed);
    go_ = std::move(go);
    WNDCLASSEXW type{sizeof(type)};
    type.style = CS_HREDRAW | CS_VREDRAW;
    type.lpfnWndProc = procedure;
    type.hInstance = GetModuleHandleW(nullptr);
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.lpszClassName = kClassName;
    if (!RegisterClassExW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return false;
    window_ = CreateWindowExW(0, kClassName, L"Options and orbits of the selected trajectory",
        WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS, 0, 0, 0, 0, parent, nullptr, type.hInstance, this);
    return window_ != nullptr;
}

void TorusLegend::setData(std::shared_ptr<const TorusSectionData> data) {
    data_ = std::move(data);
    InvalidateRect(window_, nullptr, FALSE);
}

float TorusLegend::scale() const { return float(theme::scalePixels(window_, 100)) / 100.0f; }

int TorusLegend::lines(const TorusSectionData* data) const {
    if (!data) return 1;
    int others = 0;
    for (const auto& orbit : data->orbits) others += !orbit.selected && data->drawn(orbit);
    for (const auto& attractor : data->attractors) others += !attractor.selected && !attractor.period && data->drawn(attractor);
    return 1 + std::min(others, kMostOthers) + int(listedBifurcations(*data).size()) + (showsDirections(*data) ? 1 : 0);
}

int TorusLegend::preferredHeight() const { return int(std::ceil((kTopRow + kRow * float(lines_) + 4) * scale())); }

void TorusLegend::draw(Gdiplus::Graphics& g, int width, int height) {
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    Gdiplus::SolidBrush background(theme::color(theme::plotBackground));
    g.FillRectangle(&background, 0, 0, width, height);
    const float s = scale(), text = 13 * s;

    links_.clear();
    boxes_.clear();
    float x = 10 * s;
    for (const auto& option : kOptions) {
        const std::wstring label = L"\\text{" + std::wstring(option.label) + L"}";
        const float labelWidth = measureMathTextPixels(g, label, text).Width, side = 12 * s, y = 7 * s;
        const bool on = (*display_).*option.value;
        Gdiplus::Pen rim(theme::color(on ? theme::accent : theme::muted), 1.2f * s);
        Gdiplus::SolidBrush fill(theme::color(on ? theme::accent : theme::plotBackground));
        g.FillRectangle(&fill, x, y, side, side);
        g.DrawRectangle(&rim, x, y, side, side);
        if (on) {
            Gdiplus::Pen tick(Gdiplus::Color(255, 255, 255, 255), 1.8f * s);
            const Gdiplus::PointF mark[]{{x + 2.5f * s, y + 6 * s}, {x + 5 * s, y + 9 * s}, {x + 9.5f * s, y + 3 * s}};
            g.DrawLines(&tick, mark, 3);
        }
        drawMathTextPixels(g, label, {x + side + 5 * s, 4 * s, labelWidth + 4 * s, 20 * s}, text, theme::plotText);
        boxes_.push_back({x - 3 * s, 0, side + labelWidth + 12 * s, kTopRow * s});
        x += side + labelWidth + 20 * s;
    }
    if (!data_) return;

    // One line for each orbit that is drawn, the selected one first, with its marker as in the plots.
    const bool directions = showsDirections(*data_);
    const auto colours = data_->colours();
    float row = kTopRow * s;
    const auto events = listedBifurcations(*data_);
    const float rowHeight = kRow * s, last = float(height) - rowHeight * float(events.size() + (directions ? 1 : 0)) - 2 * s;
    const auto line = [&](const std::wstring& content) {
        drawMathTextPixels(g, content, {24 * s, row, float(width) - 28 * s, rowHeight}, 12.5f * s, theme::plotText);
        row += rowHeight;
    };
    const bool ownDrawn = data_->selectedDrawn();
    const auto own = std::find_if(data_->orbits.begin(), data_->orbits.end(), [](const auto& orbit) { return orbit.selected; });
    for (std::size_t i = 0; i < data_->attractors.size(); ++i)
        if (const auto& attractor = data_->attractors[i]; attractor.selected && ownDrawn)
            drawColorDisc(g, distinct(attractor.grid.periods(), [&](std::size_t k) { return attractorColor(*data_, colours.get(), i, k); }),
                          13 * s, row + rowHeight / 2, 4.5f * s);
    if (ownDrawn) line(own != data_->orbits.end() ? orbitText(*own) : L"\\text{No short period (chaotic or quasi-periodic)}");
    else if (std::none_of(data_->attractors.begin(), data_->attractors.end(), [&](const auto& a) { return data_->drawn(a); }))
        line(L"\\text{No selected component at this value}");
    std::size_t hidden = 0;
    for (std::size_t i = 0; i < data_->attractors.size(); ++i) {   // the others without a short period have no orbit to describe
        const auto& attractor = data_->attractors[i];
        if (attractor.selected || attractor.period || !data_->drawn(attractor)) continue;
        if (row + rowHeight > last + 1) { ++hidden; continue; }
        drawColorDisc(g, distinct(attractor.grid.periods(), [&](std::size_t k) { return attractorColor(*data_, colours.get(), i, k); }), 13 * s, row + rowHeight / 2, 4.5f * s);
        line(L"\\text{No short period (chaotic or quasi-periodic)}");
    }
    for (std::size_t i = 0; i < data_->orbits.size(); ++i) {
        const auto& orbit = data_->orbits[i];
        if (orbit.selected || !data_->drawn(orbit)) continue;
        if (row + rowHeight > last + 1) { ++hidden; continue; }
        if (orbit.attractor)
            drawColorDisc(g, distinct(orbit.period, [&](std::size_t k) { return orbitColor(*data_, colours.get(), i, k); }), 13 * s, row + rowHeight / 2, 4.5f * s);
        else drawOrbitMarker(g, orbit, 13 * s, row + rowHeight / 2, 4.5f * s, orbitColor(orbit));
        line(orbitText(orbit));
    }
    if (hidden) {
        const auto more = L"\\text{+" + std::to_wstring(hidden) + L" more}";
        drawMathTextPixels(g, more, {0, last - rowHeight, float(width) - 8 * s, rowHeight}, 12 * s, theme::muted, Gdiplus::StringAlignmentFar);
    }
    row = std::max(row, last);
    for (const auto i : events) {   // a click goes there
        const auto& event = data_->bifurcations[i];
        const bool hot = hot_ == i;
        const auto content = bifurcationText(*data_, event);
        const Gdiplus::RectF box(24 * s, row, measureMathTextPixels(g, content, 12.5f * s).Width + 6 * s, rowHeight);
        drawBifurcationMarker(g, event.kind, 13 * s, row + rowHeight / 2, 4 * s);
        drawMathTextPixels(g, content, box, 12.5f * s, theme::accent);
        if (hot) {
            Gdiplus::Pen line(theme::color(theme::accent), 1.0f * s);
            g.DrawLine(&line, box.X, box.GetBottom() - 2 * s, box.GetRight() - 6 * s, box.GetBottom() - 2 * s);
        }
        links_.push_back({box, i});
        row += rowHeight;
    }
    if (directions) {
        row = float(height) - rowHeight - 2 * s;
        Gdiplus::Pen in(stableColor(), 2 * s), out(unstableColor(), 2 * s);
        g.DrawLine(&in, 6 * s, row + rowHeight * 0.35f, 20 * s, row + rowHeight * 0.35f);
        g.DrawLine(&out, 6 * s, row + rowHeight * 0.7f, 20 * s, row + rowHeight * 0.7f);
        line(L"\\text{Section arrows: nearby states move in along green }(|\\mu|<1)\\text{ and out along red }(|\\mu|>1)");
    }
}

void TorusLegend::paint(HDC target) {
    RECT rect{};
    GetClientRect(window_, &rect);
    if (rect.right <= 0 || rect.bottom <= 0) return;
    HDC memory = CreateCompatibleDC(target);
    HBITMAP bitmap = CreateCompatibleBitmap(target, rect.right, rect.bottom);
    const auto old = SelectObject(memory, bitmap);
    {
        Gdiplus::Graphics g(memory);
        draw(g, rect.right, rect.bottom);
    }
    BitBlt(target, 0, 0, rect.right, rect.bottom, memory, 0, 0, SRCCOPY);
    SelectObject(memory, old);
    DeleteObject(bitmap);
    DeleteDC(memory);
}

LRESULT CALLBACK TorusLegend::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<TorusLegend*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<TorusLegend*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (!self) return DefWindowProcW(window, message, wparam, lparam);
    const auto hit = [&]() -> std::size_t {
        const float x = float(GET_X_LPARAM(lparam)), y = float(GET_Y_LPARAM(lparam));
        for (std::size_t i = 0; i < self->boxes_.size(); ++i) if (self->boxes_[i].Contains(x, y)) return i;
        return std::size_t(-1);
    };
    const auto link = [&]() -> std::optional<std::size_t> {
        const float x = float(GET_X_LPARAM(lparam)), y = float(GET_Y_LPARAM(lparam));
        for (const auto& [box, i] : self->links_) if (box.Contains(x, y)) return i;
        return {};
    };
    switch (message) {
    case WM_ERASEBKGND: return 1;
    case WM_PAINT: {
        PAINTSTRUCT paint{};
        const HDC dc = BeginPaint(window, &paint);
        self->paint(dc);
        EndPaint(window, &paint);
        return 0;
    }
    case WM_PRINTCLIENT: self->paint(reinterpret_cast<HDC>(wparam)); return 0;
    case WM_MOUSEMOVE: {
        const auto over = link();
        SetCursor(LoadCursorW(nullptr, over || hit() < std::size(kOptions) ? IDC_HAND : IDC_ARROW));
        if (over != self->hot_) {
            self->hot_ = over;
            InvalidateRect(window, nullptr, FALSE);
            TRACKMOUSEEVENT track{sizeof(track), TME_LEAVE, window, 0};
            TrackMouseEvent(&track);
        }
        return 0;
    }
    case WM_MOUSELEAVE:
        if (std::exchange(self->hot_, std::nullopt)) InvalidateRect(window, nullptr, FALSE);
        return 0;
    case WM_LBUTTONDOWN: case WM_LBUTTONDBLCLK:
        if (const auto i = hit(); i < std::size(kOptions)) {
            auto& value = (*self->display_).*kOptions[i].value;
            value = !value;
            InvalidateRect(window, nullptr, FALSE);
            if (self->changed_) self->changed_(kOptions[i].data && value);
        } else if (const auto over = link(); over && self->data_ && self->go_) {
            const auto event = self->data_->bifurcations[*over];
            if (!event.ordinates.empty()) self->go_(event.parameter, event.ordinates.front());
        }
        return 0;
    default: return DefWindowProcW(window, message, wparam, lparam);
    }
}

}  // namespace dsl
