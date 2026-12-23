#include "SectionPlot.hpp"
#include "PlotView.hpp"
#include "SweepPlotTicks.hpp"
#include "TorusOrbitStyle.hpp"

#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/SweepLabels.hpp"

#include <dynsyslab/core/Settings.hpp>

#include <windowsx.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iterator>
#include <sstream>

namespace dsl {
namespace {

constexpr wchar_t kClassName[] = L"DynSysLabSectionPlot";
constexpr double kTau = 6.283185307179586;

constexpr double kWheelPerUnit = 0.00125;   // as the bifurcation diagram
constexpr UINT_PTR kKeyTimer = 1;

// k pi / 4.
std::wstring piText(int k) {
    if (k == 0) return L"0";
    int over = 4, n = std::abs(k);
    while (n % 2 == 0 && over > 1) { n /= 2; over /= 2; }
    return (k < 0 ? L"-" : L"") + (n == 1 ? std::wstring{} : std::to_wstring(n)) + L"\\pi" + (over == 1 ? std::wstring{} : L"/" + std::to_wstring(over));
}

std::wstring stateLabel(std::size_t index, bool angle) {
    if (angle) return L"\\theta";
    return index == 1 ? L"\\dot{\\theta}" : L"x_{" + std::to_wstring(index) + L"}";
}

}  // namespace

bool SectionPlot::registerClass(HINSTANCE instance) {
    WNDCLASSEXW type{sizeof(type)};
    type.style = CS_HREDRAW | CS_VREDRAW | CS_DBLCLKS;
    type.lpfnWndProc = procedure;
    type.hInstance = instance;
    type.lpszClassName = kClassName;
    if (RegisterClassExW(&type)) return true;
    return GetLastError() == ERROR_CLASS_ALREADY_EXISTS;
}

bool SectionPlot::create(HWND parent) {
    if (!registerClass(GetModuleHandleW(nullptr))) return false;
    window_ = CreateWindowExW(0, kClassName, L"Poincare section of the selected trajectory and its periodic orbits",
        WS_CHILD | WS_VISIBLE | WS_CLIPSIBLINGS, 0, 0, 0, 0, parent, nullptr, GetModuleHandleW(nullptr), this);
    return window_ != nullptr;
}

void SectionPlot::setData(std::shared_ptr<const TorusSectionData> data) {
    data_ = std::move(data);
    InvalidateRect(window_, nullptr, FALSE);
}

void SectionPlot::setRange(std::optional<std::pair<double, double>> range) {
    range_ = range;
    InvalidateRect(window_, nullptr, FALSE);
}

void SectionPlot::setAngle(double driveAngle) {
    angle_ = driveAngle;
    InvalidateRect(window_, nullptr, FALSE);
}

void SectionPlot::setMessage(std::wstring message) {
    data_.reset();
    message_ = std::move(message);
    InvalidateRect(window_, nullptr, FALSE);
}

Gdiplus::RectF SectionPlot::plotArea(int width, int height) const {
    const float scale = std::clamp(float(height) / 330.0f, 0.8f, 1.6f);
    const float left = 66 * scale, right = 26 * scale, top = 26 * scale, bottom = 34 * scale;
    return {left, top, std::max(40.0f, width - left - right), std::max(40.0f, height - top - bottom)};
}

Gdiplus::RectF SectionPlot::plotArea() const {
    RECT rect{};
    GetClientRect(window_, &rect);
    return plotArea(rect.right, rect.bottom);
}

SweepView SectionPlot::home() const {
    if (!data_) return {};
    const auto [low, high] = range_ ? *range_ : data_->rateRange();
    const double pad = 0.08 * (high - low);
    return {-data_->wrap / 2, data_->wrap / 2, low - pad, high + pad};
}

void SectionPlot::draw(Gdiplus::Graphics& g, int width, int height) {
    g.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    g.SetTextRenderingHint(Gdiplus::TextRenderingHintClearTypeGridFit);
    Gdiplus::SolidBrush background(theme::color(theme::plotBackground));
    g.FillRectangle(&background, 0, 0, width, height);
    if (!data_) {
        Gdiplus::Font font(L"Segoe UI", 15, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
        Gdiplus::SolidBrush ink(theme::color(theme::muted));
        Gdiplus::StringFormat centred;
        centred.SetAlignment(Gdiplus::StringAlignmentCenter);
        centred.SetLineAlignment(Gdiplus::StringAlignmentCenter);
        g.DrawString(message_.c_str(), -1, &font, {8, 0, std::max(1.0f, width - 16.0f), float(height)}, &centred, &ink);   // over lines when narrow
        return;
    }
    const auto& d = *data_;
    const float scale = std::clamp(float(height) / 330.0f, 0.8f, 1.6f);
    const Gdiplus::RectF plot = plotArea(width, height);
    const float left = plot.X;
    const auto [xLow, xHigh, yLow, yHigh] = view();
    const float turn = float(d.wrap / (xHigh - xLow) * plot.Width);   // one turn of the angle in pixels
    const auto px = [&, xLow = xLow, xHigh = xHigh](double x) { return float(plot.X + (sweepWrappedValue(x, xLow, d.wrap) - xLow) / (xHigh - xLow) * plot.Width); };
    // What reaches over the end of the range is drawn at its other end too.
    const auto copies = [&](float x, float reach, auto&& at) {
        if (x - reach < plot.GetRight()) at(x);
        if (x - turn + reach > plot.X) at(x - turn);
        if (x + turn - reach < plot.GetRight()) at(x + turn);
    };
    const auto py = [&, yLow = yLow, yHigh = yHigh](double y) { return float(plot.Y + plot.Height - (y - yLow) / (yHigh - yLow) * plot.Height); };

    Gdiplus::Pen grid(theme::color(theme::plotGrid), 1.0f), frame(theme::color(theme::plotBorder), 1.2f);
    const float label = 12.5f * scale;
    forSweepTicks(yLow, yHigh, plot.Height, 55 * scale, [&](double y, double step) {
        g.DrawLine(&grid, plot.X, py(y), plot.X + plot.Width, py(y));
        drawMathTextPixels(g, sweepNumberText(std::abs(y) < step * 1e-9 ? 0.0 : y, SweepPlot::decimals(step)),
                           {0, py(y) - 9 * scale, left - 6 * scale, 18 * scale}, label, theme::plotText, Gdiplus::StringAlignmentFar);
    });
    const auto angleTick = [&, xLow = xLow, xHigh = xHigh](double value, const std::wstring& text) {
        const float x = float(plot.X + (value - xLow) / (xHigh - xLow) * plot.Width);
        g.DrawLine(&grid, x, plot.Y, x, plot.Y + plot.Height);
        drawMathTextPixels(g, text, {x - 40 * scale, plot.Y + plot.Height + 3, 80 * scale, 18 * scale}, label, theme::plotText,
                           Gdiplus::StringAlignmentCenter);
    };
    if (const double eighth = d.wrap / 8; xHigh - xLow > 2.9 * eighth) {   // multiples of pi/4, of pi/2 over more than half a turn
        const int every = xHigh - xLow > 4.1 * eighth ? 2 : 1;
        for (int k = int(std::ceil(xLow / eighth - 1e-6)); k <= xHigh / eighth + 1e-6; ++k) {
            const int turned = ((k + 4) % 8 + 8) % 8 - 4;              // -pi to pi; the upper end reads pi
            if (k % every == 0) angleTick(k * eighth, piText(turned == -4 && k > 0 ? 4 : turned));
        }
    } else {                                                          // decimals, as the bifurcation diagram
        forSweepValueTicks(xLow, xHigh, plot.Width, 90 * scale, d.wrap, [&](double value, double step, int end) {
            angleTick(value, end ? piText(end < 0 ? -4 : 4) : sweepNumberText(sweepWrappedValue(value, -d.wrap / 2, d.wrap), SweepPlot::decimals(step)));
        });
    }
    g.DrawRectangle(&frame, plot);
    drawMathTextPixels(g, stateLabel(d.component, true), {plot.X, plot.Y + plot.Height + 16 * scale, plot.Width, 20 * scale}, 15 * scale,
                       theme::plotText, Gdiplus::StringAlignmentCenter);
    drawMathTextPixels(g, stateLabel(d.rateComponent(), false), {0, plot.Y + plot.Height / 2 - 12 * scale, 24 * scale, 24 * scale},
                       15 * scale, theme::plotText, Gdiplus::StringAlignmentCenter);   // beside its axis, clear of the tick labels
    {
        std::wostringstream title;
        title << L"\\text{Poincar\u00e9 section, }\\psi=" << std::fixed << std::setprecision(3)
              << std::fmod(std::fmod(angle_, kTau) + kTau, kTau) / 3.14159265358979323846 << L"\\,\\pi";
        drawMathTextPixels(g, title.str(), {plot.X, plot.Y - 22 * scale, plot.Width, 20 * scale}, 14 * scale,
                           theme::plotText, Gdiplus::StringAlignmentCenter);
    }
    const auto clip = g.Save();
    g.SetClip(plot, Gdiplus::CombineModeIntersect);
    const double fraction = d.fraction(angle_);
    const std::size_t rate = d.rateComponent();
    const auto colours = d.colours();

    // Basins, behind everything: the sweep's section only, since those of another phase are other sets of states.
    if (const auto& b = d.basins; d.display->basins && !b.labels.empty()) {
        if (std::abs(std::remainder(angle_ - d.drivePhase, kTau)) < 0.02) {
            std::vector<std::uint32_t> tints;   // each attractor's own colour, pale
            for (std::size_t i = 0; i < d.attractors.size(); ++i) {
                const auto c = attractorColor(d, colours.get(), i, 0);
                const auto pale = [](unsigned v) { return std::uint32_t(255 - (255 - v) * 0.26); };
                tints.push_back(0xff000000u | pale(c.GetR()) << 16 | pale(c.GetG()) << 8 | pale(c.GetB()));
            }
            std::vector<std::uint32_t> cells(b.labels.size());
            for (std::size_t j = 0; j < b.rows; ++j)
                for (std::size_t i = 0; i < b.columns; ++i) {
                    const int label = b.labels[j * b.columns + i];
                    cells[(b.rows - 1 - j) * b.columns + i] = label < 0 || std::size_t(label) >= tints.size() ? 0xffa9adb3 : tints[std::size_t(label)];
                }
            Gdiplus::Bitmap image(INT(b.columns), INT(b.rows), INT(b.columns * 4), PixelFormat32bppARGB, reinterpret_cast<BYTE*>(cells.data()));
            const auto before = g.Save();
            g.SetInterpolationMode(Gdiplus::InterpolationModeNearestNeighbor);
            g.SetPixelOffsetMode(Gdiplus::PixelOffsetModeHalf);
            const float start = float(plot.X + (-d.wrap / 2 - xLow) / (xHigh - xLow) * plot.Width);
            for (int copy = int(std::floor((plot.X - start) / turn)); start + float(copy) * turn < plot.GetRight(); ++copy)
                g.DrawImage(&image, Gdiplus::RectF(start + float(copy) * turn, py(b.high), turn, py(b.low) - py(b.high)), 0, 0,
                            float(b.columns), float(b.rows), Gdiplus::UnitPixel);
            g.Restore(before);
        } else
            drawMathTextPixels(g, L"\\text{Basins: at the diagram's phase only}", {plot.X, plot.Y + 4 * scale, plot.Width - 6 * scale, 18 * scale}, 12 * scale,
                               theme::muted, Gdiplus::StringAlignmentFar);
    }

    // All phases: where these points go as the plane turns, the whole curve in light dashes behind the points (an irregular one
    // over its last periods). A run follows the angle across the seam and is drawn again one turn away where that is in view.
    if (d.display->phases) {
        const auto style = [](const char* name) { return float(dynsyslab::core::settings::number("torus-sections", std::string("display.phase_lines.") + name)); };
        const float lineWidth = style("width");
        const float pattern[]{style("dash") / lineWidth, style("gap") / lineWidth};   // GDI+ counts in pen widths
        const auto opacity = BYTE(std::clamp(255 * style("opacity"), 0.0f, 255.0f));
        const auto trace = [&](const SectionGrid& states, auto&& colorOf) {
            const std::size_t periods = states.periods(), first = periods > 40 ? periods - 40 : 0;
            for (std::size_t k = first; k < periods; ++k) {
                const auto color = colorOf(k);
                Gdiplus::Pen pen(Gdiplus::Color(opacity, color.GetR(), color.GetG(), color.GetB()), lineWidth * scale);
                pen.SetDashPattern(pattern, 2);
                std::vector<Gdiplus::PointF> run;
                float least = 1e30f, greatest = -1e30f;
                for (std::size_t j = 0; j <= states.phases; ++j) {
                    const auto* state = states.states.data() + (k * states.phases + j) * states.dimension;
                    float x = px(state[d.component]);
                    if (!run.empty()) x -= turn * std::round((x - run.back().X) / turn);
                    run.emplace_back(x, py(state[rate]));
                    least = std::min(least, x);
                    greatest = std::max(greatest, x);
                }
                const int from = int(std::ceil((plot.X - greatest) / turn)), to = int(std::floor((plot.GetRight() - least) / turn));
                for (int copy = from; copy <= to && run.size() > 1; ++copy) {
                    auto shifted = run;
                    for (auto& p : shifted) p.X += float(copy) * turn;
                    g.DrawLines(&pen, shifted.data(), INT(shifted.size()));
                }
            }
        };
        for (std::size_t i = 0; i < d.attractors.size(); ++i)
            if (d.drawn(d.attractors[i])) trace(d.attractors[i].grid, [&](std::size_t k) { return attractorColor(d, colours.get(), i, k); });
        for (std::size_t i = 0; i < d.orbits.size(); ++i)
            if (d.drawn(d.orbits[i]) && !d.orbits[i].attractor) trace(d.orbits[i].loop, [&](std::size_t k) { return orbitColor(d, colours.get(), i, k); });
    }

    // The attractors' section points (a chaotic attractor shows its cross-section).
    for (std::size_t i = 0; i < d.attractors.size(); ++i) {
        if (!d.drawn(d.attractors[i])) continue;
        const bool selected = d.attractors[i].selected;
        const bool periodic = selected && std::any_of(d.orbits.begin(), d.orbits.end(), [](const auto& o) { return o.selected; });
        const float r = (periodic ? 5.0f : selected ? 2.4f : 2.0f) * scale;
        std::size_t period = 0;
        for (const auto& q : d.attractors[i].grid.section(fraction)) {
            Gdiplus::SolidBrush dot(attractorColor(d, colours.get(), i, period++));
            copies(px(q[d.component]), r, [&](float x) { g.FillEllipse(&dot, x - r, py(q[rate]) - r, 2 * r, 2 * r); });
        }
    }
    // Eigen-directions of the orbits shown, then their markers on top.
    if (d.display->directions) for (const auto& orbit : d.orbits) {
        if (!d.drawn(orbit) && !(orbit.selected && d.selectedDrawn())) continue;
        const auto points = orbit.loop.section(fraction);
        for (const auto& direction : orbit.directions) {
            const bool stable = std::abs(direction.multiplier) < 1;
            Gdiplus::Pen arrow(stable ? stableColor() : unstableColor(), 1.6f * scale);
            for (std::size_t k = 0; k < points.size(); ++k) {
                const auto v = direction.field.stateAt(double(k) + fraction);
                double sx = v[d.component] / (xHigh - xLow) * plot.Width, sy = -v[rate] / (yHigh - yLow) * plot.Height;
                const double length = std::hypot(sx, sy);
                if (!(length > 1e-300)) continue;
                const double reach = 26.0 * scale;
                sx *= reach / length; sy *= reach / length;
                const float cy = py(points[k][rate]);
                copies(px(points[k][d.component]), float(reach), [&](float cx) {
                g.DrawLine(&arrow, cx - float(sx), cy - float(sy), cx + float(sx), cy + float(sy));
                // Arrowheads: pointing inward along a stable direction, outward along an unstable one.
                for (const int end : {-1, 1}) {
                    const double ux = end * sx / reach * (stable ? -1 : 1), uy = end * sy / reach * (stable ? -1 : 1);
                    const float tx = cx + float(end * sx), ty = cy + float(end * sy);
                    const float h = 6.0f * scale;
                    g.DrawLine(&arrow, tx, ty, tx - float(h * (ux * 0.87 - uy * 0.5)), ty - float(h * (uy * 0.87 + ux * 0.5)));
                    g.DrawLine(&arrow, tx, ty, tx - float(h * (ux * 0.87 + uy * 0.5)), ty - float(h * (uy * 0.87 - ux * 0.5)));
                }
                });
            }
        }
    }
    for (std::size_t i = 0; i < d.orbits.size(); ++i) {
        if (!d.drawn(d.orbits[i])) continue;
        std::size_t period = 0;
        for (const auto& q : d.orbits[i].loop.section(fraction)) {
            const auto color = orbitColor(d, colours.get(), i, period++);
            copies(px(q[d.component]), 5.5f * scale, [&](float x) { drawOrbitMarker(g, d.orbits[i], x, py(q[rate]), 5.5f * scale, color); });
        }
    }
    if (drag_ && drag_->box) {
        Gdiplus::Pen edge(theme::color(theme::accentStrong), 1.4f);
        Gdiplus::SolidBrush inside(theme::color(theme::accentStrong, 30));
        const auto& [a, b, from, box, moved] = *drag_;
        const Gdiplus::RectF r(float(std::min(a.x, b.x)), float(std::min(a.y, b.y)), float(std::abs(a.x - b.x)), float(std::abs(a.y - b.y)));
        g.FillRectangle(&inside, r);
        g.DrawRectangle(&edge, r);
    }
    g.Restore(clip);
}

void SectionPlot::paint(HDC target) {
    RECT rect{};
    GetClientRect(window_, &rect);
    const int width = rect.right - rect.left, height = rect.bottom - rect.top;
    if (width <= 0 || height <= 0) return;
    HDC memory = CreateCompatibleDC(target);
    HBITMAP bitmap = CreateCompatibleBitmap(target, width, height);
    const auto old = SelectObject(memory, bitmap);
    {
        Gdiplus::Graphics g(memory);
        draw(g, width, height);
    }
    BitBlt(target, 0, 0, width, height, memory, 0, 0, SRCCOPY);
    SelectObject(memory, old);
    DeleteObject(bitmap);
    DeleteDC(memory);
}

void SectionPlot::remember() {
    history_.push_back(view_);
    if (history_.size() > 50) history_.erase(history_.begin());
}

void SectionPlot::show(SweepView view) {
    keepToOneTurn(view.x0, view.x1, data_ ? data_->wrap : 0.0);
    view_ = view;
    InvalidateRect(window_, nullptr, FALSE);
}

void SectionPlot::resetView() {
    if (!view_) return;
    remember();
    view_.reset();
    InvalidateRect(window_, nullptr, FALSE);
}

bool SectionPlot::back() {
    if (history_.empty()) return false;
    view_ = history_.back();
    history_.pop_back();
    InvalidateRect(window_, nullptr, FALSE);
    return true;
}

bool SectionPlot::wheel(POINT point, int delta, unsigned keys) {
    const auto plot = plotArea();
    if (!data_ || !delta || !plot.Contains(float(point.x), float(point.y))) return false;
    const auto axis = gesture::diagramWheelAxis(keys, false);
    auto view = this->view();
    // An outward step that reaches a whole turn uses the same reduced factor on both axes; there further ones change nothing.
    double factor = std::exp(-delta * kWheelPerUnit);
    const double span = view.x1 - view.x0;
    const bool whole = axis != gesture::Axis::y && factor > 1.0 && span * factor >= data_->wrap;
    if (whole) factor = data_->wrap / span;
    if (factor <= 1.0 + 1e-12 && whole) return true;
    if (const auto now = GetTickCount64(); true) {
        if (now - lastWheel_ > 600) remember();   // one step back for each turn of the wheel
        lastWheel_ = now;
    }
    const auto f = gesture::axisFactors(axis, factor);
    zoomAxis(view.x0 + (point.x - plot.X) / plot.Width * span, f.x, view.x0, view.x1);
    zoomAxis(view.y1 - (point.y - plot.Y) / plot.Height * (view.y1 - view.y0), f.y, view.y0, view.y1);
    if (whole) { view.x0 = -data_->wrap / 2; view.x1 = data_->wrap / 2; }
    show(view);
    return true;
}

gesture::Pointer SectionPlot::pointer(POINT point) const {
    using gesture::Pointer;
    if (drag_) return drag_->box ? Pointer::box : Pointer::move;
    if (!data_ || !plotArea().Contains(float(point.x), float(point.y))) return Pointer::arrow;
    const auto keys = gesture::modifiers();
    return keys & gesture::kShift ? Pointer::box : gesture::pointerFor(gesture::diagramWheelAxis(keys, false));
}

bool SectionPlot::input(UINT message, WPARAM wparam, LPARAM lparam) {
    POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
    const auto plot = plotArea();
    switch (message) {
    case WM_MOUSEWHEEL:
        ScreenToClient(window_, &point);
        (void)wheel(point, GET_WHEEL_DELTA_WPARAM(wparam), gesture::modifiers(GET_KEYSTATE_WPARAM(wparam)));
        return true;
    case WM_LBUTTONDOWN:
        SetFocus(window_);
        if (!data_ || !plot.Contains(float(point.x), float(point.y))) return true;
        drag_ = Drag{point, point, view(), (wparam & MK_SHIFT) != 0, false};
        SetCapture(window_);
        gesture::show(pointer(point));
        return true;
    case WM_MOUSEMOVE:
        keys_.watch(window_, kKeyTimer);
        if (drag_ && (point.x != drag_->now.x || point.y != drag_->now.y)) {
            if (!drag_->moved && !drag_->box) remember();
            drag_->moved = true;
            drag_->now = point;
            if (drag_->box) InvalidateRect(window_, nullptr, FALSE);
            else {
                auto to = drag_->view;
                const double dx = (point.x - drag_->start.x) / plot.Width * (to.x1 - to.x0), dy = (point.y - drag_->start.y) / plot.Height * (to.y1 - to.y0);
                show({to.x0 - dx, to.x1 - dx, to.y0 + dy, to.y1 + dy});
            }
        }
        gesture::show(pointer(point));
        return true;
    case WM_LBUTTONUP: {
        const auto drag = std::exchange(drag_, {});
        if (GetCapture() == window_) ReleaseCapture();
        if (!drag) return true;
        if (drag->box && std::abs(point.x - drag->start.x) > 6 && std::abs(point.y - drag->start.y) > 6) {
            const auto x = [&](LONG at) { return drag->view.x0 + (std::clamp(float(at), plot.X, plot.GetRight()) - plot.X) / plot.Width * (drag->view.x1 - drag->view.x0); };
            const auto y = [&](LONG at) { return drag->view.y1 - (std::clamp(float(at), plot.Y, plot.GetBottom()) - plot.Y) / plot.Height * (drag->view.y1 - drag->view.y0); };
            remember();
            show({x(std::min(point.x, drag->start.x)), x(std::max(point.x, drag->start.x)), y(std::max(point.y, drag->start.y)), y(std::min(point.y, drag->start.y))});
        }
        InvalidateRect(window_, nullptr, FALSE);
        gesture::show(pointer(point));
        return true;
    }
    case WM_CAPTURECHANGED: drag_.reset(); InvalidateRect(window_, nullptr, FALSE); return true;
    case WM_LBUTTONDBLCLK: resetView(); return true;
    case WM_XBUTTONDOWN: return GET_XBUTTON_WPARAM(wparam) == XBUTTON1 && back();
    case WM_KEYDOWN:
        if (wparam == VK_BACK) return back();
        if (wparam == VK_HOME) { resetView(); return true; }
        return false;
    case WM_TIMER:
        if (wparam != kKeyTimer) return false;
        if (keys_.changed(window_, kKeyTimer)) { GetCursorPos(&point); ScreenToClient(window_, &point); gesture::show(pointer(point)); }
        return true;
    default: return gesture::altAlone(message, wparam, lparam);
    }
}

LRESULT CALLBACK SectionPlot::procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* self = reinterpret_cast<SectionPlot*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        self = static_cast<SectionPlot*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        self->window_ = window;
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(self));
    }
    if (!self) return DefWindowProcW(window, message, wparam, lparam);
    if (message == WM_ERASEBKGND) return 1;
    if (message == WM_PAINT) {
        PAINTSTRUCT paint{};
        const HDC dc = BeginPaint(window, &paint);
        self->paint(dc);
        EndPaint(window, &paint);
        return 0;
    }
    if (message == WM_PRINTCLIENT) { self->paint(reinterpret_cast<HDC>(wparam)); return 0; }
    if (message == WM_SIZE) { InvalidateRect(window, nullptr, FALSE); return 0; }
    if (self->input(message, wparam, lparam)) return 0;
    return DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace dsl
