#include "ClusterToolStrip.hpp"

#include "dynsyslab_compute/PanelCommon.hpp"
#include "dynsyslab_compute/SolveJobPane.hpp"
#include "dynsyslab_viewer/BoardButton.hpp"

#include <commctrl.h>
#include <gdiplus.h>

#include <algorithm>
#include <cmath>
#include <iterator>
#include <string>
#include <vector>

namespace dsl::compute {
namespace core = dynsyslab::core;
namespace {

constexpr int kStructureFirstId = 5277;   // to 5279: the toggles of what the board shows (SolverPanel.hpp lists the ids)
constexpr const wchar_t* kStructureNames[]{L"Equilibria", L"Manifolds", L"Field"};
constexpr const wchar_t* kStructureTips[]{L"Equilibria: filled stable, open unstable, a cross for a saddle",
    L"Separatrices: the stable and unstable manifolds of saddles; a closed curve when the system has no damping", L"Vector field: arrows of the flow's direction"};

constexpr const wchar_t* kNames[]{L"Line", L"Circle", L"Ellipse", L"Star",
    L"Uniform", L"Gaussian", L"Exponential", L"Triangular"};
constexpr const wchar_t* kTips[]{L"Line", L"Circle", L"Ellipse", L"Star",
    L"Uniform: every place equally likely", L"Gaussian: around a mean", L"Exponential: falling away from a start",
    L"Triangular: around a peak, with ends"};

// Each icon is the curve itself in a box two wide and two high, y up: the shapes, and the graphs of the densities.
std::vector<Gdiplus::PointF> outline(int icon) {
    std::vector<Gdiplus::PointF> path;
    const auto add = [&](double x, double y) { path.push_back({float(x), float(y)}); };
    if (icon < 4) {
        core::CurveSpecification s;
        s.shape = static_cast<core::CurveShape>(icon);
        s.aspect = 0.55;
        s.angle = icon == 0 ? 0.6 : icon == 3 ? 1.5707963267948966 : 0;
        const core::CurveDistribution curve(s);
        for (int k = 0; k <= 120; ++k) { const auto p = curve.point(curve.length() * (k == 120 && curve.closed() ? 0 : k) / 120); add(p[0], p[1]); }
        return path;
    }
    constexpr double base = -0.8, top = 0.85;
    if (icon == 4) { add(-0.9, base); add(-0.9, 0.2); add(0.9, 0.2); add(0.9, base); }
    if (icon == 5) for (int k = 0; k <= 60; ++k) { const double x = -1 + k / 30.0; add(x, base + (top - base) * std::exp(-0.5 * std::pow(x / 0.33, 2))); }
    if (icon == 6) { add(-0.7, base); for (int k = 0; k <= 60; ++k) { const double x = -0.7 + 1.7 * k / 60; add(x, base + (top - base) * std::exp(-(x + 0.7) / 0.45)); } }
    if (icon == 7) { add(-0.85, base); add(0, top); add(0.85, base); }
    return path;
}

}  // namespace

bool ClusterToolStrip::create(HWND parent, const dsl::theme::Fonts& fonts, int firstId, Events events) {
    parent_ = parent; firstId_ = firstId; events_ = std::move(events);
    tips_ = CreateWindowExW(WS_EX_TOPMOST, TOOLTIPS_CLASSW, nullptr, WS_POPUP | TTS_ALWAYSTIP | TTS_NOPREFIX, 0, 0, 0, 0, parent, nullptr,
        GetModuleHandleW(nullptr), nullptr);
    for (int k = 0; k < 8; ++k) {
        icons_[k] = makeButton(parent, firstId + k, kNames[k], fonts.body);
        if (!icons_[k]) return false;
        TOOLINFOW tip{sizeof(TOOLINFOW)};
        tip.uFlags = TTF_IDISHWND | TTF_SUBCLASS;
        tip.hwnd = parent;
        tip.uId = reinterpret_cast<UINT_PTR>(icons_[k]);
        tip.lpszText = const_cast<wchar_t*>(kTips[k]);
        SendMessageW(tips_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&tip));
    }
    for (int k = 0; k < 3; ++k) {
        toggles_[k] = makeButton(parent, kStructureFirstId + k, kStructureNames[k], fonts.body);
        if (!toggles_[k]) return false;
        TOOLINFOW tip{sizeof(TOOLINFOW)};
        tip.uFlags = TTF_IDISHWND | TTF_SUBCLASS;
        tip.hwnd = parent;
        tip.uId = reinterpret_cast<UINT_PTR>(toggles_[k]);
        tip.lpszText = const_cast<wchar_t*>(kStructureTips[k]);
        SendMessageW(tips_, TTM_ADDTOOLW, 0, reinterpret_cast<LPARAM>(&tip));
    }
    caption_ = makeLabel(parent, L"Points", fonts.caption);
    points_ = makeScientificInlineValue(parent, firstId + 8, L"20", fonts.body);
    hint_ = makeLabel(parent, L"", fonts.caption);
    show(false);
    return tips_ && caption_ && points_ && hint_;
}

void ClusterToolStrip::show(bool visible) {
    const int command = visible ? SW_SHOW : SW_HIDE;
    for (HWND item : icons_) ShowWindow(item, command);
    for (HWND item : toggles_) ShowWindow(item, command);
    for (HWND item : {caption_, points_, hint_}) ShowWindow(item, command);
}

int ClusterToolStrip::iconWidth() const { return 4 * scalePixels(parent_, int(dsl::boardbutton::kCellWidth)); }

void ClusterToolStrip::layout(int x, int y, int width, int rowHeight, int rowGap) {
    const int cell = scalePixels(parent_, int(dsl::boardbutton::kCellWidth)), tall = scalePixels(parent_, int(dsl::boardbutton::kHeight)) + 2;
    for (int k = 0; k < 8; ++k)
        MoveWindow(icons_[k], x + k % 4 * cell, y + k / 4 * (rowHeight + rowGap) + (rowHeight - tall) / 2, cell, tall, TRUE);
    const int labelH = scalePixels(parent_, 15), labelY = y + (rowHeight - labelH) / 2, captionW = scalePixels(parent_, 42), valueW = scalePixels(parent_, 52);
    int at = x + iconWidth() + scalePixels(parent_, 4);
    const int addW = scalePixels(parent_, 78);
    MoveWindow(GetDlgItem(parent_, kAddClusterId), at, y + (rowHeight - tall) / 2, addW, tall, TRUE);
    at += addW + scalePixels(parent_, 10);
    MoveWindow(caption_, at, labelY, captionW, labelH, TRUE);
    at += captionW;
    MoveWindow(points_, at, y, valueW, rowHeight, TRUE);
    at += valueW + scalePixels(parent_, 10);
    for (HWND toggle : toggles_) { MoveWindow(toggle, at, y + (rowHeight - tall) / 2, cell, tall, TRUE); at += cell; }
    at += scalePixels(parent_, 8);
    MoveWindow(hint_, at, labelY, std::max(1, x + width - at), labelH, TRUE);
}

bool ClusterToolStrip::command(int id, int notification) {
    if (id >= kStructureFirstId && id < kStructureFirstId + 3) {
        if (notification != BN_CLICKED) return true;
        const auto k = static_cast<std::size_t>(id - kStructureFirstId);
        on_[k] = !on_[k];
        InvalidateRect(toggles_[k], nullptr, FALSE);
        if (events_.structures) events_.structures();
        return true;
    }
    const int icon = id - firstId_;
    if (icon < 0 || icon > 8) return false;
    if (icon == 8 || notification != BN_CLICKED) return true;
    if (icon < 4) tool_.shape = static_cast<core::CurveShape>(icon);
    else tool_.law = static_cast<core::CurveLaw>(icon - 4);
    for (HWND item : icons_) InvalidateRect(item, nullptr, FALSE);
    hint();
    if (events_.changed) events_.changed(tool_);
    return true;
}

std::size_t ClusterToolStrip::points() const {
    try { return std::size_t(std::clamp(std::round(std::stod(utf8Text(points_))), 1.0, 100000.0)); } catch (const std::exception&) { return 20; }
}

void ClusterToolStrip::setStage(dsl::ClusterStage stage) {
    stage_ = stage;
    hint();
}

void ClusterToolStrip::hint() {
    const wchar_t* text = L"";
    switch (stage_) {
    case dsl::ClusterStage::none: break;
    case dsl::ClusterStage::centre: text = L"Click where the centre goes. Esc cancels."; break;
    case dsl::ClusterStage::shape:
        text = tool_.shape == core::CurveShape::ellipse ? L"Move to size and turn it, wheel for its width, Shift for an axis. Click to fix."
            : L"Move to size and turn it, Shift for an axis. Click to fix."; break;
    case dsl::ClusterStage::place:
        text = tool_.law == core::CurveLaw::uniform ? L"Click to add the points." : tool_.law == core::CurveLaw::gaussian ? L"Move to place the mean. Click to fix."
            : tool_.law == core::CurveLaw::exponential ? L"Move to place the start. Click to fix." : L"Move to place the peak. Click to fix."; break;
    case dsl::ClusterStage::spread:
        text = tool_.law == core::CurveLaw::gaussian ? L"Move to set the standard deviation. Click to add the points."
            : tool_.law == core::CurveLaw::exponential ? L"Move to set how far it reaches, and which way. Click to add the points."
            : L"Move to set the half width. Click to add the points."; break;
    }
    if (windowText(hint_) != text) SetWindowTextW(hint_, text);
}

bool ClusterToolStrip::draw(const DRAWITEMSTRUCT& item) const {
    if (item.CtlID >= UINT(kStructureFirstId) && item.CtlID < UINT(kStructureFirstId + 3)) return drawToggle(item);
    const int icon = static_cast<int>(item.CtlID) - firstId_;
    const bool add = item.CtlID == UINT(kAddClusterId);
    if (!add && (icon < 0 || icon > 7)) return false;
    const bool in = add ? drawing() : icon < 4 ? static_cast<int>(tool_.shape) == icon : static_cast<int>(tool_.law) == icon - 4;
    const RECT& area = item.rcItem;
    Gdiplus::Graphics graphics(item.hDC);
    graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const float scale = scalePixels(item.hwndItem, 100) / 100.0f;
    Gdiplus::SolidBrush paper(dsl::theme::color(dsl::theme::background));
    graphics.FillRectangle(&paper, INT(area.left), INT(area.top), INT(area.right - area.left), INT(area.bottom - area.top));
    const bool pressed = in || (item.itemState & ODS_SELECTED);
    const Gdiplus::RectF face(area.left + scale, area.top + scale, area.right - area.left - 2 * scale - 1, area.bottom - area.top - 2 * scale - 1);
    dsl::boardbutton::drawFace(graphics, face, scale, pressed);
    if (item.itemState & ODS_FOCUS) {
        Gdiplus::Pen focus(dsl::theme::color(dsl::theme::focus), scale);
        graphics.DrawRectangle(&focus, face.X + 3 * scale, face.Y + 3 * scale, face.Width - 6 * scale, face.Height - 6 * scale);
    }
    if (add) {
        const HDC dc = graphics.GetHDC();
        SetBkMode(dc, TRANSPARENT);
        SetTextColor(dc, dsl::boardbutton::ink(pressed).ToCOLORREF());
        const auto old = SelectObject(dc, reinterpret_cast<HFONT>(SendMessageW(item.hwndItem, WM_GETFONT, 0, 0)));
        RECT where = area;
        DrawTextW(dc, windowText(item.hwndItem).c_str(), -1, &where, DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_NOPREFIX);
        SelectObject(dc, old);
        graphics.ReleaseHDC(dc);
        return true;
    }
    const float half = 0.31f * std::min<int>(area.right - area.left, area.bottom - area.top);
    const float x = (area.left + area.right) / 2.0f, y = (area.top + area.bottom) / 2.0f, stretch = icon < 4 ? 1.0f : 1.25f;
    auto path = outline(icon);
    for (auto& p : path) p = {x + half * stretch * p.X, y - half * p.Y};
    Gdiplus::Pen pen(dsl::boardbutton::ink(pressed), 1.45f * scale);
    pen.SetLineJoin(Gdiplus::LineJoinRound);
    graphics.DrawLines(&pen, path.data(), INT(path.size()));
    if (icon >= 4) {                   // the axis the density stands on
        Gdiplus::Pen axis(dsl::boardbutton::ink(false, false), scale);
        graphics.DrawLine(&axis, x - half * 1.35f, y + half * 0.8f, x + half * 1.35f, y + half * 0.8f);
    }
    return true;
}

// The toggles' icons, in the style of the others: a stable and an unstable equilibrium, the two crossing manifolds of a saddle, and arrows.
bool ClusterToolStrip::drawToggle(const DRAWITEMSTRUCT& item) const {
    const int kind = static_cast<int>(item.CtlID) - kStructureFirstId;
    const bool in = on_[static_cast<std::size_t>(kind)];
    const RECT& area = item.rcItem;
    Gdiplus::Graphics graphics(item.hDC);
    graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
    const float scale = scalePixels(item.hwndItem, 100) / 100.0f;
    Gdiplus::SolidBrush paper(dsl::theme::color(dsl::theme::background));
    graphics.FillRectangle(&paper, INT(area.left), INT(area.top), INT(area.right - area.left), INT(area.bottom - area.top));
    const bool pressed = in || (item.itemState & ODS_SELECTED);
    const Gdiplus::RectF face(area.left + scale, area.top + scale, area.right - area.left - 2 * scale - 1, area.bottom - area.top - 2 * scale - 1);
    dsl::boardbutton::drawFace(graphics, face, scale, pressed);
    if (item.itemState & ODS_FOCUS) {
        Gdiplus::Pen focus(dsl::theme::color(dsl::theme::focus), scale);
        graphics.DrawRectangle(&focus, face.X + 3 * scale, face.Y + 3 * scale, face.Width - 6 * scale, face.Height - 6 * scale);
    }
    const float half = 0.31f * std::min<int>(area.right - area.left, area.bottom - area.top);
    const float x = (area.left + area.right) / 2.0f, y = (area.top + area.bottom) / 2.0f;
    const auto ink = dsl::boardbutton::ink(pressed);
    Gdiplus::Pen pen(ink, 1.45f * scale);
    pen.SetLineJoin(Gdiplus::LineJoinRound);
    Gdiplus::SolidBrush fill(ink);
    const float r = 0.26f * half;
    if (kind == 0) {            // a filled dot and an open one
        graphics.FillEllipse(&fill, x - 0.55f * half - r, y - r, 2 * r, 2 * r);
        graphics.DrawEllipse(&pen, x + 0.55f * half - r, y - r, 2 * r, 2 * r);
    } else if (kind == 1) {     // a saddle's manifolds: one line through it, one across it
        graphics.DrawLine(&pen, x - 1.1f * half, y + 0.5f * half, x + 1.1f * half, y - 0.5f * half);
        Gdiplus::Pen across(ink, 1.45f * scale);
        across.SetDashStyle(Gdiplus::DashStyleDash);
        graphics.DrawLine(&across, x - 0.5f * half, y - 0.9f * half, x + 0.5f * half, y + 0.9f * half);
    } else {                    // two arrows
        for (const float row : {-0.45f, 0.45f}) {
            const float x0 = x - 0.95f * half, x1 = x + 0.95f * half, yy = y + row * half;
            graphics.DrawLine(&pen, x0, yy, x1, yy);
            graphics.DrawLine(&pen, x1 - 0.4f * half, yy - 0.3f * half, x1, yy);
            graphics.DrawLine(&pen, x1 - 0.4f * half, yy + 0.3f * half, x1, yy);
        }
    }
    return true;
}

}  // namespace dsl::compute
