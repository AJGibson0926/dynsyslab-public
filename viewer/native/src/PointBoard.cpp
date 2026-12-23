#include "PointBoardState.hpp"

#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/MathTextDrawing.hpp"
#include "dynsyslab_viewer/PlotGrid.hpp"
#include "dynsyslab_viewer/StateDomain.hpp"

#include <cmath>
#include <limits>
#include <windowsx.h>

namespace dsl {
using theme::scalePixels;
using namespace pointboard;
namespace {

constexpr wchar_t kClass[] = L"DynSysLabPointBoard";
void scrollTo(HWND window, State& state, long long requested) {
    const auto g = geometry(window, state);
    const auto width = std::min(g.count * g.stride, static_cast<std::size_t>(std::numeric_limits<int>::max()));
    state.scroll = static_cast<int>(std::clamp(requested, 0LL, std::max(0LL, static_cast<long long>(width) - g.width)));
    InvalidateRect(window, nullptr, FALSE);
}
// The pointer on the scroll bar: takes hold of the thumb, or pages towards it.
bool pressBar(HWND window, State& state, POINT pointer) {
    const auto grid = geometry(window, state);
    const auto bar = thumb(window, grid, state.scroll);
    if (IsRectEmpty(&bar) || pointer.y < grid.height - grid.bar) return false;
    if (pointer.x < bar.left) scrollTo(window, state, state.scroll - static_cast<long long>(grid.stride));
    else if (pointer.x >= bar.right) scrollTo(window, state, state.scroll + static_cast<long long>(grid.stride));
    else { state.barGrip = pointer.x - bar.left; SetCapture(window); InvalidateRect(window, nullptr, FALSE); }
    return true;
}
void dragBar(HWND window, State& state, POINT pointer) {
    const auto grid = geometry(window, state);
    const auto bar = thumb(window, grid, state.scroll);
    const double free = std::max(1L, grid.width - (bar.right - bar.left));
    scrollTo(window, state, static_cast<long long>((pointer.x - *state.barGrip) / free * (static_cast<double>(grid.count) * grid.stride - grid.width)));
}
void refresh(HWND window, const State& state, std::size_t index) {
    const auto area = tile(geometry(window, state), state.scroll, index);
    InvalidateRect(window, &area, FALSE);
}

constexpr double kPi = 3.14159265358979323846;
// Whether every coordinate that must be positive still is, and every angle is within a turn: the run can start there.
bool admissible(const State& state, const PointSet& points) {
    return std::all_of(points.begin(), points.end(), [&](const auto& point) {
        for (std::size_t k = 0; k < point.size(); ++k) {
            if (!std::isfinite(point[k]) || (k < state.positive.size() && state.positive[k] && point[k] <= 0)) return false;
            if (k < state.angle.size() && state.angle[k] && std::abs(point[k]) > kPi) return false;
        }
        return true;
    });
}
// A view of plot `axes` kept in the physical part of its axes: not past r = 0, no wider than a turn of an angle.
AxisLimits physical(const State& state, std::pair<std::size_t, std::size_t> axes, AxisLimits limits) {
    const auto kind = [&](std::size_t axis) {
        return axis < state.positive.size() && state.positive[axis] ? AxisKind::positive
            : axis < state.angle.size() && state.angle[axis] ? AxisKind::angle : AxisKind::plain;
    };
    constexpr double above = std::numeric_limits<double>::infinity();   // no point is ever below zero
    keepPhysical(kind(axes.first), limits.xMin, limits.xMax, above, true);
    if (axes.first != axes.second) keepPhysical(kind(axes.second), limits.yMin, limits.yMax, above, true);
    return limits;
}
bool held(int key) { return (GetKeyState(key) & 0x8000) != 0; }
// Whether the keys work on the curve; otherwise they work on the selected points.
bool curveTakesKeys(const State& state) { return state.content.curve.movable && !state.content.curve.path.empty(); }
bool pointsTakeKeys(const State& state) { return !state.content.starts && !state.content.points.empty(); }
bool similarity(bool middle) { return middle || (held(VK_CONTROL) && held(VK_MENU) && held(VK_SHIFT)); }

// The curve with `motion` still has every coordinate that must be positive above zero.
bool admissible(const State& state, const CurveMotion& motion) {
    PointSet moved;
    for (const auto& point : state.content.curve.path) moved.push_back(motion.apply(point));
    return admissible(state, moved);
}
// Whether the pointer is on the movable curve.
bool onCurve(HWND window, const State& state, const Navigation& where) {
    const auto& curve = state.content.curve;
    if (!curve.movable || curve.path.empty() || !where.index) return false;
    const double reach = scalePixels(window, curve.path.size() == 1 ? 11 : 7);
    const auto& plot = where.plot;
    const auto at = [&](const std::vector<double>& point) {
        return std::make_pair(plot.left + (point[where.axes.first] - plot.xMin) / (plot.xMax - plot.xMin) * plot.width,
            plot.top + (1 - (ordinate(point, where.axes) - plot.yMin) / (plot.yMax - plot.yMin)) * plot.height);
    };
    auto before = at(curve.path.front());
    for (std::size_t k = curve.path.size() == 1 ? 0 : 1; k < curve.path.size(); ++k) {
        const auto next = at(curve.path[k]);
        const double dx = next.first - before.first, dy = next.second - before.second, length = dx * dx + dy * dy;
        const double along = length > 0 ? std::clamp(((where.anchor.x - before.first) * dx + (where.anchor.y - before.second) * dy) / length, 0., 1.) : 0;
        if (std::hypot(before.first + along * dx - where.anchor.x, before.second + along * dy - where.anchor.y) <= reach) return true;
        before = next;
    }
    return false;
}
void updateCurveDrag(HWND window, State& state, POINT cursor) {
    const auto& drag = *state.curveDrag;
    const auto& plot = drag.plot;
    const auto& centre = state.content.curve.centre;
    const auto [x, y] = drag.axes;
    const GroupPlane plane{x, y, plot.width / (plot.xMax - plot.xMin), plot.height / (plot.yMax - plot.yMin)};
    const std::pair<double, double> to{plot.xMin + (cursor.x - plot.left) / plane.xScale, plot.yMin + (plot.top + plot.height - cursor.y) / plane.yScale};
    const bool point = state.content.curve.path.size() < 2, both = similarity(drag.middle);
    const auto action = point ? gesture::Action::move : both ? gesture::Action::turn : gesture::objectDrag(gesture::modifiers());
    CurveMotion motion{x, y, centre};
    if (action == gesture::Action::move) {
        // Within a few pixels of zero the centre stays at zero: a velocity has to average to it.
        const auto settle = [&](double shift, double from, double scale) { return std::abs(from + shift) * scale < scalePixels(window, 5) ? -from : shift; };
        motion.shift = {settle(to.first - drag.from.first, centre[x], plane.xScale), x == y ? 0 : settle(to.second - drag.from.second, centre[y], plane.yScale)};
    } else if (auto turned = dragMotion(action, both, plane, centre, drag.from, to)) motion = std::move(*turned);
    else return;
    if (!admissible(state, motion)) return;
    state.motion = motion;
    InvalidateRect(window, nullptr, FALSE);
}
void commitCurve(HWND window, State& state) {
    if (!state.motion) return;
    const auto motion = *state.motion;
    for (auto& point : state.content.curve.path) point = motion.apply(point);   // until the owner answers with the curve it makes of it
    state.content.curve.centre = motion.apply(state.content.curve.centre);
    state.motion.reset();
    InvalidateRect(window, nullptr, FALSE);
    if (state.moveCurve) state.moveCurve(motion);
}

void updateGroupDrag(HWND window, State& state, POINT cursor) {
    auto& drag = *state.drag;
    const auto& plot = drag.plot;
    const auto& grabbed = drag.original[drag.point];
    const GroupPlane plane{drag.axes.first, drag.axes.second, plot.width / (plot.xMax - plot.xMin), plot.height / (plot.yMax - plot.yMin)};
    const std::pair<double, double> to{plot.xMin + (cursor.x - plot.left) / plane.xScale,
        plot.yMin + (plot.top + plot.height - cursor.y) / plane.yScale};
    const auto motion = drag.middle || (held(VK_MENU) && held(VK_SHIFT)) ? GroupMotion::similarity
        : held(VK_MENU) ? GroupMotion::rotate : GroupMotion::translate;
    auto moved = moveGroup(drag.original, selection(state.content), plane, motion, {grabbed[drag.axes.first], ordinate(grabbed, drag.axes)}, to);
    if (!moved || !admissible(state, *moved) || *moved == state.content.points) return;
    state.content.points = std::move(*moved);
    drag.changed = true;
    InvalidateRect(window, nullptr, FALSE);
}

// Reports points changed by the wheel, once it has rested.
constexpr UINT_PTR kScaledTimer = 1, kKeyTimer = 3;
void commitScaled(HWND window, State& state) {
    KillTimer(window, kScaledTimer);
    if (state.motion && !state.curveDrag) commitCurve(window, state);
    if (std::exchange(state.scaled, false)) state.commit(PointSet(state.content.points));
}

void updateDrag(HWND window, State& state, POINT cursor) {
    auto& drag = *state.drag;
    if (drag.group) { updateGroupDrag(window, state, cursor); return; }
    const auto x = drag.axes.first, y = drag.axes.second;
    const auto& plot = drag.plot;
    auto& point = state.content.points[drag.point];
    const double u = std::clamp((cursor.x - plot.left) / plot.width, 0., 1.);
    const double v = std::clamp((plot.top + plot.height - cursor.y) / plot.height, 0., 1.);
    double newX = plot.xMin + u * (plot.xMax - plot.xMin), newY = plot.yMin + v * (plot.yMax - plot.yMin);
    if (held(VK_SHIFT)) {   // Shift: onto a grid line, or a crossing, within reach (PlotGrid.hpp)
        const auto snapped = snapToGrid(plot, newX, newY, scientificTextScale(state.fonts.body), scalePixels(window, 9));
        newX = snapped.x;
        if (x != y) newY = snapped.y;
    }
    // Never where a run cannot start: just above r = 0, within a turn of an angle.
    const auto keep = [&](std::size_t axis, double value) {
        const double span = axis == x ? plot.xMax - plot.xMin : plot.yMax - plot.yMin;
        if (axis < state.positive.size() && state.positive[axis]) value = std::max(value, std::max(1e-12, 1e-3 * std::abs(span)));
        if (axis < state.angle.size() && state.angle[axis]) value = std::clamp(value, -kPi, kPi);
        return value;
    };
    newX = keep(x, newX);
    if (x != y) newY = keep(y, newY);
    if (point[x] == newX && (x == y || point[y] == newY)) return;
    point[x] = newX;
    if (x != y) point[y] = newY;
    drag.changed = true;
    eachVisible(geometry(window, state), state.scroll, [&](std::size_t index, RECT cell) {   // the plots that share an axis
        const auto [a, b] = axesAt(state.content.axes.size(), index);
        if (a == x || a == y || b == x || b == y) InvalidateRect(window, &cell, FALSE);
    });
}

Navigation hit(HWND window, const State& state, POINT cursor) {
    Navigation result;
    result.anchor = cursor;
    result.scroll = state.scroll;
    const auto g = geometry(window, state);
    if (cursor.x < 0 || cursor.y < 0 || state.content.axes.empty() || !state.content.message.empty()) return result;
    const auto index = static_cast<std::size_t>((cursor.x + static_cast<long long>(state.scroll)) / g.stride);
    if (index >= g.count) return result;
    const auto axes = axesAt(state.content.axes.size(), index);
    const auto limits = limitsOf(state, index, axes);
    const auto plot = renderTransform(frameOf(state, axes, limits), card(tile(g, state.scroll, index)), limits, state.fonts);
    if (!containsPixel(plot, cursor.x, cursor.y)) return result;
    result.index = index;
    result.axes = axes;
    result.plot = plot;
    return result;
}
std::optional<std::size_t> pointAt(HWND window, const State& state, const Navigation& where) {
    std::optional<std::size_t> result;
    const double radius = scalePixels(window, 8);
    double nearest = radius * radius;
    if (where.index) for (std::size_t i = 0; i < state.content.points.size(); ++i) {
        const auto at = project(where.plot, where.axes, state.content.points[i]);
        if (!at) continue;
        const double distance = std::pow(at->first - where.anchor.x, 2) + std::pow(at->second - where.anchor.y, 2);
        if (distance <= nearest) { nearest = distance; result = i; }
    }
    return result;
}

void moveNavigation(HWND window, State& state, POINT point) {
    auto& navigation = *state.navigation;
    const int dx = point.x - navigation.anchor.x, dy = point.y - navigation.anchor.y;
    navigation.moved |= std::abs(dx) >= 4 || std::abs(dy) >= 4;
    if (!navigation.moved) return;
    if (!navigation.index) { scrollTo(window, state, navigation.scroll - static_cast<long long>(dx)); return; }
    const auto moved = panPlotTransform(navigation.plot, dx, navigation.axes.first == navigation.axes.second ? 0 : dy);
    state.views[*navigation.index] = physical(state, navigation.axes, {moved.xMin, moved.xMax, moved.yMin, moved.yMax});
    refresh(window, state, *navigation.index);
}
// The flat plot a cluster is being drawn in, as it is now.
std::optional<PlotTransform> sketchPlot(HWND window, const State& state) {
    if (!state.sketch || !state.sketch->tile()) return {};
    const auto index = *state.sketch->tile();
    const auto axes = state.sketch->axes();
    const auto limits = limitsOf(state, index, axes);
    return renderTransform(frameOf(state, axes, limits), card(tile(geometry(window, state), state.scroll, index)), limits, state.fonts);
}
constexpr UINT_PTR kTiltTimer = 2;
void endSketch(HWND window, State& state, bool complete) {
    KillTimer(window, kTiltTimer);
    if (!state.sketch) return;
    const auto sketch = std::exchange(state.sketch, {});   // the owner may change the board in what follows
    InvalidateRect(window, nullptr, FALSE);
    if (complete && sketch->events().finished) sketch->events().finished(sketch->curve(), sketch->axes().first, sketch->axes().second);
    if (!complete && sketch->events().cancelled) sketch->events().cancelled();
}
void pressSketch(HWND window, State& state, POINT pointer) {
    if (!state.sketch->tile()) {
        const auto where = hit(window, state, pointer);
        if (where.index && where.axes.first != where.axes.second) state.sketch->press(pointer, false, *where.index, where.axes, where.plot);
    } else {
        const bool flat = !state.sketch->tilted();
        if (state.sketch->press(pointer, held(VK_SHIFT), 0, {}, *sketchPlot(window, state))) { endSketch(window, state, true); return; }
        if (flat && state.sketch->tilted()) SetTimer(window, kTiltTimer, 16, nullptr);
    }
    SetFocus(window);
    InvalidateRect(window, nullptr, FALSE);
}

void wheel(HWND window, State& state, WPARAM wparam, LPARAM lparam) {
    if (state.sketch && state.sketch->tile()) {   // the plot drawn in stays as it is
        if (state.sketch->wheel(double(GET_WHEEL_DELTA_WPARAM(wparam)) / WHEEL_DELTA)) refresh(window, state, *state.sketch->tile());
        return;
    }
    if (state.drag || state.navigation || state.curveDrag) return;
    POINT point{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
    ScreenToClient(window, &point);
    const auto where = hit(window, state, point);
    const int delta = GET_WHEEL_DELTA_WPARAM(wparam);
    const unsigned keys = gesture::modifiers(GET_KEYSTATE_WPARAM(wparam));
    if (const auto action = gesture::objectWheel(keys); action != gesture::Action::none && where.index && (curveTakesKeys(state) || pointsTakeKeys(state))) {
        const auto& plot = where.plot;
        const GroupPlane plane{where.axes.first, where.axes.second, plot.width / (plot.xMax - plot.xMin), plot.height / (plot.yMax - plot.yMin)};
        const double notches = double(delta) / WHEEL_DELTA;
        if (curveTakesKeys(state)) {
            if (state.content.curve.path.size() < 2) return;
            if (state.motion && (state.motion->x != plane.x || state.motion->y != plane.y)) commitCurve(window, state);
            auto motion = wheelMotion(action, plane, state.content.curve.centre, notches);
            if (state.motion) motion = motion.after(*state.motion);
            if (!admissible(state, motion)) return;
            state.motion = std::move(motion);
        } else {
            const auto members = selection(state.content);
            const auto motion = wheelMotion(action, plane, centreOfMass(state.content.points, members), notches);
            auto moved = state.content.points;
            for (const auto member : members) moved[member] = motion.apply(moved[member]);
            if (!admissible(state, moved) || moved == state.content.points) return;
            state.content.points = std::move(moved);
            state.scaled = true;
        }
        SetTimer(window, kScaledTimer, 350, nullptr);
        InvalidateRect(window, nullptr, FALSE);
        return;
    }
    if (!where.index) {
        state.wheel += delta;
        const int steps = state.wheel / WHEEL_DELTA;
        state.wheel %= WHEEL_DELTA;
        if (steps) scrollTo(window, state, state.scroll - steps * scalePixels(window, 92));
        return;
    }
    const auto factors = gesture::axisFactors(gesture::wheelAxis(keys, false), std::pow(1.22, -double(delta) / WHEEL_DELTA));
    auto limits = zoomPlotLimits(where.plot, point.x, point.y, factors.x, factors.y);
    if (!limits) return;
    if (where.axes.first == where.axes.second) { limits->yMin = where.plot.yMin; limits->yMax = where.plot.yMax; }
    const auto extreme = [&](double span, std::size_t axis) { const double ratio = span / (state.range[axis].second - state.range[axis].first); return ratio < 1e-8 || ratio > 1e8; };
    if (extreme(limits->xMax - limits->xMin, where.axes.first) || (where.axes.first != where.axes.second && extreme(limits->yMax - limits->yMin, where.axes.second))) return;
    state.views[*where.index] = physical(state, where.axes, *limits);
    refresh(window, state, *where.index);
}
void cancelDrag(HWND window, State& state) {
    state.navigation.reset();
    if (std::exchange(state.curveDrag, {})) { state.motion.reset(); InvalidateRect(window, nullptr, FALSE); }
    auto drag = std::exchange(state.drag, {});
    if (!drag) return;
    state.content.points = std::move(drag->original);
    InvalidateRect(window, nullptr, FALSE);
}

void beginDrag(HWND window, State& state, const Navigation& where, std::size_t point, bool group, bool middle) {
    if (group && !selected(state.content, point)) {   // the same level around this point: its cluster, or it alone
        const bool cluster = state.content.selected.size() > 1;
        if (state.select) state.select(point, cluster);   // the owner answers with new content
        if (point >= state.content.points.size()) return;
        if (!selected(state.content, point)) {
            state.content.selected.clear();
            for (std::size_t p = 0; p < state.content.points.size(); ++p)
                if (p == point || (cluster && groupOf(state.content, p) == groupOf(state.content, point))) state.content.selected.push_back(p);
        }
    }
    state.drag = Drag{point, where.axes, where.plot, state.content.points, false, false, group, middle};
}

void beginCurve(State& state, const Navigation& where, bool middle) {
    const auto& plot = where.plot;
    state.curveDrag = CurveDrag{where.axes, plot, {plot.xMin + (where.anchor.x - plot.left) * (plot.xMax - plot.xMin) / plot.width,
        plot.yMin + (plot.top + plot.height - where.anchor.y) * (plot.yMax - plot.yMin) / plot.height}, middle};
}

// The pointer says what a press or the wheel does here with the keys held now.
void setPointer(HWND window, const State& state) {
    using gesture::Pointer;
    POINT cursor{};
    GetCursorPos(&cursor);
    ScreenToClient(window, &cursor);
    const unsigned keys = gesture::modifiers();
    const auto choose = [&]() -> Pointer {
        if (state.sketch) return Pointer::box;
        if (state.barGrip) return Pointer::arrow;
        if (state.navigation) return state.navigation->index ? Pointer::move : Pointer::arrow;
        const bool path = state.content.curve.path.size() > 1;
        if (state.curveDrag) return !path ? Pointer::move : similarity(state.curveDrag->middle) ? Pointer::turn : gesture::pointerFor(gesture::objectDrag(keys));
        if (state.drag) return !state.drag->group ? (keys & gesture::kShift ? Pointer::box : Pointer::hand)   // box: the snapping cross
            : state.drag->middle || (keys & gesture::kAlt) ? Pointer::turn : Pointer::move;
        const auto where = hit(window, state, cursor);
        if (!where.index) return Pointer::arrow;
        const bool point = pointAt(window, state, where).has_value();
        if (curveTakesKeys(state)) {
            if (keys && path) return gesture::pointerFor(keys & gesture::kShift ? gesture::objectWheel(keys) : gesture::objectDrag(keys));
            return onCurve(window, state, where) ? Pointer::move : Pointer::arrow;
        }
        if (point && pointsTakeKeys(state)) return keys & gesture::kControl ? keys & gesture::kAlt ? Pointer::turn : Pointer::move : Pointer::hand;
        if ((keys & gesture::kShift) && pointsTakeKeys(state)) return gesture::pointerFor(gesture::objectWheel(keys));
        if (const auto axis = gesture::pointerFor(gesture::wheelAxis(keys, false)); axis != Pointer::arrow) return axis;
        return point ? Pointer::hand : state.content.allowAdd ? Pointer::add : Pointer::arrow;
    };
    gesture::show(choose());
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(window, GWLP_USERDATA));
    if (message == WM_NCCREATE) {
        const auto& setup = *static_cast<const State*>(reinterpret_cast<CREATESTRUCTW*>(lparam)->lpCreateParams);
        state = new State{setup.fonts, setup.commit, setup.select, setup.moveCurve};
        SetWindowLongPtrW(window, GWLP_USERDATA, reinterpret_cast<LONG_PTR>(state));
    }
    if (!state) return DefWindowProcW(window, message, wparam, lparam);
    const POINT pointer{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
    switch (message) {
    case WM_NCDESTROY:
        SetWindowLongPtrW(window, GWLP_USERDATA, 0);
        delete state;
        break;
    case WM_ERASEBKGND: return TRUE;
    case WM_SIZE: scrollTo(window, *state, state->scroll); return 0;
    case WM_PAINT: {
        PAINTSTRUCT paintInfo{};
        const auto dc = BeginPaint(window, &paintInfo);
        paint(window, *state, dc, paintInfo.rcPaint);
        EndPaint(window, &paintInfo);
        return 0;
    }
    case WM_PRINTCLIENT: {
        RECT area{};
        GetClientRect(window, &area);
        paint(window, *state, reinterpret_cast<HDC>(wparam), area);
        return 0;
    }
    case WM_SETCURSOR:
        if (LOWORD(lparam) != HTCLIENT) break;
        setPointer(window, *state);
        return TRUE;
    case WM_LBUTTONDOWN: {
        if (!state->content.message.empty() || state->content.axes.empty()) return 0;
        if (!(state->sketch && state->sketch->tile()) && pressBar(window, *state, pointer)) return 0;
        if (state->sketch) { pressSketch(window, *state, pointer); return 0; }
        commitScaled(window, *state);
        const auto where = hit(window, *state, pointer);
        // With a key held, a press anywhere in the plot takes the curve.
        const bool keyed = curveTakesKeys(*state) && where.index && gesture::modifiers(wparam) != 0;
        if (const auto point = keyed || state->content.starts ? std::nullopt : pointAt(window, *state, where)) beginDrag(window, *state, where, *point, (wparam & MK_CONTROL) != 0, false);
        else if (keyed || onCurve(window, *state, where)) beginCurve(*state, where, false);
        else state->navigation = where;
        SetFocus(window);
        SetCapture(window);
        setPointer(window, *state);
        return 0;
    }
    case WM_MBUTTONDOWN: {   // the middle button turns and scales the selection, as Ctrl + Alt + Shift does
        if (!state->content.message.empty() || state->content.axes.empty() || state->drag || state->navigation || state->curveDrag || state->sketch) return 0;
        commitScaled(window, *state);
        const auto where = hit(window, *state, pointer);
        const auto point = state->content.starts ? std::nullopt : pointAt(window, *state, where);
        if (point) beginDrag(window, *state, where, *point, true, true);
        else if (curveTakesKeys(*state) && where.index) beginCurve(*state, where, true);
        else return 0;
        SetFocus(window);
        SetCapture(window);
        return 0;
    }
    case WM_TIMER:
        if (wparam == kScaledTimer) commitScaled(window, *state);
        if (wparam == kStructureTimer) state->layer.poll(window);
        if (wparam == kKeyTimer && state->keys.changed(window, kKeyTimer)) {
            setPointer(window, *state);
            if (state->curveDrag || state->drag) {   // the same place does something else now
                POINT at{}; GetCursorPos(&at); ScreenToClient(window, &at);
                if (state->curveDrag) updateCurveDrag(window, *state, at); else if (state->drag->changed) updateDrag(window, *state, at);
            }
        }
        if (wparam == kTiltTimer) {
            if (state->sketch && state->sketch->tilt()) refresh(window, *state, *state->sketch->tile());
            else KillTimer(window, kTiltTimer);
        }
        return 0;
    case WM_SYSKEYDOWN: case WM_SYSKEYUP:   // Alt is a modifier here; it must not open the window's menu
        if (wparam == VK_MENU) return 0;
        break;
    case WM_MOUSEMOVE:
        state->keys.watch(window, kKeyTimer);
        if (GetCapture() == window) setPointer(window, *state);
        if (state->barGrip) dragBar(window, *state, pointer);
        else if (state->sketch) {
            if (const auto plot = sketchPlot(window, *state)) { state->sketch->move(pointer, held(VK_SHIFT), *plot); refresh(window, *state, *state->sketch->tile()); }
        } else if (state->curveDrag) updateCurveDrag(window, *state, pointer);
        else if (state->drag) updateDrag(window, *state, pointer);
        else if (state->navigation) moveNavigation(window, *state, pointer);
        return 0;
    case WM_MBUTTONUP: case WM_LBUTTONUP: {
        if (state->barGrip) { ReleaseCapture(); return 0; }
        if (state->curveDrag) {
            if (state->curveDrag->middle != (message == WM_MBUTTONUP)) return 0;
            state->curveDrag.reset();
            if (GetCapture() == window) ReleaseCapture();
            commitCurve(window, *state);
            return 0;
        }
        if (state->drag && state->drag->middle != (message == WM_MBUTTONUP)) return 0;
        if (!state->drag && message == WM_MBUTTONUP) return 0;
        const auto navigation = std::exchange(state->navigation, {});
        if (navigation && state->content.allowAdd && navigation->index && !navigation->moved && !(wparam & MK_CONTROL)
            && containsPixel(navigation->plot, pointer.x, pointer.y)) {
            auto original = state->content.points;
            state->content.points.push_back(state->content.reference);
            if (state->groups.empty()) state->groups.push_back(0);
            state->drag = Drag{state->content.points.size() - 1, navigation->axes, navigation->plot, std::move(original), true};
            updateDrag(window, *state, pointer);
            InvalidateRect(window, nullptr, FALSE);
        } else if (state->drag && state->drag->changed) updateDrag(window, *state, pointer);
        auto drag = std::exchange(state->drag, {});
        if (GetCapture() == window) ReleaseCapture();
        if (drag && (drag->added || drag->changed)) state->commit(PointSet(state->content.points));
        return 0;
    }
    case WM_CAPTURECHANGED:
        if (std::exchange(state->barGrip, {})) InvalidateRect(window, nullptr, FALSE);
        cancelDrag(window, *state);
        return 0;
    case WM_MOUSEWHEEL: wheel(window, *state, wparam, lparam); return 0;
    case WM_LBUTTONDBLCLK:
        if (state->sketch) { pressSketch(window, *state, pointer); return 0; }   // two clicks in quick succession
        if (const auto where = hit(window, *state, pointer); where.index) {
            if (wparam & MK_CONTROL) {
                const auto point = pointAt(window, *state, where);
                if (point && state->select) state->select(*point, true);
                return 0;
            }
            state->views.erase(*where.index);
            InvalidateRect(window, nullptr, FALSE);
        }
        return 0;
    case WM_KEYDOWN:
        if (state->sketch) {
            if (wparam == VK_ESCAPE) { endSketch(window, *state, false); return 0; }
            if (state->sketch->tile()) return 0;
        }
        if (wparam == VK_ESCAPE && (state->drag || state->navigation || state->curveDrag)) {
            cancelDrag(window, *state);
            if (GetCapture() == window) ReleaseCapture();
            return 0;
        }
        if (wparam == VK_LEFT || wparam == VK_RIGHT || wparam == VK_PRIOR || wparam == VK_NEXT) {
            const int sign = (wparam == VK_LEFT || wparam == VK_PRIOR) ? -1 : 1;
            scrollTo(window, *state, state->scroll + sign * static_cast<long long>(geometry(window, *state).stride));
            return 0;
        }
        break;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}

}  // namespace

HWND createPointBoard(HWND parent, const theme::Fonts& fonts, std::function<void(const PointSet&)> commit, int controlId,
    std::function<void(std::size_t, bool)> select, std::function<void(const CurveMotion&)> moveCurve) {
    const auto module = GetModuleHandleW(nullptr);
    WNDCLASSW type{};
    type.hInstance = module;
    type.lpfnWndProc = procedure;
    type.lpszClassName = kClass;
    type.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    type.style = CS_DBLCLKS;
    if (!RegisterClassW(&type) && GetLastError() != ERROR_CLASS_ALREADY_EXISTS) return nullptr;
    const State setup{fonts, std::move(commit), std::move(select), std::move(moveCurve)};
    return CreateWindowExW(0, kClass, L"Points of state space", WS_CHILD | WS_BORDER | WS_TABSTOP, 0, 0, 0, 0, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(controlId)), module, const_cast<State*>(&setup));
}

void setPointBoard(HWND board, PointBoardContent content) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    if (!state) return;
    cancelDrag(board, *state);
    if (GetCapture() == board) ReleaseCapture();
    KillTimer(board, kScaledTimer);
    state->scaled = false;
    state->motion.reset();
    const bool sameAxes = content.axes == state->content.axes;
    state->content = std::move(content);
    auto& groups = state->groups = state->content.groups;
    if (groups.size() < state->content.points.size()) groups.push_back(0);
    std::sort(groups.begin(), groups.end());
    groups.erase(std::unique(groups.begin(), groups.end()), groups.end());
    if (!sameAxes) state->views.clear();
    if (!sameAxes || !state->content.message.empty()) endSketch(board, *state, false);
    state->range.clear();
    state->positive.clear();
    state->angle.clear();
    for (std::size_t i = 0; i < state->content.reference.size(); ++i) {
        const double center = state->content.reference[i];
        const auto kind = i < state->content.axes.size() ? axisKind(state->content.axes[i]) : AxisKind::plain;
        const bool positive = center > 0.0 && kind == AxisKind::positive;   // a radius
        state->positive.push_back(positive);
        state->angle.push_back(kind == AxisKind::angle);
        if (state->content.starts) {   // close around the curve and the points
            double low = std::numeric_limits<double>::infinity(), high = -low;
            for (const auto* set : {&state->content.points, &state->content.curve.path}) for (const auto& point : *set) { low = std::min(low, point[i]); high = std::max(high, point[i]); }
            if (!(low <= high)) low = high = center;
            const double middle = (low + high) / 2, half = std::max({0.65 * (high - low), 0.02 * std::abs(middle), 1e-3});
            state->range.emplace_back(positive ? std::max(middle - half, std::numeric_limits<double>::min()) : middle - half, middle + half);
            if (state->angle.back()) keepPhysical(AxisKind::angle, state->range.back().first, state->range.back().second, 0, true);
            continue;
        }
        const double span = positive ? 0.45 * center : std::max(0.75, 0.45 * std::abs(center));
        double low = center - span, high = center + span;
        for (const auto& point : state->content.points) {
            low = std::min(low, point[i] - span * .15);
            high = std::max(high, point[i] + span * .15);
        }
        for (const auto& point : state->content.curve.path) {
            low = std::min(low, point[i] - span * .15);
            high = std::max(high, point[i] + span * .15);
        }
        if (positive) low = std::max(low, std::numeric_limits<double>::min());
        if (state->angle.back()) keepPhysical(AxisKind::angle, low, high, 0, true);
        state->range.emplace_back(low, high);
    }
    scrollTo(board, *state, sameAxes ? state->scroll : 0);
}

bool beginClusterDrawing(HWND board, ClusterTool tool, ClusterDrawingEvents events) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    if (!state || state->content.axes.size() < 2 || !state->content.message.empty()) return false;
    endSketch(board, *state, false);
    cancelDrag(board, *state);
    if (GetCapture() == board) ReleaseCapture();
    commitScaled(board, *state);
    state->sketch.emplace(tool, std::move(events));
    if (state->sketch->events().stage) state->sketch->events().stage(ClusterStage::centre);
    SetFocus(board);
    return true;
}
void setClusterTool(HWND board, ClusterTool tool) {
    auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    if (!state || !state->sketch) return;
    state->sketch->setTool(tool);
    SetFocus(board);   // Escape is the board's
    InvalidateRect(board, nullptr, FALSE);
}
void cancelClusterDrawing(HWND board) {
    if (auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA))) endSketch(board, *state, false);
}
ClusterStage clusterDrawingStage(HWND board) {
    const auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    return state && state->sketch ? state->sketch->stage() : ClusterStage::none;
}

std::optional<POINT> pointBoardPosition(HWND board, std::size_t plot, const std::vector<double>& point) {
    const auto& state = *reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    const auto axes = axesAt(state.content.axes.size(), plot);
    const auto limits = limitsOf(state, plot, axes);
    const auto flat = renderTransform(frameOf(state, axes, limits), card(tile(geometry(board, state), state.scroll, plot)), limits, state.fonts);
    const auto at = project(flat, axes, point);
    return at ? std::optional<POINT>(POINT{LONG(std::lround(at->first)), LONG(std::lround(at->second))}) : std::nullopt;
}

int pointBoardWidth(HWND board, int height, int available) {
    const auto* state = reinterpret_cast<State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    const auto axes = state ? state->content.axes.size() : 0;
    const auto plots = axes < 2 ? std::size_t{1} : axes * (axes - 1) / 2;
    const auto wanted = plots * static_cast<std::size_t>(height + scalePixels(board, 18));
    return static_cast<int>(std::min(wanted, static_cast<std::size_t>(std::max(0, available))));
}

}  // namespace dsl
