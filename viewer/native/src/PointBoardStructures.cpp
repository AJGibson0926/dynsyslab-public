// What a point board draws for the structures of its vector field: see PointBoardStructures.hpp.
#include "PointBoardState.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <thread>

namespace dsl {
namespace {
using dynsyslab::core::EquilibriumKind;
using dynsyslab::core::PlaneStructureRequest;
using dynsyslab::core::PlaneStructures;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr const char* kEquilibrium = "#C62828";   // all red: apart from the points the user placed
constexpr const char *kStableManifold = "#C62828", *kUnstableManifold = "#E57373", *kArrows = "#D98880";
constexpr double kArrowPixels = 15, kArrowGap = 40;   // the length of an arrow, and the least room each has

Trace markers(const char* shape, const char* color, double scale) {
    Trace trace;
    trace.marker = true;
    trace.markerShape = shape;
    trace.lineStyle = "none";
    trace.color = color;
    trace.markerScale = scale;
    return trace;
}

void drawEquilibria(const PlaneStructures& found, Figure& figure) {
    Trace stable = markers("filled", kEquilibrium, 1.1), unstable = markers("open-circle", kEquilibrium, 1.25),
          saddle = markers("large-cross", kEquilibrium, 0.95), marginal = markers("diamond", kEquilibrium, 0.9);
    for (const auto& e : found.equilibria) {
        auto& trace = e.kind == EquilibriumKind::stable ? stable : e.kind == EquilibriumKind::unstable ? unstable
            : e.kind == EquilibriumKind::saddle ? saddle : marginal;
        trace.x.push_back(e.x);
        trace.y.push_back(e.y);
    }
    for (auto* trace : {&stable, &unstable, &saddle, &marginal}) if (!trace->x.empty()) figure.traces.push_back(std::move(*trace));
}

void drawManifolds(const PlaneStructures& found, Figure& figure) {
    for (const auto& curve : found.curves) {
        Trace trace;
        trace.color = curve.stable || curve.connection ? kStableManifold : kUnstableManifold;
        trace.lineStyle = curve.connection ? "solid" : "dash";
        trace.lineWidthPoints = 1.7;
        trace.x = curve.x;
        trace.y = curve.y;
        figure.traces.push_back(std::move(trace));
    }
}

// Arrows of one length in pixels, with two barbs; the direction was normalised in the window's own fractions, which the
// plot's shape turns into pixels. One trace, the arrows apart by a break in the line.
void drawArrows(const PlaneStructures& found, const PlotTransform& plot, Figure& figure) {
    Trace trace;
    trace.color = kArrows;
    trace.lineWidthPoints = 1.0;
    const double dataPerPixelX = (plot.xMax - plot.xMin) / plot.width, dataPerPixelY = (plot.yMax - plot.yMin) / plot.height;
    const auto push = [&](double px, double py) { trace.x.push_back(px); trace.y.push_back(py); };
    for (const auto& a : found.arrows) {
        double dx = a.ux * plot.width, dy = -a.uy * plot.height;   // pixels, y down
        const double size = std::hypot(dx, dy);
        if (!(size > 0)) continue;
        dx /= size; dy /= size;
        const double footX = (a.x - plot.xMin) / dataPerPixelX, footY = (plot.yMax - a.y) / dataPerPixelY;   // from the left and top of the plot
        const auto at = [&](double along, double across) {
            const double qx = footX + along * dx - across * dy, qy = footY + along * dy + across * dx;
            push(plot.xMin + qx * dataPerPixelX, plot.yMax - qy * dataPerPixelY);
        };
        const double half = kArrowPixels / 2, barb = 4.5;
        at(-half, 0); at(half, 0); at(half - barb, barb); push(kNaN, kNaN);
        at(half, 0); at(half - barb, -barb); push(kNaN, kNaN);
    }
    if (!trace.x.empty()) figure.traces.push_back(std::move(trace));
}

bool same(const pointboard::PlotWindow& a, const pointboard::PlotWindow& b) {
    return a.xState == b.xState && a.yState == b.yState && a.xMin == b.xMin && a.xMax == b.xMax && a.yMin == b.yMin && a.yMax == b.yMax;
}
}  // namespace

namespace pointboard {

void StructureLayer::set(std::string key, PlaneStructureSource source, PointBoardStructures shown) {
    shown_ = shown;
    if (key == key_ && bool(source) == bool(source_)) return;   // the same system: what was computed stands
    key_ = std::move(key);
    source_ = std::move(source);
    tiles_.clear();   // answers still being computed are dropped with their entries (their threads end by themselves)
}

void StructureLayer::addTo(HWND board, std::size_t tile, const PlotWindow& window, const std::vector<double>& slice, const PlotTransform& plot, Figure& figure) {
    if (!active() || !(plot.width > 1) || !(plot.height > 1)) return;
    auto& entry = tiles_[tile];
    const std::size_t across = shown_.field ? std::clamp<std::size_t>(std::size_t(plot.width / kArrowGap), 3, 20) : 0;
    const std::size_t down = shown_.field ? std::clamp<std::size_t>(std::size_t(plot.height / kArrowGap), 3, 20) : 0;
    // The answer serves when it is for this window and covers what is drawn (one that holds more than is shown does too).
    const auto covers = [&](const PlotWindow& w, std::size_t a, std::size_t d, bool eq, bool man) {
        return same(w, window) && a == across && d == down && (eq || !shown_.equilibria) && (man || !shown_.manifolds);
    };
    const bool current = entry.answer && covers(entry.computed, entry.across, entry.down, entry.equilibria, entry.manifolds);
    if (!current && !entry.pending.valid()) {   // one at a time; the newest wish is asked when this one is in
        PlaneStructureRequest request;
        request.xState = window.xState; request.yState = window.yState;
        request.xMin = window.xMin; request.xMax = window.xMax; request.yMin = window.yMin; request.yMax = window.yMax;
        request.slice = slice;
        request.equilibria = shown_.equilibria; request.manifolds = shown_.manifolds;
        request.arrowsAcross = across; request.arrowsDown = down;
        auto promise = std::make_shared<std::promise<Answer>>();
        entry.pending = promise->get_future().share();
        entry.asked = window; entry.askedAcross = across; entry.askedDown = down;
        entry.askedEquilibria = shown_.equilibria; entry.askedManifolds = shown_.manifolds;
        std::thread([promise, request, source = source_] {   // detached: the board may be gone before it ends
            try { promise->set_value(std::make_shared<const PlaneStructures>(source(request))); }
            catch (...) { promise->set_value(std::make_shared<const PlaneStructures>()); }
        }).detach();
        SetTimer(board, kStructureTimer, 60, nullptr);
    }
    if (!entry.answer) return;   // the answer to an earlier window is drawn until the new one is in: clipped, and about right
    if (shown_.manifolds) drawManifolds(*entry.answer, figure);
    if (shown_.field) drawArrows(*entry.answer, plot, figure);
    if (shown_.equilibria) drawEquilibria(*entry.answer, figure);
}

void StructureLayer::poll(HWND board) {
    bool waiting = false, changed = false;
    for (auto& [tile, entry] : tiles_) {
        if (!entry.pending.valid()) continue;
        if (entry.pending.wait_for(std::chrono::seconds(0)) != std::future_status::ready) { waiting = true; continue; }
        entry.answer = entry.pending.get();
        entry.pending = {};
        entry.computed = entry.asked; entry.across = entry.askedAcross; entry.down = entry.askedDown;
        entry.equilibria = entry.askedEquilibria; entry.manifolds = entry.askedManifolds;
        changed = true;
    }
    if (!waiting) KillTimer(board, kStructureTimer);
    if (changed) InvalidateRect(board, nullptr, FALSE);   // the paint asks for the answer the plot now wants, if it differs
}

}  // namespace pointboard

void setPointBoardStructures(HWND board, std::string key, PlaneStructureSource source, PointBoardStructures shown) {
    auto* state = reinterpret_cast<pointboard::State*>(GetWindowLongPtrW(board, GWLP_USERDATA));
    if (!state) return;
    state->layer.set(std::move(key), std::move(source), shown);
    InvalidateRect(board, nullptr, FALSE);
}

}  // namespace dsl
