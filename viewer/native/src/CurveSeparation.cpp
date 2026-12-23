#include "dynsyslab_viewer/CurveSeparation.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>

namespace dsl {
namespace {
constexpr double kInfinity = std::numeric_limits<double>::infinity();
struct Box {
    double left = kInfinity, right = -kInfinity, bottom = kInfinity, top = -kInfinity;
    void add(double x, double y) { left = std::min(left, x); right = std::max(right, x); bottom = std::min(bottom, y); top = std::max(top, y); }
    void add(const Box& b) { add(b.left, b.bottom); add(b.right, b.top); }
    bool holds(double x, double y) const { return x >= left && x <= right && y >= bottom && y <= top; }
};
bool finite(const Trace& t, std::size_t k) { return k < t.y.size() && std::isfinite(t.x[k]) && std::isfinite(t.y[k]); }
bool guide(const Trace& t) { return t.role == "guide"; }
std::string family(const Figure& figure, std::size_t k) { return figure.traces[k].color.empty() ? "#" + std::to_string(k) : figure.traces[k].color; }
std::string inkOf(const std::string& family) { return family.size() == 7 && family.front() == '#' ? family : std::string{}; }

// The two families by colour, each with its name; empty when there are not exactly two.
struct Families { std::string first, second, left, right; explicit operator bool() const { return !second.empty(); } };
Families families(const Figure& figure) {
    Families out;
    for (std::size_t k = 0; k < figure.traces.size(); ++k) {
        const auto& t = figure.traces[k];
        if (guide(t)) continue;
        if (t.heatmap || t.fillArea || !t.colorValues.empty()) return {};
        const auto key = family(figure, k);
        const bool left = out.first.empty() || out.first == key;
        if (!left && !out.second.empty() && out.second != key) return {};
        (left ? out.first : out.second) = key;
        auto& name = left ? out.left : out.right;
        if (name.empty()) name = t.label;
    }
    return out.left.empty() || out.right.empty() ? Families{} : out;
}
std::pair<double, double> extent(const Figure& figure, const std::string& key) {
    double low = kInfinity, high = -kInfinity;
    for (std::size_t k = 0; k < figure.traces.size(); ++k) if (!guide(figure.traces[k]) && family(figure, k) == key)
        for (const double y : figure.traces[k].y) if (std::isfinite(y)) { low = std::min(low, y); high = std::max(high, y); }
    if (!(low <= high)) return {0, 1};
    if (high - low <= 1e-6 * std::max(std::abs(low), std::abs(high))) {   // constant: some room around it
        const double half = low == 0 ? 0.5 : 0.25 * std::abs(low);
        return {low - half, high + half};
    }
    return {low, high};
}
}  // namespace

bool putOnRightOrdinate(Figure& figure, std::size_t first, const std::string& rightLabel) {
    if (figure.rightAxis || figure.kind == "three_d" || figure.kind == "phase" || figure.square) return false;
    const auto right = [&](std::size_t k) { return k >= first && !guide(figure.traces[k]); };
    double low[2] = {kInfinity, kInfinity}, high[2] = {-kInfinity, -kInfinity};
    for (std::size_t k = 0; k < figure.traces.size(); ++k) if (!guide(figure.traces[k]))
        for (const double y : figure.traces[k].y) if (std::isfinite(y)) { const int side = right(k); low[side] = std::min(low[side], y); high[side] = std::max(high[side], y); }
    if (!(low[0] <= high[0]) || !(low[1] <= high[1])) return false;
    for (int side = 0; side < 2; ++side) if (high[side] - low[side] <= 1e-6 * std::max(std::abs(low[side]), std::abs(high[side]))) {
        const double half = low[side] == 0 ? 0.5 : 0.25 * std::abs(low[side]);   // constant: some room around it
        low[side] -= half; high[side] += half;
    }
    Figure::RightAxis axis;
    axis.label = rightLabel;
    axis.scale = (high[0] - low[0]) / (high[1] - low[1]);
    axis.offset = low[0] - axis.scale * low[1];
    figure.sharedOrdinate = Figure::SharedOrdinate{figure.yLabel, figure.legendPlacement, figure.valueScale, figure.automaticInset};
    for (std::size_t k = 0; k < figure.traces.size(); ++k) if (right(k)) {
        figure.traces[k].rightAxis = true;
        for (double& y : figure.traces[k].y) y = axis.offset + axis.scale * y;
    }
    figure.rightAxis = std::move(axis);
    return true;
}

bool canSplitOrdinates(const Figure& figure) {
    return !figure.rightAxis && figure.kind != "three_d" && figure.kind != "phase" && !figure.square && figure.table.empty() && bool(families(figure));
}

bool splitOrdinates(Figure& figure) {
    const auto two = canSplitOrdinates(figure) ? families(figure) : Families{};
    if (!two) return false;
    const auto left = extent(figure, two.first), right = extent(figure, two.second);
    Figure::RightAxis axis;
    axis.label = two.right;
    axis.color = inkOf(two.second);
    axis.scale = (left.second - left.first) / (right.second - right.first);
    axis.offset = left.first - axis.scale * right.first;
    figure.sharedOrdinate = Figure::SharedOrdinate{figure.yLabel, figure.legendPlacement, figure.valueScale, figure.automaticInset};
    for (std::size_t k = 0; k < figure.traces.size(); ++k) if (!guide(figure.traces[k]) && family(figure, k) == two.second) {
        figure.traces[k].rightAxis = true;
        for (double& y : figure.traces[k].y) y = axis.offset + axis.scale * y;
    }
    figure.yLabel = two.left;
    figure.yColor = inkOf(two.first);
    figure.rightAxis = std::move(axis);
    figure.legendPlacement = "none";
    figure.valueScale = "linear";
    figure.automaticInset = false;
    return true;
}

void joinOrdinates(Figure& figure) {
    if (!figure.sharedOrdinate || !figure.rightAxis) return;
    for (auto& t : figure.traces) if (t.rightAxis) {
        for (double& y : t.y) y = (y - figure.rightAxis->offset) / figure.rightAxis->scale;
        t.rightAxis = false;
    }
    figure.yLabel = figure.sharedOrdinate->label;
    figure.legendPlacement = figure.sharedOrdinate->legend;
    figure.valueScale = figure.sharedOrdinate->valueScale;
    figure.automaticInset = figure.sharedOrdinate->inset;
    figure.yColor.clear();
    figure.rightAxis.reset();
    figure.sharedOrdinate.reset();
}

bool maySeparateRegions(const Figure& figure) {
    if (figure.kind == "three_d" || figure.kind == "phase" || figure.kind == "time" || figure.rightAxis || !figure.table.empty() || !figure.spans.empty()) return false;
    std::size_t curves = 0;
    for (const auto& t : figure.traces) { if (t.heatmap || t.fillArea) return false; curves += !guide(t) && !t.x.empty(); }
    return curves > 1;
}

std::vector<Figure> separateRegions(const Figure& figure, std::size_t most) {
    if (!maySeparateRegions(figure)) return {figure};
    // What is drawn as one piece is one box: an unbroken line, a single marker.
    std::vector<Box> boxes;
    Box all;
    for (const auto& t : figure.traces) {
        if (guide(t)) continue;
        Box piece;
        const auto close = [&] { if (piece.left <= piece.right) boxes.push_back(piece); piece = {}; };
        for (std::size_t k = 0; k < t.x.size(); ++k) {
            if (!finite(t, k)) { close(); continue; }
            piece.add(t.x[k], t.y[k]);
            all.add(t.x[k], t.y[k]);
            if (t.lineStyle == "none") close();
        }
        close();
    }
    if (boxes.size() < 2) return {figure};
    // Distances are relative to the whole plot.
    const double width = std::max(all.right - all.left, 1e-300), height = std::max(all.top - all.bottom, 1e-300);
    const auto size = [&](const Box& b) { return std::max((b.right - b.left) / width, (b.top - b.bottom) / height); };
    const auto gap = [&](const Box& a, const Box& b) {
        return std::max({(std::max(a.left, b.left) - std::min(a.right, b.right)) / width, (std::max(a.bottom, b.bottom) - std::min(a.top, b.top)) / height, 0.0});
    };
    // Markers on a line lie in its box: those go first, which leaves few boxes for the search below.
    std::sort(boxes.begin(), boxes.end(), [&](const Box& a, const Box& b) { return size(a) > size(b); });
    std::vector<Box> regions;
    for (const auto& box : boxes) {
        const auto home = std::find_if(regions.begin(), regions.end(), [&](const Box& r) { return gap(r, box) <= 1e-9; });
        if (home == regions.end()) regions.push_back(box); else home->add(box);
    }
    // Join the two closest until the rest are further apart than a third of their size.
    while (regions.size() > 1) {
        double nearest = kInfinity;
        std::size_t a = 0, b = 0;
        for (std::size_t i = 0; i < regions.size(); ++i) for (std::size_t j = i + 1; j < regions.size(); ++j)
            if (const double g = gap(regions[i], regions[j]); g < nearest) { nearest = g; a = i; b = j; }
        const double reach = std::max(0.35 * std::max(size(regions[a]), size(regions[b])), 0.02);
        if (nearest > reach && regions.size() <= std::max<std::size_t>(most, 1)) break;
        regions[a].add(regions[b]);
        regions.erase(regions.begin() + std::ptrdiff_t(b));
    }
    if (regions.size() < 2) return {figure};
    // As they lie in the plane: rows from the top, each from the left.
    std::sort(regions.begin(), regions.end(), [](const Box& a, const Box& b) { return a.bottom + a.top > b.bottom + b.top; });
    for (auto row = regions.begin(); row != regions.end();) {
        const double level = row->bottom + row->top;
        const auto next = std::find_if(row, regions.end(), [&](const Box& b) { return level - (b.bottom + b.top) > 0.16 * height; });
        std::sort(row, next, [](const Box& a, const Box& b) { return a.left + a.right < b.left + b.right; });
        row = next;
    }
    const auto whole = std::make_shared<const Figure>(figure);
    std::vector<Figure> out;
    for (const auto& region : regions) {
        Figure part = figure;
        part.subplots = Figure::Subplots{figure.title, whole};
        part.identity = panelName(figure) + ", region " + std::to_string(out.size() + 1);
        part.settingsName.clear();
        part.settingsBefore.clear();
        part.title.clear();
        part.legendPlacement = "none";
        part.automaticInset = false;
        for (auto& t : part.traces) {
            if (guide(t)) continue;
            const bool line = t.lineStyle != "none", colored = !t.colorValues.empty() && t.colorValues.size() == t.x.size();
            Trace kept = t;
            kept.x.clear();
            kept.y.clear();
            if (colored) kept.colorValues.clear();
            for (std::size_t k = 0; k < t.x.size(); ++k) {
                const bool in = finite(t, k) && region.holds(t.x[k], t.y[k]);
                if (!in && (!line || kept.x.empty() || !std::isfinite(kept.x.back()))) continue;   // one gap where the line leaves
                kept.x.push_back(in ? t.x[k] : std::nan(""));
                kept.y.push_back(in ? t.y[k] : std::nan(""));
                if (colored) kept.colorValues.push_back(t.colorValues[k]);
            }
            t = std::move(kept);
        }
        // A point, or a curve much thinner than it is long, keeps some room around it.
        const double w = region.right - region.left, h = region.top - region.bottom, least = 1e-3 * std::max(width, height);
        const double hx = 0.56 * std::max({w, 0.15 * h, least}), hy = 0.56 * std::max({h, 0.15 * w, least});
        const double x = (region.left + region.right) / 2, y = (region.bottom + region.top) / 2;
        part.focusX = std::pair{x - hx, x + hx};
        part.focusY = std::pair{y - hy, y + hy};
        out.push_back(std::move(part));
    }
    return out;
}

bool separateRegions(Payload& payload, std::size_t index) {
    if (index >= payload.figures.size() || payload.figures[index].subplots) return false;
    auto parts = separateRegions(payload.figures[index]);
    if (parts.size() < 2) return false;
    const auto next = payload.figures.erase(payload.figures.begin() + std::ptrdiff_t(index));
    payload.figures.insert(next, std::make_move_iterator(parts.begin()), std::make_move_iterator(parts.end()));
    return true;
}

bool joinRegions(Payload& payload, std::size_t index) {
    if (index >= payload.figures.size() || !payload.figures[index].subplots) return false;
    const auto whole = payload.figures[index].subplots->whole;
    if (!whole) return false;
    auto& all = payload.figures;
    const auto same = [&](const Figure& f) { return f.subplots && f.subplots->whole == whole; };
    const auto first = std::find_if(all.begin(), all.end(), same);
    Figure joined = *whole;
    joined.dashboardPage = first->dashboardPage;
    *first = std::move(joined);
    all.erase(std::remove_if(all.begin(), all.end(), same), all.end());
    return true;
}

}  // namespace dsl
