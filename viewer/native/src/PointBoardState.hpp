#pragma once
// What a point board holds and how its plots are laid out and drawn; its window is in PointBoard.cpp.
#include "dynsyslab_viewer/PointBoard.hpp"

#include "ClusterSketch.hpp"
#include "PlotFigureDrawing.hpp"
#include "PointBoardStructures.hpp"
#include "dynsyslab_viewer/GdiBackBuffer.hpp"
#include "dynsyslab_viewer/PlotGestures.hpp"

#include <algorithm>
#include <functional>
#include <optional>
#include <unordered_map>
#include <utility>

namespace dsl::pointboard {

using Pair = std::pair<std::size_t, std::size_t>;

struct Navigation {                    // the plot under the pointer, and a press on its background
    POINT anchor{};
    int scroll{};
    std::optional<std::size_t> index;
    Pair axes{};
    PlotTransform plot;
    bool moved{};
};
struct Drag {
    std::size_t point{};
    Pair axes;
    PlotTransform plot;
    PointSet original;                 // all points as they were at the press
    bool added{}, changed{}, group{}, middle{};
};
struct CurveDrag {                     // the curve held at a place of the plane
    Pair axes;
    PlotTransform plot;
    std::pair<double, double> from;
    bool middle{};
};
struct State {
    const theme::Fonts& fonts;
    std::function<void(const PointSet&)> commit;
    std::function<void(std::size_t, bool)> select;
    std::function<void(const CurveMotion&)> moveCurve;
    PointBoardContent content;
    std::vector<std::pair<double, double>> range;
    std::vector<std::size_t> groups;   // the distinct ones, in order
    std::optional<Drag> drag;
    std::optional<Navigation> navigation;
    std::unordered_map<std::size_t, AxisLimits> views;
    GdiBackBuffer buffer;
    int scroll{}, wheel{};
    std::optional<int> barGrip;        // where the scroll bar's thumb is held, from its left end
    std::vector<bool> positive;        // coordinates that must stay above zero, such as a radius (StateDomain.hpp)
    std::vector<bool> angle;           // coordinates kept in [-pi, pi]: the plots zoom out no further than one turn
    std::optional<CurveDrag> curveDrag;
    std::optional<CurveMotion> motion; // of the curve, shown but not reported yet
    bool scaled{};                     // the wheel changed the points and has not been reported yet
    gesture::KeyWatch keys;
    std::optional<ClusterSketch> sketch; // a cluster being drawn
    StructureLayer layer;              // equilibria, separatrices and arrows, when shown
};
struct Grid { int width{}, height{}, stride{}, legend{}; std::size_t count{}; int bar{}; };   // bar: the scroll bar's height


Grid geometry(HWND window, const State& state);
RECT thumb(HWND window, const Grid& grid, int scroll);   // of the scroll bar, along the bottom; empty when every plot shows
Pair axesAt(std::size_t n, std::size_t index);
RECT tile(const Grid& grid, int scroll, std::size_t index);
Gdiplus::RectF card(RECT cell);
std::size_t groupOf(const PointBoardContent& content, std::size_t point);
bool selected(const PointBoardContent& content, std::size_t point);
std::vector<std::size_t> selection(const PointBoardContent& content);
AxisLimits limitsOf(const State& state, std::size_t index, Pair axes);
Figure frameOf(const State& state, Pair axes, const AxisLimits& limits);   // a pair of axes without its points: what fixes its frame
double ordinate(const std::vector<double>& point, Pair axes);
std::optional<std::pair<double, double>> project(const PlotTransform& plot, Pair axes, const std::vector<double>& point);
void paint(HWND window, State& state, HDC target, RECT region);

template <typename Function>
void eachVisible(const Grid& grid, int scroll, Function&& function) {
    const auto first = static_cast<std::size_t>(scroll / grid.stride);
    const auto last = std::min(grid.count, first + static_cast<std::size_t>(grid.width / grid.stride + 2));
    for (auto index = first; index < last; ++index) function(index, tile(grid, scroll, index));
}

}  // namespace dsl::pointboard
