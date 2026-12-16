#include "ClusterSketch.hpp"

#include "dynsyslab_viewer/Plot3D.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace dsl {
namespace core = dynsyslab::core;
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr const char* kInk = "#B34F18";
constexpr int kTiltFrames = 14;
constexpr double kSmallest = 4;        // pixels: a click this close to the centre does not fix a shape

// One plot unit is as many pixels along both axes, and unit[0] * unit[1] = 1 in the states.
double pixelsPerUnit(const PlotTransform& plot, std::array<double, 2>& unit) {
    const double x = (plot.xMax - plot.xMin) / plot.width, y = (plot.yMax - plot.yMin) / plot.height, mean = std::sqrt(x * y);
    unit = {x / mean, y / mean};
    return 1 / mean;
}
Trace line(std::vector<std::array<double, 2>> path, double width, double opacity) {
    Trace trace;
    trace.color = kInk; trace.lineWidthPoints = width; trace.opacity = opacity;
    for (const auto& p : path) { trace.x.push_back(p[0]); trace.y.push_back(p[1]); }
    return trace;
}
std::vector<std::array<double, 2>> along(const core::CurveDistribution& curve, int pieces) {
    std::vector<std::array<double, 2>> path;
    for (int k = 0; k <= pieces; ++k) path.push_back(curve.point(curve.length() * (k == pieces && curve.closed() ? 0 : k) / pieces));
    return path;
}

}  // namespace

void ClusterSketch::enter(ClusterStage stage) {
    stage_ = stage;
    if (stage == ClusterStage::place) { curve_.mean = 0; curve_.spread = 1; }
    if (events_.stage) events_.stage(stage);
}

void ClusterSketch::setTool(ClusterTool tool) {
    const bool law = tool.law != tool_.law;
    tool_ = tool;
    curve_.shape = tool.shape;
    curve_.law = tool.law;
    if (law && tilted()) enter(ClusterStage::place);
}

bool ClusterSketch::press(POINT pointer, bool align, std::size_t tile, std::pair<std::size_t, std::size_t> axes, const PlotTransform& plot) {
    switch (stage_) {
    case ClusterStage::centre:
        tile_ = tile;
        axes_ = axes;
        curve_ = {};
        curve_.shape = tool_.shape; curve_.law = tool_.law;
        curve_.center = {plot.xMin + (pointer.x - plot.left) / plot.width * (plot.xMax - plot.xMin),
            plot.yMax - (pointer.y - plot.top) / plot.height * (plot.yMax - plot.yMin)};
        sized_ = false;
        enter(ClusterStage::shape);
        return false;
    case ClusterStage::shape:
        move(pointer, align, plot);
        if (!sized_) return false;
        frames_ = 0;
        enter(ClusterStage::place);
        return false;
    case ClusterStage::place:
        move(pointer, align, plot);
        if (tool_.law == core::CurveLaw::uniform) return true;
        enter(ClusterStage::spread);
        return false;
    case ClusterStage::spread:
        move(pointer, align, plot);
        return true;
    case ClusterStage::none: break;
    }
    return false;
}

void ClusterSketch::move(POINT pointer, bool align, const PlotTransform& plot) {
    if (stage_ == ClusterStage::shape) {
        const double scale = pixelsPerUnit(plot, curve_.unit);
        const double dx = pointer.x - (plot.left + (curve_.center[0] - plot.xMin) / (plot.xMax - plot.xMin) * plot.width);
        const double dy = plot.top + (plot.yMax - curve_.center[1]) / (plot.yMax - plot.yMin) * plot.height - pointer.y;
        const double reach = std::hypot(dx, dy);
        sized_ = reach >= kSmallest;
        if (!sized_) return;
        curve_.size = reach / scale;
        curve_.angle = std::atan2(dy, dx);
        if (align) curve_.angle = std::round(curve_.angle / (kPi / 2)) * (kPi / 2);
    } else if (tilted() && tool_.law != core::CurveLaw::uniform) follow(pointer, plot);
}

bool ClusterSketch::wheel(double notches) {
    if (stage_ != ClusterStage::shape || curve_.shape != core::CurveShape::ellipse) return false;
    curve_.aspect = std::clamp(curve_.aspect * std::pow(1.08, notches), 0.05, 1.0);
    return true;
}

bool ClusterSketch::tilt() {
    if (!tilted() || frames_ >= kTiltFrames) return false;
    ++frames_;
    return true;
}

Plot3DCamera ClusterSketch::camera() const {
    const double part = double(frames_) / kTiltFrames, eased = part * part * (3 - 2 * part);
    Plot3DCameraState state;
    state.boxAxes = true;
    state.equalHorizontalAxes = false;
    state.projection = Plot3DProjection::orthographic;   // the probability axis stays upright
    // The zoom and shift that fit the standing box to the plot, found once: the box is the same for every plot.
    static const std::array<double, 3> fit = [&] {
        auto standing = state;
        standing.azimuthDegrees = 284; standing.elevationDegrees = 34; standing.zoom = 1;
        const Plot3DCamera eye(standing);
        const Plot3DBounds box{{-1, -1, -1}, {1, 1, 1}};
        constexpr double side = 1000, scale = 0.39 * side;   // pixels of a shift by one: Plot3D.cpp, projectionScale
        double left = INFINITY, right = -INFINITY, top = INFINITY, bottom = -INFINITY;
        for (int corner = 0; corner < 8; ++corner) {
            const auto at = eye.project({corner & 1 ? 1. : -1., corner & 2 ? 1. : -1., corner & 4 ? 1. : -1.}, box, {0, 0, side, side});
            left = std::min(left, at.x); right = std::max(right, at.x); top = std::min(top, at.y); bottom = std::max(bottom, at.y);
        }
        return std::array<double, 3>{0.88 * side / std::max(right - left, bottom - top), (side - left - right) / 2 / scale, (top + bottom - side) / 2 / scale};
    }();
    constexpr double flat = 0.5 / 0.39;   // seen from above, the floor fills the plot it stands for
    state.azimuthDegrees = 270 + 14 * eased;
    state.elevationDegrees = 90 - 56 * eased;
    state.zoom = flat + (fit[0] - flat) * eased;
    state.panX = fit[1] * eased;
    state.panY = fit[2] * eased;
    return Plot3DCamera(state);
}

void ClusterSketch::follow(POINT pointer, const PlotTransform& plot) {
    const core::CurveDistribution curve(curve_);
    const auto figure = landscape(plot, {});
    const auto bounds = plot3DBounds(figure);
    const auto eye = camera();
    const Plot3DViewport view{plot.left, plot.top, plot.width, plot.height};
    double best = 0, least = INFINITY;
    for (int k = 0; k <= 720; ++k) {
        const double arc = curve.length() * k / 720;
        const auto p = curve.point(arc);
        const auto at = eye.project({p[0], p[1], 0}, bounds, view);
        const double distance = std::hypot(at.x - pointer.x, at.y - pointer.y);
        if (distance < least) { least = distance; best = arc; }
    }
    if (stage_ == ClusterStage::place) { curve_.mean = best / curve.length(); return; }
    double away = best - curve_.mean * curve.length();
    if (curve.closed()) away = std::remainder(away, curve.length());
    const double least_spread = 0.01 * curve.length() / curve_.size;
    double spread = std::max(std::abs(away) / curve_.size, least_spread);
    if (tool_.law == core::CurveLaw::exponential && away < 0) spread = -spread;
    curve_.spread = spread;
}

void ClusterSketch::addTo(Figure& figure) const {
    if (stage_ != ClusterStage::shape) return;
    if (sized_) figure.traces.push_back(line(along(core::CurveDistribution(curve_), 360), 1.8, 0.6));
    Trace centre = line({curve_.center}, 0, 0.6);
    centre.marker = true; centre.markerShape = "filled"; centre.lineStyle = "none"; centre.markerScale = 1.5;
    figure.traces.push_back(std::move(centre));
}

Figure ClusterSketch::landscape(const PlotTransform& plot, const Figure& frame) const {
    const core::CurveDistribution curve(curve_);
    auto reference = curve_;
    reference.spread = 1;
    // The box is as tall as the peak and a fixed height together, so a narrower law stands visibly higher in it.
    const double top = curve.peak() + 0.7 * core::CurveDistribution(reference).peak();
    Figure figure;
    figure.kind = "three_d";
    figure.xLabel = frame.xLabel; figure.yLabel = frame.yLabel; figure.zLabel = "p";
    figure.legendPlacement = "none";
    figure.boxAxes3D = true; figure.plain3D = true;
    figure.heightFloor3D = 0;
    figure.valueScale = "linear";
    Trace base = line({{plot.xMin, plot.yMin}, {plot.xMax, plot.yMin}, {plot.xMax, plot.yMax}, {plot.xMin, plot.yMax}, {plot.xMin, plot.yMin}}, 1, 1);
    base.color = "#B8C4CC";
    base.z.assign(base.x.size(), 0.0);
    Trace height;                      // one unseen corner that holds the box open
    height.x = {plot.xMin}; height.y = {plot.yMin}; height.z = {top};
    constexpr int pieces = 360, rows = 10;
    const auto path = along(curve, pieces);
    Trace foot = line(path, 2, 1), crest = line(path, 2, 1), curtain;
    foot.z.assign(path.size(), 0.0);
    std::vector<double> density;
    for (int k = 0; k <= pieces; ++k) density.push_back(curve.density(curve.length() * k / pieces));
    if (curve.closed()) density.back() = density.front();
    crest.z = density;
    curtain.encoding = "surface-scalar";
    curtain.colorMap = "viridis";
    curtain.colorLimits = {{0.0, top}};
    curtain.opacity = 0.5;
    curtain.zShape = {rows + 1, pieces + 1};
    for (int r = 0; r <= rows; ++r) for (int k = 0; k <= pieces; ++k) {
        curtain.x.push_back(path[k][0]); curtain.y.push_back(path[k][1]);
        curtain.z.push_back(density[k] * r / rows);
    }
    curtain.colorValues = curtain.z;
    for (auto* trace : {&base, &height, &foot, &crest, &curtain}) figure.traces.push_back(std::move(*trace));
    return figure;
}

void ClusterSketch::paint(Gdiplus::Graphics& graphics, const Gdiplus::RectF& card, const PlotTransform& plot, const Figure& frame,
                          const PointSet& points, const theme::Fonts& fonts) const {
    const auto figure = landscape(plot, frame);
    const auto eye = camera();
    figureCard(graphics, figure, card, fonts, plot, &eye);
    const auto bounds = plot3DBounds(figure);
    const Plot3DViewport view{plot.left, plot.top, plot.width, plot.height};
    const auto dot = [&](double x, double y, float radius, Gdiplus::Color colour) {
        if (!(x >= plot.xMin && x <= plot.xMax && y >= plot.yMin && y <= plot.yMax)) return;
        const auto at = eye.project({x, y, 0}, bounds, view);
        Gdiplus::SolidBrush brush(colour);
        graphics.FillEllipse(&brush, float(at.x) - radius, float(at.y) - radius, 2 * radius, 2 * radius);
    };
    const float size = float(std::clamp(plot.width / 90, 2.5, 5.0));
    for (const auto& point : points) dot(point[axes_.first], point[axes_.second], size, {120, 0, 113, 128});
    if (tool_.law == core::CurveLaw::uniform) return;
    const core::CurveDistribution curve(curve_);
    const double mean = curve_.mean * curve.length(), spread = curve_.spread * curve_.size;
    const auto place = [&](double arc) { const auto p = curve.point(arc); dot(p[0], p[1], size * 1.3f, theme::plotColor(kInk, 0)); };
    place(mean);
    if (stage_ != ClusterStage::spread) return;   // and how far the spread reaches
    place(mean + spread);
    if (tool_.law != core::CurveLaw::exponential) place(mean - spread);
}

}  // namespace dsl
