#include "dynsyslab_viewer/Plot3D.hpp"
#include "TrajectoryTorusSection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace dsl {
namespace {

constexpr double pi = 3.14159265358979323846;

double projectionScale(const Plot3DViewport& viewport) {
    return 0.39 * std::max(1.0, std::min(viewport.width, viewport.height));
}

double radians(double degrees) { return degrees * pi / 180.0; }

double finiteOr(double value, double fallback) {
    return std::isfinite(value) ? value : fallback;
}

double dot(Plot3DPoint a, Plot3DPoint b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Plot3DPoint subtract(Plot3DPoint a, Plot3DPoint b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

Plot3DPoint interpolate(Plot3DPoint a, Plot3DPoint b, double fraction) {
    return {a.x + fraction * (b.x - a.x),
            a.y + fraction * (b.y - a.y),
            a.z + fraction * (b.z - a.z)};
}

Plot3DPoint tracePoint(const Trace& trace, std::size_t index) {
    return {trace.x[index], trace.y[index], trace.z[index]};
}

bool finite(Plot3DPoint point) {
    return std::isfinite(point.x) && std::isfinite(point.y)
        && std::isfinite(point.z);
}

Plot3DProbe segmentProbe(const Plot3DPoint& firstValue,
                         const Plot3DPoint& secondValue,
                         Plot3DProjectedPoint first,
                         Plot3DProjectedPoint second,
                         std::size_t traceIndex,
                         std::size_t segmentIndex,
                         double mouseX, double mouseY) {
    const double dx = second.x - first.x;
    const double dy = second.y - first.y;
    const double lengthSquared = dx * dx + dy * dy;
    const double fraction = lengthSquared > 0.0
        ? std::clamp(((mouseX - first.x) * dx + (mouseY - first.y) * dy)
            / lengthSquared, 0.0, 1.0)
        : 0.0;
    Plot3DProbe result;
    result.traceIndex = traceIndex;
    result.segmentIndex = segmentIndex;
    result.segmentFraction = fraction;
    result.value = interpolate(firstValue, secondValue, fraction);
    result.projected = {
        first.x + fraction * dx,
        first.y + fraction * dy,
        first.depth + fraction * (second.depth - first.depth), true};
    result.distancePixels = std::hypot(result.projected.x - mouseX,
                                       result.projected.y - mouseY);
    return result;
}

}  // namespace

bool Plot3DCameraState::operator==(const Plot3DCameraState& other) const {
    return azimuthDegrees == other.azimuthDegrees
        && elevationDegrees == other.elevationDegrees
        && zoom == other.zoom && panX == other.panX && panY == other.panY
        && projection == other.projection && boxAxes == other.boxAxes
        && equalHorizontalAxes == other.equalHorizontalAxes
        && xScale == other.xScale && yScale == other.yScale && zScale == other.zScale;
}

bool Plot3DControlBounds::contains(double x, double y) const {
    return x >= left && x <= left + width && y >= top && y <= top + height;
}

Plot3DCamera::Plot3DCamera(Plot3DCameraState state) : state_(state) {
    normalize();
}

void Plot3DCamera::setState(Plot3DCameraState state) {
    state_ = state;
    normalize();
}

void Plot3DCamera::reset() { state_ = {}; }

void Plot3DCamera::normalize() {
    state_.azimuthDegrees = finiteOr(state_.azimuthDegrees, 42.0);
    state_.azimuthDegrees = std::fmod(state_.azimuthDegrees, 360.0);
    if (state_.azimuthDegrees < 0.0) state_.azimuthDegrees += 360.0;
    const bool poleSnap = std::abs(state_.elevationDegrees) == 90.0;
    const double elevationLimit = state_.boxAxes || poleSnap ? 90.0 : 89.0;
    state_.elevationDegrees = std::clamp(finiteOr(state_.elevationDegrees, 24.0),
                                          -elevationLimit, elevationLimit);
    state_.zoom = std::clamp(finiteOr(state_.zoom, 1.0), 0.12, 16.0);
    state_.panX = std::clamp(finiteOr(state_.panX, 0.0), -4.0, 4.0);
    state_.panY = std::clamp(finiteOr(state_.panY, 0.0), -4.0, 4.0);
    for (auto* scale : {&state_.xScale, &state_.yScale, &state_.zScale}) *scale = std::clamp(finiteOr(*scale, 1.0), 0.02, 50.0);
}

void Plot3DCamera::scaleAxes(double x, double y, double z) {
    state_.xScale *= x; state_.yScale *= y; state_.zScale *= z;
    normalize();
}

void Plot3DCamera::alignAxis(int axis) {
    if (axis == 2) {
        state_.azimuthDegrees = 270.0;
        state_.elevationDegrees = state_.elevationDegrees == 90.0 ? -90.0 : 90.0;
    } else {
        const double azimuth = 90.0 * axis;
        const bool sameSide = state_.azimuthDegrees == azimuth && state_.elevationDegrees == 0.0;
        state_.azimuthDegrees = azimuth + (sameSide ? 180.0 : 0.0);
        state_.elevationDegrees = 0.0;
    }
    state_.panX = state_.panY = 0.0;
    normalize();
}

void Plot3DCamera::orbit(double pixelDeltaX, double pixelDeltaY,
                         bool constrainAxis) {
    if (constrainAxis) {
        if (std::abs(pixelDeltaX) >= std::abs(pixelDeltaY)) pixelDeltaY = 0.0;
        else pixelDeltaX = 0.0;
    }
    // A drag moves the near face in the pointer direction. The camera orbits the other way.
    state_.azimuthDegrees -= pixelDeltaX * 0.35;
    state_.elevationDegrees += pixelDeltaY * 0.35;
    normalize();
}

void Plot3DCamera::pan(double pixelDeltaX, double pixelDeltaY,
                       const Plot3DViewport& viewport) {
    const double side = std::max(1.0, std::min(viewport.width, viewport.height));
    state_.panX += pixelDeltaX / (side * 0.42 * state_.zoom);
    state_.panY -= pixelDeltaY / (side * 0.42 * state_.zoom);
    normalize();
}

void Plot3DCamera::zoomBy(double factor) {
    if (std::isfinite(factor) && factor > 0.0) state_.zoom *= factor;
    normalize();
}

void Plot3DCamera::zoomDrag(double pixelDeltaY) {
    zoomBy(std::exp(-pixelDeltaY * 0.012));
}

void Plot3DCamera::zoomAt(double factor, double pixelX, double pixelY, const Plot3DViewport& viewport) {
    const double previous = state_.zoom;
    zoomBy(factor);
    const double shift = (1.0 / state_.zoom - 1.0 / previous) / projectionScale(viewport);
    state_.panX += (pixelX - viewport.left - viewport.width * 0.5) * shift;
    state_.panY -= (pixelY - viewport.top - viewport.height * 0.5) * shift;
    normalize();
}

void Plot3DCamera::toggleProjection() {
    state_.projection = state_.projection == Plot3DProjection::perspective
        ? Plot3DProjection::orthographic : Plot3DProjection::perspective;
}

void Plot3DCamera::apply(Plot3DControl control) {
    switch (control) {
    case Plot3DControl::orbit_left: orbit(-22.0, 0.0); break;
    case Plot3DControl::orbit_right: orbit(22.0, 0.0); break;
    case Plot3DControl::orbit_up: orbit(0.0, -22.0); break;
    case Plot3DControl::orbit_down: orbit(0.0, 22.0); break;
    case Plot3DControl::pan_left: state_.panX -= 0.09; break;
    case Plot3DControl::pan_right: state_.panX += 0.09; break;
    case Plot3DControl::pan_up: state_.panY += 0.09; break;
    case Plot3DControl::pan_down: state_.panY -= 0.09; break;
    case Plot3DControl::zoom_in: zoomBy(1.18); break;
    case Plot3DControl::zoom_out: zoomBy(1.0 / 1.18); break;
    case Plot3DControl::toggle_projection: toggleProjection(); break;
    case Plot3DControl::reset: reset(); break;
    case Plot3DControl::align_x: alignAxis(0); break;
    case Plot3DControl::align_y: alignAxis(1); break;
    case Plot3DControl::align_z: alignAxis(2); break;
    case Plot3DControl::none: break;
    }
    normalize();
}

Plot3DProjectedPoint Plot3DCamera::project(
    Plot3DPoint point, const Plot3DBounds& bounds,
    const Plot3DViewport& viewport) const {
    const Plot3DPoint center{
        (bounds.minimum.x + bounds.maximum.x) * 0.5,
        (bounds.minimum.y + bounds.maximum.y) * 0.5,
        (bounds.minimum.z + bounds.maximum.z) * 0.5};
    const double span = std::max({
        bounds.maximum.x - bounds.minimum.x,
        bounds.maximum.y - bounds.minimum.y,
        bounds.maximum.z - bounds.minimum.z, 1.0e-14});
    Plot3DPoint normalized = subtract(point, center);
    if (state_.boxAxes) {  // each axis fills the box independently
        const double xSpan = std::max(bounds.maximum.x - bounds.minimum.x, 1.0e-14);
        const double ySpan = std::max(bounds.maximum.y - bounds.minimum.y, 1.0e-14);
        normalized.x *= 2.0 / (state_.equalHorizontalAxes ? std::max(xSpan, ySpan) : xSpan);
        normalized.y *= 2.0 / (state_.equalHorizontalAxes ? std::max(xSpan, ySpan) : ySpan);
        normalized.z *= 2.0 / std::max(bounds.maximum.z - bounds.minimum.z, 1.0e-14);
    } else {
        normalized.x *= 2.0 / span;
        normalized.y *= 2.0 / span;
        normalized.z *= 2.0 / span;
    }
    normalized.x *= state_.xScale; normalized.y *= state_.yScale; normalized.z *= state_.zScale;

    const double azimuth = radians(state_.azimuthDegrees);
    const double elevation = radians(state_.elevationDegrees);
    const Plot3DPoint right{-std::sin(azimuth), std::cos(azimuth), 0.0};
    const Plot3DPoint up{-std::sin(elevation) * std::cos(azimuth),
                         -std::sin(elevation) * std::sin(azimuth),
                         std::cos(elevation)};
    const Plot3DPoint forward{std::cos(elevation) * std::cos(azimuth),
                              std::cos(elevation) * std::sin(azimuth),
                              std::sin(elevation)};
    const double horizontal = dot(normalized, right);
    const double vertical = dot(normalized, up);
    const double depth = dot(normalized, forward);
    double perspective = 1.0;
    if (state_.projection == Plot3DProjection::perspective)
        perspective = 3.4 / std::max(0.45, 3.4 - depth);
    const double scale = projectionScale(viewport) * state_.zoom;
    return {viewport.left + viewport.width * 0.5
                + (horizontal * perspective + state_.panX) * scale,
            viewport.top + viewport.height * 0.5
                - (vertical * perspective + state_.panY) * scale,
            depth, std::isfinite(horizontal) && std::isfinite(vertical)};
}

double Plot3DHeightScale::forward(double z) const {
    if (!logarithmic || !std::isfinite(z)) return z;
    return z > 0 ? std::max(std::log10(z), floorExponent) : floorExponent;
}

double Plot3DHeightScale::inverse(double z) const {
    return logarithmic && std::isfinite(z) ? std::pow(10.0, z) : z;
}

Plot3DHeightScale plot3DHeightScale(const Figure& figure) {
    Plot3DHeightScale scale;
    if (figure.kind != "three_d" || !figure.boxAxes3D || figure.valueScale == "linear"
        || figure.fixedBounds3D) return scale;
    std::vector<double> positive;
    for (const auto& trace : figure.traces)
        for (const double z : trace.z) if (std::isfinite(z) && z > 0) positive.push_back(z);
    if (positive.empty()) return scale;
    std::sort(positive.begin(), positive.end());
    const double top = positive.back();
    if (figure.valueScale != "log" && figure.valueScale != "symlog") {   // auto
        const double low = positive[(positive.size() - 1) * 5 / 100];
        const double high = positive[(positive.size() - 1) * 95 / 100];
        if (!(std::log10(std::max(high, top * 1e-12)) - std::log10(low) >= 3.0)) return scale;
    }
    scale.logarithmic = true;
    scale.floorExponent = std::max(std::floor(std::log10(positive.front())), std::floor(std::log10(top)) - 6.0);
    return scale;
}

Figure plot3DDisplayFigure(const Figure& figure) {
    const auto scale = plot3DHeightScale(figure);
    if (!scale.logarithmic) return figure;
    Figure result = figure;
    for (auto& trace : result.traces)
        for (auto& z : trace.z) z = scale.forward(z);
    for (auto& annotation : result.annotations)
        if (annotation.z) annotation.z = scale.forward(*annotation.z);
    if (result.heightFloor3D) result.heightFloor3D = scale.forward(*result.heightFloor3D);
    return result;
}

Plot3DBounds plot3DBounds(const Figure& figure) {
    if (const auto& bounds = figure.fixedBounds3D)
        return {{(*bounds)[0], (*bounds)[1], (*bounds)[2]},
                {(*bounds)[3], (*bounds)[4], (*bounds)[5]}};
    if (const auto& torus = figure.trajectoryTorus) {
        const double height = std::max(torus->minorRadius, trajectoryTorusSectionHalfSide(*torus));
        const double radius = torus->majorRadius + height;
        // Room below for the parameter's label, as the drive axis has room above.
        return {{-radius, -radius, -height - 2.5 * torus->minorRadius}, {radius, radius, std::max(height, trajectoryTorusAxisTop(*torus))}};
    }
    Plot3DBounds result{{std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity(),
                         std::numeric_limits<double>::infinity()},
                        {-std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity(),
                         -std::numeric_limits<double>::infinity()}};
    for (const auto& trace : figure.traces) {
        const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
        for (std::size_t index = 0; index < count; ++index) {
            const auto point = tracePoint(trace, index);
            if (!finite(point)) continue;
            result.minimum.x = std::min(result.minimum.x, point.x);
            result.minimum.y = std::min(result.minimum.y, point.y);
            result.minimum.z = std::min(result.minimum.z, point.z);
            result.maximum.x = std::max(result.maximum.x, point.x);
            result.maximum.y = std::max(result.maximum.y, point.y);
            result.maximum.z = std::max(result.maximum.z, point.z);
        }
    }
    if (!finite(result.minimum) || !finite(result.maximum)) return {};
    auto expand = [](double& low, double& high) {
        if (std::abs(high - low) < 1.0e-14) { low -= 0.5; high += 0.5; }
        const double margin = (high - low) * 0.045;
        low -= margin; high += margin;
    };
    expand(result.minimum.x, result.maximum.x);
    expand(result.minimum.y, result.maximum.y);
    expand(result.minimum.z, result.maximum.z);
    if (figure.heightFloor3D && *figure.heightFloor3D < result.maximum.z)
        result.minimum.z = *figure.heightFloor3D;
    return result;
}

std::optional<Plot3DProbe> nearestPlot3DProbe(
    const Figure& sourceFigure, const Plot3DCamera& camera,
    const Plot3DViewport& viewport, double pixelX, double pixelY,
    double maximumDistancePixels, std::optional<std::size_t> onlyTrace) {
    const auto heightScale = plot3DHeightScale(sourceFigure);
    const Figure figure = plot3DDisplayFigure(sourceFigure);
    const auto bounds = plot3DBounds(figure);
    std::optional<Plot3DProbe> best;
    for (std::size_t traceIndex = 0; traceIndex < figure.traces.size(); ++traceIndex) {
        if (onlyTrace && *onlyTrace != traceIndex) continue;
        const auto& trace = figure.traces[traceIndex];
        const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
        if (!count) continue;
        Plot3DPoint previousValue = tracePoint(trace, 0);
        auto previous = camera.project(previousValue, bounds, viewport);
        for (std::size_t index = 1; index < count; ++index) {
            const auto currentValue = tracePoint(trace, index);
            const auto current = camera.project(currentValue, bounds, viewport);
            if (finite(previousValue) && finite(currentValue)
                && previous.visible && current.visible) {
                const auto candidate = segmentProbe(previousValue, currentValue,
                    previous, current, traceIndex, index - 1, pixelX, pixelY);
                if (!best || candidate.distancePixels < best->distancePixels)
                    best = candidate;
            }
            previousValue = currentValue;
            previous = current;
        }
    }
    if (!best || best->distancePixels > maximumDistancePixels) return std::nullopt;
    best->value.z = heightScale.inverse(best->value.z);   // report the physical height
    return best;
}

std::optional<Plot3DProbe> resolvePlot3DProbe(
    const Figure& sourceFigure, const Plot3DCamera& camera,
    const Plot3DViewport& viewport, std::size_t traceIndex,
    std::size_t segmentIndex, double segmentFraction) {
    if (traceIndex >= sourceFigure.traces.size()) return std::nullopt;
    const auto heightScale = plot3DHeightScale(sourceFigure);
    const Figure figure = plot3DDisplayFigure(sourceFigure);
    const auto& trace = figure.traces[traceIndex];
    const auto count = std::min({trace.x.size(), trace.y.size(), trace.z.size()});
    if (!count) return std::nullopt;
    const auto firstIndex = std::min(segmentIndex, count - 1);
    const auto secondIndex = std::min(firstIndex + 1, count - 1);
    const auto firstValue = tracePoint(trace, firstIndex);
    const auto secondValue = tracePoint(trace, secondIndex);
    const auto bounds = plot3DBounds(figure);
    if (!finite(firstValue) || !finite(secondValue)) return std::nullopt;
    Plot3DProbe result;
    result.traceIndex = traceIndex;
    result.segmentIndex = firstIndex;
    result.segmentFraction = std::clamp(segmentFraction, 0.0, 1.0);
    result.value = interpolate(firstValue, secondValue, result.segmentFraction);
    result.projected = camera.project(result.value, bounds, viewport);
    result.value.z = heightScale.inverse(result.value.z);
    result.distancePixels = 0.0;
    return result.projected.visible ? std::optional<Plot3DProbe>(result)
                                    : std::nullopt;
}

std::array<Plot3DControlBounds, 4> plot3DOrientationControls(const Plot3DViewport& viewport, float scale) {
    if (viewport.width < 112 * scale || viewport.height < 104 * scale) return {};
    const double left = viewport.left + viewport.width - 94 * scale, top = viewport.top + 62 * scale;
    const auto control = [&](Plot3DControl action, int column) {
        return Plot3DControlBounds{action, left + (5 + 22*column)*scale, top, 19*scale, 19*scale};
    };
    return {control(Plot3DControl::align_x, 0), control(Plot3DControl::align_y, 1),
        control(Plot3DControl::align_z, 2), control(Plot3DControl::reset, 3)};
}

Plot3DControl hitPlot3DOrientation(const Plot3DViewport& viewport, double x, double y, float scale) {
    for (const auto& control : plot3DOrientationControls(viewport, scale))
        if (control.control != Plot3DControl::none && control.contains(x, y)) return control.control;
    return Plot3DControl::none;
}

}  // namespace dsl
