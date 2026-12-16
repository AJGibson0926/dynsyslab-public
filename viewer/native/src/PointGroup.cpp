#include "dynsyslab_viewer/PointGroup.hpp"

#include <algorithm>
#include <cmath>
#include <complex>

namespace dsl {

std::vector<double> centreOfMass(const PointSet& points, const std::vector<std::size_t>& members) {
    std::vector<double> centre(points.empty() ? 0 : points.front().size());
    for (const auto member : members)
        for (std::size_t k = 0; k < centre.size(); ++k) centre[k] += points[member][k] / double(members.size());
    return centre;
}

std::optional<PointSet> moveGroup(const PointSet& points, const std::vector<std::size_t>& members,
    const GroupPlane& plane, GroupMotion motion, std::pair<double, double> from, std::pair<double, double> to) {
    const bool line = plane.x == plane.y;
    auto moved = points;
    if (motion == GroupMotion::translate) {
        for (const auto member : members) {
            moved[member][plane.x] += to.first - from.first;
            if (!line) moved[member][plane.y] += to.second - from.second;
        }
        return moved;
    }
    const auto centre = centreOfMass(points, members);
    // Points of the plane are complex numbers in pixels; a rotation and scaling is multiplication by one number.
    const auto pixels = [&](double x, double y) {
        return std::complex<double>((x - centre[plane.x]) * plane.xScale, line ? 0 : (y - centre[plane.y]) * plane.yScale);
    };
    const auto before = pixels(from.first, from.second), after = pixels(to.first, to.second);
    if (std::abs(before) < 3 || (motion == GroupMotion::rotate && std::abs(after) < 3)) return {};
    auto turn = after / before;
    if (motion == GroupMotion::rotate) {
        if (line) return {};
        turn /= std::abs(turn);
    }
    for (const auto member : members) {
        const auto place = turn * pixels(points[member][plane.x], points[member][plane.y]);
        moved[member][plane.x] = centre[plane.x] + place.real() / plane.xScale;
        if (!line) moved[member][plane.y] = centre[plane.y] + place.imag() / plane.yScale;
    }
    return moved;
}

std::vector<double> CurveMotion::apply(std::vector<double> state) const {
    const double dx = state[x] - centre[x], dy = state[y] - centre[y];
    for (std::size_t k = 0; k < state.size(); ++k) if (k != x && k != y) state[k] = centre[k] + scale * (state[k] - centre[k]);
    if (x == y) { state[x] = centre[x] + matrix[0] * dx + shift[0]; return state; }
    state[x] = centre[x] + matrix[0] * dx + matrix[1] * dy + shift[0];
    state[y] = centre[y] + matrix[2] * dx + matrix[3] * dy + shift[1];
    return state;
}

CurveMotion CurveMotion::after(const CurveMotion& first) const {
    auto out = *this;
    const auto &a = matrix, &b = first.matrix;
    out.matrix = {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
    out.scale = scale * first.scale;
    return out;
}

namespace {
// A turn and a uniform scale, one complex number on the screen, as a matrix of the plane's own units.
CurveMotion turned(const GroupPlane& plane, const std::vector<double>& centre, std::complex<double> by, double scale) {
    CurveMotion out{plane.x, plane.y, centre};
    const double ratio = plane.yScale / plane.xScale;
    out.matrix = {by.real(), -by.imag() * ratio, by.imag() / ratio, by.real()};
    out.scale = scale;
    return out;
}
CurveMotion stretched(gesture::Action action, const GroupPlane& plane, const std::vector<double>& centre, double factor) {
    CurveMotion out{plane.x, plane.y, centre};
    out.matrix = {action == gesture::Action::height ? 1 : factor, 0, 0, action == gesture::Action::width ? 1 : factor};
    if (action == gesture::Action::size) out.scale = factor;
    return out;
}
}  // namespace

std::optional<CurveMotion> dragMotion(gesture::Action action, bool both, const GroupPlane& plane,
    const std::vector<double>& centre, std::pair<double, double> from, std::pair<double, double> to) {
    const bool line = plane.x == plane.y;
    const auto pixels = [&](std::pair<double, double> p) {
        return std::complex<double>((p.first - centre[plane.x]) * plane.xScale, line ? 0 : (p.second - centre[plane.y]) * plane.yScale);
    };
    const auto before = pixels(from), after = pixels(to);
    if (action == gesture::Action::turn) {
        if (line || std::abs(before) < 3 || std::abs(after) < 3) return {};
        const auto by = after / before;
        return both ? turned(plane, centre, by, std::abs(by)) : turned(plane, centre, by / std::abs(by), 1);
    }
    // The edge taken hold of follows the pointer. Close to the centre, where the ratio would jump, 120 pixels double it.
    const auto ratio = [](double a, double b) { return std::abs(a) < 12 ? std::exp((b - a) / 173) : b / a; };
    double factor = 1;
    if (action == gesture::Action::width) factor = ratio(before.real(), after.real());
    else if (action == gesture::Action::height) factor = ratio(before.imag(), after.imag());
    else factor = std::abs(before) < 12 ? std::exp((after.real() - before.real()) / 173) : std::abs(after) / std::abs(before);
    if (line && action == gesture::Action::height) return {};
    return stretched(action, plane, centre, std::max(factor, 0.01));
}

CurveMotion wheelMotion(gesture::Action action, const GroupPlane& plane, const std::vector<double>& centre, double notches) {
    if (action == gesture::Action::turn && plane.x != plane.y) return turned(plane, centre, std::polar(1.0, notches * 3.14159265358979323846 / 36), 1);
    return stretched(action == gesture::Action::turn ? gesture::Action::size : action, plane, centre, std::pow(1.08, notches));
}

}  // namespace dsl
