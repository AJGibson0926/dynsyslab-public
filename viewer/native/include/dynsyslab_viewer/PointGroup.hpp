#pragma once
// Moving several points of a state space together, as the point board does while Ctrl is held: a translation, a rigid
// rotation, a scaling, or a similarity (rotation and scaling at once) about the points' centre of mass. The plane is the
// pair of coordinates being dragged, measured in pixels, so a rotation looks rigid whatever the units of the axes are.
#include "dynsyslab_viewer/PlotGestures.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace dsl {

using PointSet = std::vector<std::vector<double>>;

enum class GroupMotion { translate, rotate, similarity };

struct GroupPlane {
    std::size_t x{}, y{};              // the coordinates of the plane; equal for a system with one state
    double xScale{1}, yScale{1};       // pixels per unit
};

[[nodiscard]] std::vector<double> centreOfMass(const PointSet& points, const std::vector<std::size_t>& members);

// `points` with `members` moved so that the grabbed member follows the cursor from `from` to `to` (in the plane's units).
// Nothing when the motion is undefined, for instance a rotation grabbed at the centre of mass.
[[nodiscard]] std::optional<PointSet> moveGroup(const PointSet& points, const std::vector<std::size_t>& members,
    const GroupPlane& plane, GroupMotion motion, std::pair<double, double> from, std::pair<double, double> to);

// How a curve was moved: x -> centre + M (x - centre) + shift in the plane of the coordinates x and y, and the other
// coordinates scaled by `scale` about the centre.
struct CurveMotion {
    std::size_t x{}, y{};
    std::vector<double> centre;
    std::array<double, 4> matrix{1, 0, 0, 1};
    std::array<double, 2> shift{};
    double scale = 1;
    [[nodiscard]] std::vector<double> apply(std::vector<double> state) const;
    [[nodiscard]] CurveMotion after(const CurveMotion& first) const;   // both about the same centre in the same plane, without shifts
};

// The motion of a drag from `from` to `to`, or of `notches` of the wheel (8 % or 5 degrees each), about `centre`: a size, a
// width (x), a height (y) or a turn, rigid on the screen; `both` turns and sizes at once. None when it is undefined, such as a turn taken hold of at
// the centre.
[[nodiscard]] std::optional<CurveMotion> dragMotion(gesture::Action action, bool both, const GroupPlane& plane,
    const std::vector<double>& centre, std::pair<double, double> from, std::pair<double, double> to);
[[nodiscard]] CurveMotion wheelMotion(gesture::Action action, const GroupPlane& plane, const std::vector<double>& centre, double notches);

}  // namespace dsl
