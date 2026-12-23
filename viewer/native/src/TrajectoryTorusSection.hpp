#pragma once

#include "dynsyslab_viewer/Plot3D.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {

struct TrajectoryTorusSection {
    double radius, directionX, directionY, halfSide;

    [[nodiscard]] Plot3DPoint point(double radialOffset, double height) const {
        return {(radius + radialOffset) * directionX, (radius + radialOffset) * directionY, height};
    }
};

inline double trajectoryTorusSectionHalfSide(const Figure::TrajectoryTorus& torus) {
    return std::min(torus.majorRadius, 1.23 * torus.minorRadius);
}

// The drive axis rises well over the torus; omega winds around it there, clear of the tube.
inline double trajectoryTorusAxisTop(const Figure::TrajectoryTorus& torus) { return 4.3 * torus.minorRadius; }
inline double trajectoryTorusWindingLevel(const Figure::TrajectoryTorus& torus) { return 3.4 * torus.minorRadius; }

inline std::optional<TrajectoryTorusSection> trajectoryTorusSection(const Figure::TrajectoryTorus& torus) {
    if (!torus.sectionPhase) return std::nullopt;
    const double angle = *torus.sectionPhase;
    // Enclose the tube circle with a margin on the one, positive-radius meridian.
    return TrajectoryTorusSection{torus.majorRadius, std::cos(angle), std::sin(angle),
        trajectoryTorusSectionHalfSide(torus)};
}

}  // namespace dsl
