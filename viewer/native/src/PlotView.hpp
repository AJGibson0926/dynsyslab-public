#pragma once
// How a plot's axes zoom, and how an axis that is an angle keeps to one turn: the bifurcation diagram and the Poincare section
// follow the same rules.
#include <algorithm>
#include <cmath>
#include <limits>

namespace dsl {

double sweepWrappedValue(double value, double first, double period);

// Scales the axis about `anchor`; a range too short for the numbers to resolve stays as it is.
inline void zoomAxis(double anchor, double factor, double& low, double& high) {
    if (factor == 1.0) return;
    const double a = anchor + (low - anchor) * factor, b = anchor + (high - anchor) * factor;
    const double least = 32 * std::numeric_limits<double>::epsilon() * std::max(std::abs(a), std::abs(b));
    if (std::isfinite(b - a) && b - a > least) { low = a; high = b; }
}

// An angle's axis: at most one turn, which is then -period/2 to period/2; a shorter range may start anywhere and cross the seam.
inline void keepToOneTurn(double& low, double& high, double period) {
    if (!(period > 0.0)) return;
    const double half = period / 2.0, span = high - low;
    if (!(span > 0.0) || span > period * (1 + 8 * std::numeric_limits<double>::epsilon())) {
        low = -half;
        high = half;
    } else {
        low = sweepWrappedValue(low, -half, period);
        high = low + std::min(span, period);
    }
}

}  // namespace dsl
