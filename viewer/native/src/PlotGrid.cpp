#include "dynsyslab_viewer/PlotGrid.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {

std::vector<double> roundTicks(double low, double high, double target) {
    if (!(high > low) || !std::isfinite(low) || !std::isfinite(high)) return {};
    const double span = high - low, raw = span / std::max(1.0, target);
    const double magnitude = std::pow(10.0, std::floor(std::log10(raw)));
    const double r = raw / magnitude, step = magnitude * (r < 1.5 ? 1 : r < 3.5 ? 2 : r < 7.5 ? 5 : 10);
    std::vector<double> ticks;
    for (double tick = std::ceil(low / step - 1e-9) * step; tick <= high + 1e-9 * span; tick += step)
        ticks.push_back(std::abs(tick) < 1e-9 * span ? 0.0 : tick);
    // An axis that ends at -pi or pi is an angle's (StateDomain.hpp): a tick there, and no round value whose label would touch it.
    const auto end = [&](double at) {
        ticks.erase(std::remove_if(ticks.begin(), ticks.end(), [&](double tick) { return std::abs(tick - at) < 0.35 * step; }), ticks.end());
        ticks.insert(at < 0 ? ticks.begin() : ticks.end(), at);
    };
    if (piEnd(low) < 0) end(low);
    if (piEnd(high) > 0) end(high);
    return ticks;
}

int piEnd(double value) { return std::abs(std::abs(value) - 3.14159265358979323846) < 1e-9 ? (value < 0 ? -1 : 1) : 0; }

// A label needs about 80 pixels across and 44 up (figureCard's grid).
std::vector<double> plotGridValues(double low, double high, double pixels, double textScale, bool vertical) {
    const double room = (vertical ? 44.0 : 80.0) * std::max(0.1, textScale);
    return roundTicks(low, high, std::clamp(pixels / room, 2.0, vertical ? 7.0 : 6.0));
}

GridSnap snapToGrid(const PlotTransform& plot, double x, double y, double textScale, double reach) {
    GridSnap out{x, y, false, false};
    const auto nearest = [&](double value, double low, double high, double pixels, bool vertical, double& into) {
        if (!(high > low) || pixels <= 0) return false;
        const double perUnit = pixels / (high - low);
        double best = reach;
        bool found = false;
        for (const double line : plotGridValues(low, high, pixels, textScale, vertical))
            if (const double distance = std::abs(line - value) * perUnit; distance <= best) { best = distance; into = line; found = true; }
        return found;
    };
    out.onX = nearest(x, plot.xMin, plot.xMax, plot.width, false, out.x);
    out.onY = nearest(y, plot.yMin, plot.yMax, plot.height, true, out.y);
    return out;
}

}  // namespace dsl
