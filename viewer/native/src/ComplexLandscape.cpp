#include "ComplexLandscape.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace dsl {
namespace c = dynsyslab::core;

Figure buildComplexLandscape(const c::GridField& field, const std::string& name, double ceiling) {
    const auto& g = field.grid;
    if (g.axes.size() != 2 || !field.complexValued) throw std::invalid_argument("a landscape needs a complex function on a 2-D grid");
    const std::size_t nx = g.axes[0].points, ny = g.axes[1].points;
    const auto axis = [&](std::size_t a) { return a < g.domain.names.size() && !g.domain.names[a].empty() ? g.domain.names[a] : "x_" + std::to_string(a + 1); };
    if (!(ceiling > 0)) {
        std::vector<double> sizes;
        for (std::size_t k = 0; k < g.size(); ++k)
            if (field.status[k] == c::GridStatus::valid && std::isfinite(std::abs(field.value(k)))) sizes.push_back(std::abs(field.value(k)));
        if (sizes.empty()) ceiling = 1;
        else {
            std::nth_element(sizes.begin(), sizes.begin() + std::ptrdiff_t(sizes.size() * 3 / 4), sizes.end());
            ceiling = 3 * std::max(sizes[sizes.size() * 3 / 4], 1e-300);
        }
    }
    char clip[64];
    std::snprintf(clip, sizeof clip, "%.3g", ceiling);
    Figure f{"three_d", "|" + name + "| and arg " + name, axis(0), axis(1), false};
    f.zLabel = "|" + name + "|";
    f.boxAxes3D = true;
    f.colorLabel = "arg " + name;
    f.cameraAzimuthDegrees = -60;
    f.cameraElevationDegrees = 30;
    Trace t;
    t.label = name + " (|" + name + "| clipped at " + clip + ")";
    t.encoding = "surface-domain-color";
    t.zShape = {static_cast<int>(ny), static_cast<int>(nx)};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const auto xs = g.axisValues(0), ys = g.axisValues(1);
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i) {
            const auto k = i + nx * j;
            const auto v = field.value(k);
            const bool valid = field.status[k] == c::GridStatus::valid && std::isfinite(v.real()) && std::isfinite(v.imag());
            t.x.push_back(xs[i]);
            t.y.push_back(ys[j]);
            t.z.push_back(valid ? std::min(std::abs(v), ceiling) : nan);
            t.colorValues.push_back(valid ? std::arg(v) : nan);
        }
    f.traces.push_back(std::move(t));
    return f;
}

}  // namespace dsl
