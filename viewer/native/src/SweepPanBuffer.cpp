// The picture of a zoomed diagram is drawn larger than the view: a drag then only moves it. It is drawn again around the view
// when the view comes near its edge, and once the gesture has ended; what is already drawn is moved over by whole pixels, so
// the visible part never starts from a coarser picture (SweepRefiner::carry and adopt).
#include "dynsyslab_viewer/SweepFigure.hpp"
#include "SweepPlot.hpp"

#include <algorithm>
#include <cmath>

namespace dsl {
void SweepPlot::addPanBuffer(SweepRasterRequest& request, double period, double budget) {
    const auto shown = request.projection;
    const auto& v = shown.view;
    const double dx = (v.x1 - v.x0) / shown.width, dy = (v.y1 - v.y0) / shown.height;
    // A quarter of the view on every side, less when that would take too much memory; never more than a full turn of an angle.
    double part = 0.25;
    while (part > 0.02 && shown.width * (1 + 2 * part) * shown.height * (1 + 2 * part) > budget) part *= 0.8;
    if (part <= 0.02) { panBuffer_.reset(); return; }
    const int marginX = int(shown.width * part);
    int marginY = int(shown.height * part);
    if (period > 0) marginY = std::clamp(int(std::floor((period / dy - shown.height) / 2 - 1e-6)), 0, marginY);
    const bool fullTurn = period > 0 && v.y1 - v.y0 >= period * (1 - 1e-9);   // repeated copies cover every vertical shift

    const auto same = [&](double a, double b, double unit) { return std::abs(a - b) <= 1e-7 * unit; };
    double x0 = v.x0 - marginX * dx, y0 = v.y0 - marginY * dy;
    if (panBuffer_) {
        const auto& old = panBuffer_->projection;
        const auto& b = old.view;
        const double oldDx = (b.x1 - b.x0) / old.width, oldDy = (b.y1 - b.y0) / old.height;
        if (old.sameAxes(shown) && panBuffer_->marginX == marginX && panBuffer_->marginY == marginY
            && old.width == shown.width + 2 * marginX && old.height == shown.height + 2 * marginY
            && same(oldDx * old.width, dx * old.width, dx) && same(oldDy * old.height, dy * old.height, dy)) {
            const double offX = (x0 - b.x0) / dx, offY = fullTurn ? 0 : (y0 - b.y0) / dy;
            const bool gesture = drag_.has_value();
            const double freeX = gesture ? marginX * 2.0 / 3 : 0.25, freeY = gesture ? marginY * 2.0 / 3 : 0.25;
            if (std::abs(offX) <= freeX && std::abs(offY) <= freeY) {
                request.projection = old; request.marginX = marginX; request.marginY = marginY;
                return;
            }
            const auto aligned = [&](double from, double off, double unit, double wanted) {
                return std::abs(off - std::round(off)) < 0.25 || gesture ? from + std::round(off) * unit : wanted;
            };
            x0 = aligned(b.x0, offX, dx, x0);
            y0 = fullTurn ? b.y0 : aligned(b.y0, offY, dy, y0);
        }
    }
    auto& p = request.projection;
    p.width = shown.width + 2 * marginX; p.height = shown.height + 2 * marginY;
    p.view = {x0, x0 + p.width * dx, y0, y0 + p.height * dy};
    if (period > 0 && marginY > 0) p.valuePeriod = period;
    request.marginX = marginX; request.marginY = marginY;
    panBuffer_ = PanBuffer{p, marginX, marginY};
}
}  // namespace dsl
