#include "dynsyslab_viewer/MathText.hpp"
#include "dynsyslab_viewer/PlotGrid.hpp"
#include "dynsyslab_viewer/StateDomain.hpp"
#include "dynsyslab_viewer/PlotInteractionModel.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

bool near(double first, double second) {
    return std::abs(first - second) < 1.0e-9;
}

}  // namespace

int main() {
    try {
        dsl::Figure figure;
        dsl::Trace curve;
        curve.x = {0.0, 10.0}; curve.y = {0.0, 10.0};
        figure.traces.push_back(curve);
        dsl::Trace heat; heat.heatmap = true;
        heat.x = {0.0, 10.0}; heat.y = {0.0, 10.0};
        figure.traces.push_back(heat);
        const dsl::PlotTransform transform{0.0, 0.0, 100.0, 100.0,
                                           0.0, 10.0, 0.0, 10.0};

        require(dsl::containsPixel(transform, 25.0, 75.0),
            "plot-background containment failed");
        const auto probe = dsl::nearestCurveProbe(figure, transform,
                                                   50.0, 50.0, 2.0);
        require(probe.has_value(), "curve segment was not hit");
        require(probe->traceIndex == 0 && near(probe->x, 5.0)
            && near(probe->y, 5.0), "curve hit did not interpolate data coordinates");
        require(!dsl::nearestCurveProbe(figure, transform, 50.0, 75.0, 3.0),
            "distant background incorrectly hit a curve");
        const auto restored = dsl::resolveCurveProbe(figure, transform,
            probe->traceIndex, probe->segmentIndex, probe->segmentFraction);
        require(restored && near(restored->pixelX, 50.0),
            "pinned probe could not be restored after rendering");

        const auto panned = dsl::panPlotTransform(transform, 10.0, -20.0);
        require(near(panned.xMin, -1.0) && near(panned.xMax, 9.0)
            && near(panned.yMin, -2.0) && near(panned.yMax, 8.0),
            "background drag did not pan both axes correctly");

        dsl::PlotInteractionSession session(figure, transform);
        session.move(50.0, 50.0);
        require(session.state().pointer == dsl::PlotPointerKind::curve
            && session.state().hover, "session did not enter curve-pointer mode");
        session.press(50.0, 50.0);
        require(session.state().pinned
            && session.state().gesture == dsl::PlotGestureKind::probe_drag,
            "session did not pin the curve probe");
        session.drag(75.0, 25.0); session.release();
        require(session.state().pinned && near(session.state().pinned->x, 7.5),
            "session did not drag the pinned probe along its curve");
        session.move(10.0, 20.0);
        require(session.state().pointer == dsl::PlotPointerKind::background,
            "session did not enter background-move mode");
        session.press(10.0, 20.0); session.drag(20.0, 30.0); session.release();
        require(near(session.state().transform.xMin, -1.0)
            && near(session.state().transform.yMin, 1.0),
            "session background drag did not pan the plot");

        const auto spans = dsl::parseMathText(L"$\\psi_{12}^{*}$");
        require(spans.size() == 3, "legend math-text span count failed");
        require(spans[0].text == L"\u03c8", "legend Greek symbol parsing failed");
        require(spans[1].text == L"12"
            && spans[1].role == dsl::MathTextRole::subscript,
            "legend subscript parsing failed");
        require(spans[2].text == L"*"
            && spans[2].role == dsl::MathTextRole::superscript,
            "legend superscript parsing failed");

        // Snapping to the grid: a 400-pixel plot of [-1, 3] at text scale 1 has lines every 1 across (5 of them) and every 0.5 up.
        {
            const dsl::PlotTransform board{0.0, 0.0, 400.0, 400.0, -1.0, 3.0, -1.0, 3.0};
            const auto across = dsl::plotGridValues(-1, 3, 400, 1, false), up = dsl::plotGridValues(-1, 3, 400, 1, true);
            require(across.size() == 5 && near(across.front(), -1) && near(across[1], 0), "grid across");
            require(up.size() == 9 && near(up[1], -0.5), "grid up");
            const double pi = 3.14159265358979323846;
            const auto angle = dsl::plotGridValues(-pi, pi, 400, 1, false);
            require(angle.front() == -pi && angle.back() == pi && dsl::piEnd(angle.front()) == -1 && dsl::piEnd(angle.back()) == 1
                    && near(angle[1], -2) && dsl::piEnd(3.14) == 0, "an angle's axis has ticks at its ends, -pi and pi");
            const auto crossing = dsl::snapToGrid(board, 1.02, 0.47, 1, 9);   // 2 and 3 pixels away: the crossing (1, 0.5)
            require(crossing.onX && crossing.onY && near(crossing.x, 1) && near(crossing.y, 0.5), "snaps to a crossing");
            const auto line = dsl::snapToGrid(board, 1.02, 0.25, 1, 9);        // 25 pixels from a line up: only x catches
            require(line.onX && !line.onY && near(line.x, 1) && near(line.y, 0.25), "snaps to one line");
            const auto free = dsl::snapToGrid(board, 1.3, 0.25, 1, 9);
            require(!free.onX && !free.onY && near(free.x, 1.3), "out of reach stays");
        }

        // The physical part of state axes: radii stay above zero, angles wrap.
        {
            const double pi = 3.14159265358979323846;
            require(dsl::axisKind("r") == dsl::AxisKind::positive && dsl::axisKind("R_0") == dsl::AxisKind::positive
                && dsl::axisKind("\\theta") == dsl::AxisKind::angle && dsl::axisKind("\\theta_1") == dsl::AxisKind::angle
                && dsl::axisKind("\\frac{d\\theta}{dt}") == dsl::AxisKind::plain && dsl::axisKind("dr/dtau") == dsl::AxisKind::plain
                && dsl::axisKind("x") == dsl::AxisKind::plain, "axis kinds");
            double low = -1, high = 3;
            dsl::keepPhysical(dsl::AxisKind::positive, low, high, 0.2, false);
            require(near(low, 0) && near(high, 4), "a radius view stops at zero");
            low = -1; high = 3;
            dsl::keepPhysical(dsl::AxisKind::positive, low, high, -0.4, false);
            require(near(low, -1), "unless the solution went below it");
            low = -10; high = 10;
            dsl::keepPhysical(dsl::AxisKind::angle, low, high, 0, true);
            require(near(low, -pi) && near(high, pi), "an initial angle's view is one turn at most");
            low = 2; high = 4;
            dsl::keepPhysical(dsl::AxisKind::angle, low, high, 0, true);
            require(near(high, pi) && near(low, pi - 2), "and slides back inside it");
            const auto cuts = dsl::branchCuts(-4, 10);
            require(cuts.size() == 3 && near(cuts[0], -pi) && near(cuts[1], pi) && near(cuts[2], 3 * pi), "branch cuts");
            require(near(dsl::wrapAngle(3 * pi / 2), -pi / 2) && near(dsl::wrapAngle(pi), pi) && near(dsl::wrapAngle(-pi), pi), "wrapped angles");
        }

        std::cout << "dynsyslab_plot_interaction_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_plot_interaction_tests: FAIL: "
                  << error.what() << '\n';
        return 1;
    }
}
