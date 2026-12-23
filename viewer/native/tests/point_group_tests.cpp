// Group motions of the point board (PointGroup.hpp): translation, rigid rotation, scaling and similarity.
#include "dynsyslab_viewer/PointGroup.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
bool close(double a, double b) { return std::abs(a - b) < 1e-12; }
}

int main() {
    try {
        const dsl::PointSet points{{1, 0}, {-1, 0}, {0, 2}, {0, -2}, {9, 9}};
        const std::vector<std::size_t> members{0, 1, 2, 3};
        const dsl::GroupPlane plane{0, 1, 100, 50};   // a unit of x is twice as long on screen as a unit of y
        const auto centre = dsl::centreOfMass(points, members);
        require(close(centre[0], 0) && close(centre[1], 0), "centre of mass of the members alone");

        const auto shifted = *dsl::moveGroup(points, members, plane, dsl::GroupMotion::translate, {1, 0}, {1.5, 1});
        require(close(shifted[2][0], 0.5) && close(shifted[2][1], 3) && shifted[4] == points[4], "translation");

        // A quarter turn on screen: one unit of x is 100 px, which is two units of y.
        const auto turned = *dsl::moveGroup(points, members, plane, dsl::GroupMotion::rotate, {1, 0}, {0, 6});
        require(close(turned[0][0], 0) && close(turned[0][1], 2) && close(turned[2][0], -1) && close(turned[2][1], 0),
            "a rotation keeps distances on screen, however far the cursor is");
        require(turned[4] == points[4], "a point outside the selection stays");

        const auto both = *dsl::moveGroup(points, members, plane, dsl::GroupMotion::similarity, {1, 0}, {0, 4});
        require(close(both[0][1], 4) && close(both[1][1], -4) && close(both[2][0], -2), "a similarity also scales, every point alike");
        require(!dsl::moveGroup(points, members, plane, dsl::GroupMotion::rotate, {0, 0}, {1, 1}), "no rotation from the centre");

        // The motions the keys choose: each changes what its name says and keeps the centre.
        using dsl::gesture::Action;
        using dsl::gesture::Axis;
        using namespace dsl::gesture;
        require(wheelAxis(kControl, false) == Axis::y && wheelAxis(kAlt, false) == Axis::x && wheelAxis(0, false) == Axis::all,
            "Ctrl + wheel is the vertical axis and Alt + wheel the horizontal one");
        require(objectWheel(kControl | kShift) == Action::height && objectWheel(kAlt | kShift) == Action::width, "and so for an object, with Shift");
        const std::vector<double> middle{1, 2, 3}, corner{2, 4, 5};
        const dsl::GroupPlane flat{0, 1, 100, 50};
        const auto drag = [&](Action action, std::pair<double, double> to, bool both = false) { return dsl::dragMotion(action, both, flat, middle, {2, 4}, to)->apply(corner); };
        const auto sized = drag(Action::size, {3, 6}), wide = drag(Action::width, {3, 9}), tall = drag(Action::height, {9, 3});
        require(close(sized[0], 3) && close(sized[1], 6) && close(sized[2], 7), "a size scales every coordinate");
        require(close(wide[0], 3) && close(wide[1], 4) && close(wide[2], 5), "a width scales x alone");
        require(close(tall[0], 2) && close(tall[1], 3) && close(tall[2], 5), "a height scales y alone");
        const auto quarter = drag(Action::turn, {0, 4});   // (1, 2) from the centre is (100, 100) pixels: turned to (-100, 100)
        require(close(quarter[0], 0) && close(quarter[1], 4) && close(quarter[2], 5), "a turn is rigid on the screen");
        require(!dsl::dragMotion(Action::turn, false, flat, middle, {1, 2}, {2, 2}), "no turn from the centre");
        auto wheel = dsl::wheelMotion(Action::turn, flat, middle, 9);
        for (int k = 0; k < 7; ++k) wheel = dsl::wheelMotion(Action::turn, flat, middle, 9).after(wheel);
        const auto around = wheel.apply(corner);   // eight times 45 degrees
        require(std::hypot(around[0] - 2, around[1] - 4) < 1e-12, "turns of the wheel add up");
        require(close(dsl::wheelMotion(Action::size, flat, middle, 1).apply(corner)[2], 3 + 2 * 1.08), "one notch is 8 %");
        std::cout << "point group tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "point group tests failed: " << error.what() << "\n";
        return 1;
    }
}
