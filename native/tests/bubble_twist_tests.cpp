// The twist certificate (core/BubbleTwist.hpp) against the published run of the Python prototype of 2026-12-15, and what it must refuse.
#include <dynsyslab/core/BubbleTwist.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace dynsyslab;
namespace {
void require(bool ok, const char* what) { if (!ok) throw std::runtime_error(what); }
void near(double a, double b, double relative, const char* what) {
    if (!(std::abs(a - b) <= relative * std::abs(b))) throw std::runtime_error(std::string(what) + ": " + std::to_string(a) + " against " + std::to_string(b));
}
template <class F> bool refuses(F f) { try { f(); } catch (const std::invalid_argument&) { return true; } return false; }
}

int main() {
    try {
        const auto third = core::rationalInterval("4/3");
        require(third.lo < third.hi && third.lo <= 4.0 / 3 && 4.0 / 3 <= third.hi && third.width() < 1e-15, "4/3 is enclosed");
        require(core::rationalInterval("2").width() < 1e-300, "an integer is a point");
        require(core::rationalInterval("0.145").lo < 0.145 && core::rationalInterval("0.145").hi > 0.145, "a decimal is enclosed");
        require(refuses([] { (void)core::rationalInterval("4/x"); }), "a malformed fraction is refused");

        const auto water = core::certifyBubbleTwist(third, core::rationalInterval("1450/9767"));
        std::cout << "air in water: " << (water.proved ? "proved" : water.failure) << ", centre " << water.centreMargin << ", middle " << water.middleMargin
                  << " in " << water.middleBoxes << " boxes, tail " << water.tailLeft << " > " << water.tailRight << "\n";
        require(water.proved, "air in water");
        near(water.centreMargin, 4.671826760623893, 1e-8, "centre margin");
        near(water.centreEnergy, 0.0008572125820272496, 1e-9, "energy of the centre");
        near(water.middleFrom, 1.0197077490149389, 1e-12, "where the boxes begin");
        near(water.tailPartner, 2.7440788161093717e-05, 1e-9, "tail partner");
        near(water.tailLeft, 0.6661438891539819, 1e-9, "tail left");
        near(water.tailRight, 4.0612941203912e-15, 1e-9, "tail right");

        core::BubbleTwistSettings near5; near5.reach = 5;   // the power comparison cannot hold this close: not proved, with a reason
        const auto open = core::certifyBubbleTwist(third, core::rationalInterval("0"), near5);
        std::cout << "tail from radius 5: " << (open.proved ? "proved" : open.failure) << "\n";
        require(open.proved || !open.failure.empty(), "a failure names its place");
        require(refuses([] { (void)core::certifyBubbleTwist(1.0, 0.1); }), "kappa = 1 is refused");
        require(refuses([] { (void)core::certifyBubbleTwist(1.4, -0.1); }), "negative tension is refused");
        std::cout << "bubble twist tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << "FAILED: " << error.what() << "\n"; return 1; }
}
