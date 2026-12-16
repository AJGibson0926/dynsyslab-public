// Curves that share no range (CurveSeparation.hpp): two ordinates on one plot, a plot for each region, and back again.
#include "dynsyslab_viewer/CurveSeparation.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) { if (!condition) throw std::runtime_error(message); }

dsl::Trace loop(double x, double y, const char* label, const char* colour) {
    dsl::Trace trace;
    trace.label = label;
    trace.color = colour;
    for (int k = 0; k <= 60; ++k) {
        trace.x.push_back(x + 0.1 * std::cos(0.1 * k));
        trace.y.push_back(y + 0.1 * std::sin(0.1 * k));
    }
    return trace;
}
}  // namespace

int main() {
    try {
        dsl::Figure time{"time", "", "t", "", false};
        time.traces = {loop(0, 1, "r", "#0066cc"), loop(0, 40, "v", "#cc6600")};
        const auto joined = time.traces;
        require(dsl::canSplitOrdinates(time) && dsl::splitOrdinates(time), "two states against time can have an ordinate each");
        require(time.rightAxis.has_value(), "the second state has the ordinate on the right");
        // Read back through the right ordinate, the second curve has its own values.
        const auto& axis = *time.rightAxis;
        for (std::size_t k = 0; k < joined[1].y.size(); ++k)
            require(std::abs((time.traces[1].y[k] - axis.offset) / axis.scale - joined[1].y[k]) < 1e-9, "the right ordinate reads the state's values");
        dsl::joinOrdinates(time);
        require(!time.rightAxis && time.traces[1].label == "v", "joined again, the plot has one ordinate and its labels");
        for (std::size_t k = 0; k < joined[1].y.size(); ++k) require(std::abs(time.traces[1].y[k] - joined[1].y[k]) < 1e-9, "and the same values");
        time.traces.push_back(loop(0, 80, "w", "#00aa00"));
        require(!dsl::canSplitOrdinates(time), "three states cannot have an ordinate each");

        dsl::Figure plane{"curves", "Poles", "Re s", "Im s", false};
        plane.traces = {loop(0, 6, "closed", "#0066cc"), loop(0, -6, "closed", "#0066cc"), loop(-150, 0, "fast", "#cc6600")};
        require(dsl::maySeparateRegions(plane), "curves far apart may lie in regions");
        const auto regions = dsl::separateRegions(plane);
        require(regions.size() == 3, "three curves far apart have a plot each");
        for (const auto& region : regions) {
            require(region.subplots && region.subplots->title == "Poles", "the plots share a card and its title");
            require(region.focusX && region.focusX->second - region.focusX->first < 1.0, "each is zoomed to its curve");
        }
        require(dsl::separateRegions(plane, 2).size() <= 2, "no more plots than asked for");
        dsl::Payload payload;
        payload.figures = {plane, time};
        require(dsl::separateRegions(payload, 0) && payload.figures.size() == 4, "the regions stand where the plot stood");
        require(dsl::joinRegions(payload, 1) && payload.figures.size() == 2 && payload.figures[0].traces.size() == 3 && !payload.figures[0].subplots,
            "any of them brings the whole plot back");
        dsl::Figure near{"curves", "", "x", "y", false};
        near.traces = {loop(0, 0, "a", "#0066cc"), loop(0.1, 0, "b", "#cc6600")};
        require(dsl::separateRegions(near).size() == 1, "curves that overlap stay in one plot");
        std::cout << "Curve separation verified\n";
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
    return 0;
}
