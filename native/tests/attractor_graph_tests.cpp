// Components and pieces of a bifurcation diagram (core/AttractorGraph.hpp): the logistic map (May 1976, Nature 261, 459-467) with a
// second attractor beside it that ends on the way, and values at which no run landed on it.
#include <dynsyslab/core/AttractorGraph.hpp>
#include <dynsyslab/core/LogDistanceAxis.hpp>

#include <algorithm>

#include <chrono>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

using namespace dynsyslab::core;

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
}

int main() try {
    constexpr double first = 2.8, last = 4.0;
    std::vector<double> parameters;
    std::vector<int> start;
    for (int i = 0; i <= 6000; ++i) {
        const double r = first + (last - first) * i / 6000;
        for (int s = 0; s < 3; ++s) {
            if (s == 2 && (r > 3.5 || (r > 3.2 && r < 3.21))) continue;   // the other attractor: over 0.6 of the range, with a gap
            parameters.push_back(r);
            start.push_back(s);
        }
    }
    auto options = AttractorGraphOptions::defaults();
    options.range = 2;
    const auto read = [&](std::size_t run, std::size_t count, std::vector<double>& out) {
        const double r = parameters[run];
        if (start[run] == 2) { out.assign(count, 1.5 + 0.1 * (r - 3)); return; }
        double x = start[run] ? 0.31 : 0.52;
        for (int i = 0; i < 4000; ++i) x = r * x * (1 - x);
        for (std::size_t i = 0; i < count; ++i) out.push_back(x = r * x * (1 - x));
    };
    const auto begin = std::chrono::steady_clock::now();
    const auto graph = attractorGraph(parameters, read, options, {}, 4);
    std::cout << graph.nodes.size() << " attractors, " << std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count() << " s\n";
    std::map<std::uint32_t, std::size_t> sizes;
    for (const auto c : graph.component) ++sizes[c];
    std::cout << sizes.size() << " components\n";
    require(sizes.size() == 2, "the map's cascade is one component, through its windows, and the other attractor is one across its gap");
    require(graph.runNode[0] == graph.runNode[1] && graph.runNode[0] != graph.runNode[2], "two starts on one attractor are one node");

    const auto cascades = diagramCascades(graph);
    for (const auto& c : cascades) std::cout << "  cascade from period " << c.period << " to " << c.accumulation << " +- " << c.uncertainty << "\n";
    require(!cascades.empty() && cascades[0].period == 1 && std::abs(cascades[0].accumulation - 3.5699456718709) < cascades[0].uncertainty
            && cascades[0].uncertainty < 2e-3, "the main cascade is the widest and ends at Feigenbaum's value");
    const auto flipped = [&](std::size_t run, std::size_t count, std::vector<double>& out) { read(parameters.size() - 1 - run, count, out); };
    std::vector<double> falling;
    for (std::size_t i = parameters.size(); i-- > 0;) falling.push_back(-parameters[i]);
    const auto mirrored = diagramCascades(attractorGraph(falling, flipped, options, {}, 4));
    require(!mirrored.empty() && std::abs(mirrored[0].accumulation + cascades[0].accumulation) < cascades[0].uncertainty, "also when doublings go down the axis");

    require(cascades[0].tier == 1, "and below no other");
    for (const auto& c : cascades) if (c.period == 3 && std::abs(c.accumulation - 3.8495) < 1e-3)
        require(c.tier == 2 && c.parent == 0, "the period-3 window's cascade lies in its chaos");
    require(std::any_of(cascades.begin(), cascades.end(), [](const auto& c) { return c.period == 3 && c.tier == 2; }), "the period-3 window's is found");

    // The axis about several of them: rising, without a break, and undone by its inverse.
    LogDistanceAxis axis, single;
    single.add(3.5);
    require(std::abs(single.shown(3.51) - 5) < 1e-12 && single.shown(3.5) == 0 && single.shown(3.49) < 0, "one centre");
    for (const double c : {3.8495, 3.5699457, 3.0}) axis.add(c, c == 3.0 ? 4 : 7);
    double before = axis.shown(2.7999);
    for (int i = 0; i <= 12000; ++i) {
        const double r = 2.8 + 1e-4 * i, u = axis.shown(r);
        require(u >= before && std::abs(axis.parameter(u) - r) < 2e-4, "the axis rises and has an inverse");
        before = u;
    }
    require(axis.size() == 3 && std::abs(axis.shown(3.28497285 + 1e-9) - axis.shown(3.28497285 - 1e-9)) < 1e-6, "nothing jumps between two centres");

    const auto pieceAt = [&](const std::vector<std::uint32_t>& pieces, double r) {
        std::size_t run = 0;
        while (parameters[run] < r) ++run;
        return pieces[graph.runNode[run]];
    };
    const auto look = [&](double left, double right, double width, double bottom, double top, double height) {
        auto view = PieceView::defaults();
        view.pixel = [=](double r) { return (r - left) / (right - left) * width; };
        view.pixelsPerOrdinate = height / (top - bottom);
        const auto t = std::chrono::steady_clock::now();
        auto pieces = visiblePieces(graph, view, 0);
        std::cout << std::set<std::uint32_t>(pieces.begin(), pieces.end()).size() << " pieces, "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count() << " s\n";
        return pieces;
    };
    const auto whole = look(first, last, 300, 0, 1, 300);
    std::map<std::uint32_t, std::array<double, 2>> spans;
    for (std::size_t i = 0; i < whole.size(); ++i) {
        auto& span = spans.try_emplace(whole[i], std::array{graph.nodes[i].parameter, graph.nodes[i].parameter}).first->second;
        span[1] = std::max(span[1], graph.nodes[i].parameter);
    }
    for (const auto& [piece, span] : spans) std::cout << "  " << span[0] << " to " << span[1] << "\n";
    require(pieceAt(whole, 2.9) != pieceAt(whole, 3.2), "the branches on either side of a flip are pieces");
    require(pieceAt(whole, 3.2) != pieceAt(whole, 3.7), "and so is the chaotic region");
    require(pieceAt(whole, 3.65) == pieceAt(whole, 3.95), "in which small windows do not count");
    require(pieceAt(whole, 3.8355) == pieceAt(whole, 3.7), "a click on the narrow period-3 window takes the region");
    require(pieceAt(whole, 3.5675) == pieceAt(whole, 3.7), "and one on a period-8 line that cannot be told apart");
    const auto closer = look(3.8, 3.9, 1000, 0, 1, 600);
    require(pieceAt(closer, 3.835) != pieceAt(closer, 3.81) && pieceAt(closer, 3.835) != pieceAt(closer, 3.88), "zoomed in, the window is a piece of its own");
    const auto flips = look(3.54, 3.57, 1200, 0.3, 0.95, 1500);
    require(pieceAt(flips, 3.543) != pieceAt(flips, 3.555) && pieceAt(flips, 3.555) != pieceAt(flips, 3.7), "and so are the lines between two later flips");
    std::cout << "attractor graph tests passed\n";
    return 0;
} catch (const std::exception& error) { std::cerr << error.what() << "\n"; return 1; }
