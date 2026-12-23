// The period-doubling cascades of a bifurcation diagram (core/AttractorGraph.hpp).
#include "dynsyslab/core/AttractorGraph.hpp"

#include "dynsyslab/core/Settings.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace dynsyslab::core {

std::vector<DiagramCascade> diagramCascades(const AttractorGraph& graph) {
    constexpr double delta = 4.669201609102990;   // Feigenbaum 1978, J. Stat. Phys. 19, 25-52
    const double least = settings::number("attractor-graph", "cascades.least_ratio"), most = settings::number("attractor-graph", "cascades.most_ratio");
    struct Flip { double at{}, spacing{}; std::uint32_t node{}; };          // `at` along the direction of doubling
    using Key = std::array<std::uint32_t, 2>;                              // component, period before
    std::vector<DiagramCascade> found;
    for (const double side : {1.0, -1.0}) {
        std::map<Key, std::vector<Flip>> flips;
        for (const auto& [a, b] : graph.links) {
            const auto &before = graph.nodes[side > 0 ? a : b], &after = graph.nodes[side > 0 ? b : a];
            if (!before.period || after.period != 2 * before.period) continue;
            flips[{graph.component[a], before.period}].push_back({side * (before.parameter + after.parameter) / 2, std::abs(after.parameter - before.parameter), side > 0 ? b : a});
        }
        for (auto& [_, some] : flips) std::sort(some.begin(), some.end(), [](const Flip& a, const Flip& b) { return a.at < b.at; });
        for (const auto& [key, some] : flips) for (const auto& first : some) {
            std::vector<Flip> chain{first};
            for (std::uint32_t period = 2 * key[1];; period *= 2) {
                const auto next = flips.find({key[0], period});
                if (next == flips.end()) break;
                const auto it = std::upper_bound(next->second.begin(), next->second.end(), chain.back().at, [](double x, const Flip& flip) { return x < flip.at; });
                if (it == next->second.end() || it->at - chain.back().at < 2 * (it->spacing + chain.back().spacing)) break;   // too close for these values
                if (chain.size() > 1 && it->at - chain.back().at > (chain.back().at - chain[chain.size() - 2].at) / least) break;
                chain.push_back(*it);
            }
            if (chain.size() < 3) continue;
            const auto n = chain.size();
            const double gap = chain[n - 1].at - chain[n - 2].at, ratio = (chain[n - 2].at - chain[n - 3].at) / gap;
            if (ratio > most) continue;
            DiagramCascade cascade;
            cascade.accumulation = side * (chain.back().at + gap / (delta - 1));
            cascade.uncertainty = chain.back().spacing + (chain.back().spacing + chain[n - 2].spacing) / (delta - 1) + gap / (delta - 1) * std::abs(ratio / delta - 1);
            cascade.period = key[1];
            cascade.node = chain.back().node;
            for (const auto& flip : chain) cascade.flips.push_back(side * flip.at);
            found.push_back(std::move(cascade));
        }
    }
    // Periods flicker where a multiplier is near -1, and each start along a chain gives it again: the longest is kept.
    std::sort(found.begin(), found.end(), [](const auto& a, const auto& b) {
        return a.flips.size() != b.flips.size() ? a.flips.size() > b.flips.size() : a.uncertainty < b.uncertainty; });
    std::vector<DiagramCascade> kept;
    for (auto& cascade : found)
        if (std::none_of(kept.begin(), kept.end(), [&](const auto& other) {
                return std::abs(other.accumulation - cascade.accumulation) <= std::max({other.uncertainty, cascade.uncertainty, 0.02 * std::abs(cascade.accumulation - cascade.flips.front())}); }))
            kept.push_back(std::move(cascade));
    std::sort(kept.begin(), kept.end(), [](const auto& a, const auto& b) { return a.extent() > b.extent(); });
    // How far the chaos past each accumulation point goes: along its branch, through windows, to a regular stretch longer than half its
    // distance from the accumulation point (a period-3 window, the widest one of a quadratic family, is about a tenth of it).
    std::vector<double> reach;
    for (const auto& cascade : kept) {
        const double side = cascade.accumulation > cascade.flips.front() ? 1 : -1;
        std::vector<std::pair<double, bool>> past;      // distance, irregular
        for (std::size_t i = 0; i < graph.nodes.size(); ++i)
            if (const double d = side * (graph.nodes[i].parameter - cascade.accumulation); d > 0 && graph.component[i] == graph.component[cascade.node])
                past.push_back({d, graph.nodes[i].period == 0});
        std::sort(past.begin(), past.end());
        double end = cascade.uncertainty;
        for (const auto& [d, irregular] : past) {
            if (d - end > std::max(0.5 * d, 2 * cascade.uncertainty)) break;
            if (irregular) end = d;
        }
        reach.push_back(end);
    }
    // Widest first, so a parent has its tier before its children. Of several that hold it the narrowest is the parent; one that is
    // itself in a window holds only what is as near to it as its own extent, since the chaos goes on beyond the window.
    for (std::size_t i = 0; i < kept.size(); ++i) for (std::size_t j = 0; j < i; ++j) {
        const double side = kept[j].accumulation > kept[j].flips.front() ? 1 : -1, d = side * (kept[i].flips.front() - kept[j].accumulation);
        if (graph.component[kept[i].node] != graph.component[kept[j].node] || !(d > 0 && d < reach[j]) || (kept[j].tier > 1 && d > kept[j].extent())) continue;
        kept[i].parent = j;
        kept[i].tier = kept[j].tier + 1;
    }
    return kept;
}

}  // namespace dynsyslab::core
