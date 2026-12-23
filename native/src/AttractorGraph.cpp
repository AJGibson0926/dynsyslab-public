#include "dynsyslab/core/AttractorGraph.hpp"

#include "dynsyslab/core/Settings.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>
#include <thread>

namespace dynsyslab::core {
namespace {

double setting(const char* path) { return settings::number("attractor-graph", path); }

struct Points {   // consecutive pairs of ordinates, spread over the samples when only some are kept
    std::vector<std::array<float, 2>> at;
    std::uint32_t period{};
};

class Sets {
public:
    std::vector<std::uint32_t> parent;
    explicit Sets(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), 0u); }
    std::uint32_t root(std::uint32_t a) {
        while (parent[a] != a) a = parent[a] = parent[parent[a]];
        return a;
    }
    void join(std::uint32_t a, std::uint32_t b) {   // the least element stays the root
        a = root(a); b = root(b);
        if (a != b) parent[std::max(a, b)] = std::min(a, b);
    }
};

template <class Work>
void parallel(std::size_t count, std::size_t threads, const std::function<bool()>& cancelled, Work work) {
    constexpr std::size_t block = 32;
    std::atomic<std::size_t> next{0};
    const auto run = [&] {
        for (std::size_t first; (first = next.fetch_add(block)) < count && !(cancelled && cancelled());)
            for (std::size_t i = first; i < std::min(count, first + block); ++i) work(i);
    };
    std::vector<std::thread> pool;
    for (std::size_t i = 1; i < std::max<std::size_t>(1, threads); ++i) pool.emplace_back(run);
    run();
    for (auto& t : pool) t.join();
}

}  // namespace

AttractorGraphOptions AttractorGraphOptions::defaults() {
    AttractorGraphOptions o;
    o.samples = std::size_t(setting("graph.samples"));
    o.points = std::size_t(setting("graph.points"));
    o.nearPeriodic = setting("graph.near_periodic");
    o.nearChaotic = setting("graph.near_chaotic");
    o.samePeriodic = setting("graph.same_periodic");
    o.gap = setting("graph.gap");
    o.longestPeriod = std::size_t(setting("graph.longest_period"));
    return o;
}

PieceView PieceView::defaults() {
    PieceView v;
    v.leastExtent = setting("pieces.least_extent");
    v.strandGap = setting("pieces.strand_gap");
    v.strandWidth = setting("pieces.strand_width");
    return v;
}

AttractorGraph attractorGraph(const std::vector<double>& parameters,
                              const std::function<void(std::size_t, std::size_t, std::vector<double>&)>& read,
                              const AttractorGraphOptions& options, const std::function<bool()>& cancelled, std::size_t threads) {
    AttractorGraph graph;
    graph.runNode.assign(parameters.size(), AttractorGraph::kNone);
    if (parameters.empty()) return graph;
    const float wrap = float(options.wrap), half = wrap / 2;
    const double range = options.wrap > 0 ? options.wrap : options.range;
    const auto apart = [=](float a, float b) {
        float d = std::abs(a - b);
        if (wrap > 0) { d = std::fmod(d, wrap); if (d > half) d = wrap - d; }
        return d;
    };
    // How near 9 in 10 of `few`, an attractor's kept points, are to `all` of another; the rest may be a transient's.
    const auto toward = [&](const Points& few, const Points& all, float enough) {
        const std::size_t count = std::min(few.at.size(), options.points), stride = std::max<std::size_t>(1, few.at.size() / std::max<std::size_t>(1, count));
        const std::size_t tested = (few.at.size() + stride - 1) / stride;
        std::size_t missed = 0;
        std::vector<float> distances;
        distances.reserve(tested);
        for (std::size_t i = 0; i < few.at.size(); i += stride) {
            float best = std::numeric_limits<float>::max();
            for (const auto& q : all.at) {
                const float a = apart(few.at[i][0], q[0]);
                if (a < best) best = std::min(best, std::max(a, apart(few.at[i][1], q[1])));
            }
            distances.push_back(best);
            if (best > enough && ++missed > tested / 10) return std::numeric_limits<float>::max();
        }
        const auto at = distances.begin() + std::ptrdiff_t(distances.size() - 1 - tested / 10);
        std::nth_element(distances.begin(), at, distances.end());
        return *at;
    };

    std::vector<std::size_t> layer{0};   // the first run of each parameter value
    for (std::size_t i = 1; i < parameters.size(); ++i) if (parameters[i] != parameters[i - 1]) layer.push_back(i);
    const std::size_t layers = layer.size();
    layer.push_back(parameters.size());

    // The attractors of each value.
    std::vector<std::vector<Points>> found(layers);
    parallel(layers, threads, cancelled, [&](std::size_t l) {
        std::vector<double> values;
        for (std::size_t run = layer[l]; run < layer[l + 1]; ++run) {
            values.clear();
            read(run, options.samples + 1, values);
            if (values.size() < 2 || !std::all_of(values.begin(), values.end(), [](double v) { return std::isfinite(v); })) continue;
            Points p;
            const double same = options.samePeriodic * range;
            for (std::size_t period = 1; period <= options.longestPeriod && 2 * period <= values.size() && !p.period; ++period) {
                bool repeats = true;
                for (std::size_t i = values.size() - period; i-- > 0 && repeats;) repeats = apart(float(values[i]), float(values[i + period])) <= same / 4;
                if (repeats) p.period = std::uint32_t(period);
            }
            const std::size_t keep = p.period ? std::min<std::size_t>(p.period, values.size() - 1) : values.size() - 1;
            for (std::size_t i = values.size() - keep; i < values.size(); ++i) p.at.push_back({float(values[i - 1]), float(values[i])});
            std::size_t node = 0;
            for (; node < found[l].size(); ++node) {
                const auto& other = found[l][node];
                const float enough = float((p.period && other.period ? options.samePeriodic : options.nearChaotic) * range);
                if (toward(p, other, enough) <= enough && toward(other, p, enough) <= enough) break;
            }
            if (node == found[l].size()) found[l].push_back(std::move(p));
            graph.runNode[run] = std::uint32_t(node);   // within its layer until the layers are counted
        }
    });
    if (cancelled && cancelled()) return {};
    std::vector<std::uint32_t> base(layers + 1);
    for (std::size_t l = 0; l < layers; ++l) {
        base[l + 1] = base[l] + std::uint32_t(found[l].size());
        for (std::size_t run = layer[l]; run < layer[l + 1]; ++run) if (graph.runNode[run] != AttractorGraph::kNone) graph.runNode[run] += base[l];
        for (const auto& p : found[l]) {
            AttractorGraph::Node node{parameters[layer[l]], p.period, {}};
            const std::size_t stride = p.period ? 1 : std::max<std::size_t>(1, p.at.size() / options.points);
            for (std::size_t i = 0; i < p.at.size(); i += stride) node.points.push_back(p.at[i][1]);
            graph.nodes.push_back(std::move(node));
        }
    }

    // Each attractor's match in the nearest value to either side that has one.
    const double reach = options.gap * (parameters.back() - parameters.front());
    std::vector<std::vector<std::array<std::uint32_t, 2>>> links(layers);
    parallel(layers, threads, cancelled, [&](std::size_t l) {
        for (std::size_t i = 0; i < found[l].size(); ++i)
            for (const int side : {1, -1})
                for (std::ptrdiff_t m = std::ptrdiff_t(l) + side; m >= 0 && m < std::ptrdiff_t(layers); m += side) {
                    // The next value counts whatever its distance; beyond it, the gap a branch may have.
                    if (m != std::ptrdiff_t(l) + side && std::abs(parameters[layer[std::size_t(m)]] - parameters[layer[l]]) > reach) break;
                    float best = std::numeric_limits<float>::max();
                    std::size_t match = 0;
                    for (std::size_t j = 0; j < found[std::size_t(m)].size(); ++j) {
                        const auto &a = found[l][i], &b = found[std::size_t(m)][j];
                        const float enough = float((a.period && b.period ? options.nearPeriodic : options.nearChaotic) * range);
                        float d = toward(a, b, std::min(enough, best));
                        d = std::min(d, toward(b, a, std::min({enough, best, d})));
                        if (d <= enough && d < best) { best = d; match = j; }
                    }
                    if (best == std::numeric_limits<float>::max()) continue;
                    links[l].push_back({base[l] + std::uint32_t(i), base[std::size_t(m)] + std::uint32_t(match)});
                    break;
                }
    });
    if (cancelled && cancelled()) return {};
    Sets sets(graph.nodes.size());
    for (auto& some : links) for (auto& link : some) {
        if (link[0] > link[1]) std::swap(link[0], link[1]);
        sets.join(link[0], link[1]);
        graph.links.push_back(link);
    }
    std::sort(graph.links.begin(), graph.links.end());
    graph.links.erase(std::unique(graph.links.begin(), graph.links.end()), graph.links.end());
    for (std::uint32_t i = 0; i < graph.nodes.size(); ++i) graph.component.push_back(sets.root(i));
    return graph;
}

std::vector<std::uint32_t> visiblePieces(const AttractorGraph& graph, const PieceView& view, double wrap) {
    const auto count = std::uint32_t(graph.nodes.size());
    // What is seen at a node: the number of lines, or 0 for a region.
    std::vector<std::uint32_t> seen(count);
    std::vector<double> at(count);
    std::vector<float> sorted;
    for (std::uint32_t i = 0; i < count; ++i) {
        const auto& node = graph.nodes[i];
        at[i] = view.pixel(node.parameter);
        sorted = node.points;
        std::sort(sorted.begin(), sorted.end());
        std::uint32_t strands = 1;
        double first = sorted.front(), width = 0;
        bool closeAcross = wrap > 0 && (sorted.front() + wrap - sorted.back()) * view.pixelsPerOrdinate <= view.strandGap && sorted.size() > 1;
        for (std::size_t k = 1; k < sorted.size(); ++k)
            if ((sorted[k] - sorted[k - 1]) * view.pixelsPerOrdinate > view.strandGap) {
                width = std::max(width, sorted[k - 1] - first);
                first = sorted[k];
                ++strands;
            }
        width = std::max(width, sorted.back() - first);
        if (closeAcross && strands > 1) --strands;
        // Of an irregular attractor only a few points are kept: narrow bands hold several each, a wide one is not many lines.
        const bool lines = node.period || sorted.size() >= 3 * std::size_t(strands);
        seen[i] = lines && width * view.pixelsPerOrdinate <= view.strandWidth ? strands : 0;
    }
    std::vector<std::vector<std::uint32_t>> forward(count), backward(count);
    for (const auto& [a, b] : graph.links) { forward[a].push_back(b); backward[b].push_back(a); }
    Sets sets(count);
    for (const auto& [a, b] : graph.links)
        if (seen[a] == seen[b] && (seen[a] == 0 || (forward[a].size() == 1 && backward[b].size() == 1))) sets.join(a, b);
    // Then, until nothing changes: a piece too short to be seen joins what is beside it (the regions, which it may connect; else the
    // longest), and lines of the same look go on past it. Where a line divides into parts that can be seen, each is its own piece.
    std::vector<double> low(count), high(count);
    for (bool changed = true; changed;) {
        changed = false;
        std::fill(low.begin(), low.end(), std::numeric_limits<double>::max());
        std::fill(high.begin(), high.end(), std::numeric_limits<double>::lowest());
        std::vector<std::uint32_t> total(count), region(count);
        for (std::uint32_t i = 0; i < count; ++i) {
            const auto r = sets.root(i);
            low[r] = std::min(low[r], at[i]);
            high[r] = std::max(high[r], at[i]);
            ++total[r];
            region[r] += seen[i] == 0;
        }
        const auto extent = [&](std::uint32_t root) { return high[root] - low[root]; };
        const auto isRegion = [&](std::uint32_t root) { return 2 * region[root] >= total[root]; };
        std::vector<std::uint32_t> beside(count, AttractorGraph::kNone);
        std::vector<std::array<std::uint32_t, 2>> joins;
        for (const auto& [a, b] : graph.links) {
            const auto r = sets.root(a), s = sets.root(b);
            if (r == s) continue;
            if (isRegion(r) && isRegion(s)) { joins.push_back({r, s}); continue; }   // two regions that meet, perhaps in what is left of a window
            for (const auto& [small, other] : {std::array{r, s}, std::array{s, r}}) {
                if (extent(small) >= view.leastExtent) continue;
                if (isRegion(other)) joins.push_back({small, other});
                else if (beside[small] == AttractorGraph::kNone || extent(other) > extent(beside[small])) beside[small] = other;
            }
            const auto alone = [&](const std::vector<std::uint32_t>& ways, std::uint32_t taken) {
                return std::none_of(ways.begin(), ways.end(), [&](std::uint32_t n) { return n != taken && sets.root(n) != sets.root(taken) && extent(sets.root(n)) >= view.leastExtent; });
            };
            if (seen[a] == seen[b] && alone(forward[a], b) && alone(backward[b], a)) joins.push_back({r, s});
        }
        for (const auto& [small, other] : joins) if (sets.root(small) != sets.root(other)) { sets.join(small, other); changed = true; }
        if (changed) continue;
        for (std::uint32_t r = 0; r < count; ++r)
            if (beside[r] != AttractorGraph::kNone && sets.root(r) != sets.root(beside[r])) { sets.join(r, beside[r]); changed = true; }
    }
    std::vector<std::uint32_t> piece(count);
    for (std::uint32_t i = 0; i < count; ++i) piece[i] = sets.root(i);
    return piece;
}

}  // namespace dynsyslab::core
