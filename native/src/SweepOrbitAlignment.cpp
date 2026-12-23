// Dyadic addresses aligned along continuation, and attractor identity across sweeps (SweepOrbitLabels.hpp).
#include <dynsyslab/core/SweepOrbitLabels.hpp>
#include <dynsyslab/numerics/ParallelRows.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>

namespace dynsyslab::core {
namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

double wrap(double a) { return a - 2 * kPi * std::round(a / (2 * kPi)); }

bool isAngle(const std::vector<std::size_t>& angles, std::size_t c) {
    return std::find(angles.begin(), angles.end(), c) != angles.end();
}

double distance(const double* a, const double* b, std::size_t dimension, const std::vector<std::size_t>& angles) {
    double s = 0;
    for (std::size_t c = 0; c < dimension; ++c) {
        const double d = isAngle(angles, c) ? wrap(a[c] - b[c]) : a[c] - b[c];
        s += d * d;
    }
    return std::sqrt(s);
}

// Mean of an orbit's band centroids (angles: circular mean).
std::vector<double> centre(const LabelledOrbit& orbit, std::size_t dimension, const std::vector<std::size_t>& angles) {
    std::vector<double> result(dimension, 0.0);
    if (!orbit.centroids || !orbit.bands) return result;
    for (std::size_t c = 0; c < dimension; ++c) {
        const bool angle = isAngle(angles, c);
        double s = 0, co = 0, mean = 0;
        for (std::size_t j = 0; j < orbit.bands; ++j) {
            const double v = orbit.centroids[j * dimension + c];
            if (angle) { s += std::sin(v); co += std::cos(v); }
            else mean += v;
        }
        result[c] = angle ? std::atan2(s, co) : mean / double(orbit.bands);
    }
    return result;
}

// Chains: orbit indices grouped by chain, each in increasing coordinate.
std::map<std::string, std::vector<std::size_t>> chains(const std::vector<LabelledOrbit>& orbits) {
    std::map<std::string, std::vector<std::size_t>> result;
    for (std::size_t i = 0; i < orbits.size(); ++i)
        if (!orbits[i].chain.empty()) result[orbits[i].chain].push_back(i);
    for (auto& [chain, members] : result)
        std::stable_sort(members.begin(), members.end(),
                         [&](std::size_t a, std::size_t b) { return orbits[a].coordinate < orbits[b].coordinate; });
    return result;
}

struct Components {
    std::vector<std::size_t> parent;
    explicit Components(std::size_t n) : parent(n) { std::iota(parent.begin(), parent.end(), std::size_t{0}); }
    std::size_t find(std::size_t i) { while (parent[i] != i) i = parent[i] = parent[parent[i]]; return i; }
    void join(std::size_t a, std::size_t b) { a = find(a); b = find(b); if (a != b) parent[std::max(a, b)] = std::min(a, b); }
};

// The largest upper end below each node of a binary tree over intervals [low, high], numbered by increasing low: visits, in that
// order, the ones numbered below `end` that reach up to `from`, without looking at the others.
class Reach {
public:
    explicit Reach(const std::vector<double>& high) {
        while (leaves_ < high.size()) leaves_ *= 2;
        top_.assign(2 * leaves_, -std::numeric_limits<double>::infinity());
        std::copy(high.begin(), high.end(), top_.begin() + std::ptrdiff_t(leaves_));
        for (std::size_t i = leaves_; i-- > 1;) top_[i] = std::max(top_[2 * i], top_[2 * i + 1]);
    }
    void remove(std::size_t k) {
        for (top_[k += leaves_] = -std::numeric_limits<double>::infinity(); k /= 2;) top_[k] = std::max(top_[2 * k], top_[2 * k + 1]);
    }
    template <class Visit> void visit(std::size_t end, double from, const Visit& v) const { visit(1, 0, leaves_, end, from, v); }

private:
    template <class Visit> void visit(std::size_t node, std::size_t begin, std::size_t size, std::size_t end, double from, const Visit& v) const {
        if (begin >= end || !(top_[node] >= from)) return;
        if (size == 1) { v(begin); return; }
        visit(2 * node, begin, size / 2, end, from, v);
        visit(2 * node + 1, begin + size / 2, size / 2, end, from, v);
    }
    std::size_t leaves_{1};
    std::vector<double> top_;
};

}  // namespace

std::vector<std::size_t> alignAddresses(const std::vector<LabelledOrbit>& orbits, std::size_t dimension,
                                        const std::vector<std::size_t>& angles) {
    std::vector<std::size_t> shift(orbits.size(), 0);
    for (const auto& [chain, members] : chains(orbits))
        for (std::size_t m = 1; m < members.size(); ++m) {
            const auto& a = orbits[members[m - 1]];
            const auto& b = orbits[members[m]];
            if (!a.centroids || !b.centroids || a.bands < 1 || b.bands < 2) continue;
            const std::size_t ka = a.bands, kb = b.bands, ra = shift[members[m - 1]];
            if (ka % kb && kb % ka) continue;   // a window's odd factor: no continuation of the address
            const std::size_t length = std::max(ka, kb);
            double best = std::numeric_limits<double>::infinity();
            for (std::size_t r = 0; r < kb; ++r) {
                double cost = 0;
                for (std::size_t address = 0; address < length; ++address)
                    cost += distance(b.centroids + ((address + kb - r % kb) % kb) * dimension,
                                     a.centroids + ((address % ka + ka - ra % ka) % ka) * dimension, dimension, angles);
                if (cost < best - 1e-12) { best = cost; shift[members[m]] = r; }
            }
        }
    return shift;
}

AttractorIdentity attractorIdentity(const std::vector<LabelledOrbit>& orbits, std::size_t dimension,
                                    const std::vector<std::size_t>& angles, double coordinateTolerance) {
    const std::size_t count = orbits.size();
    std::vector<std::vector<double>> centres(count);
    numerics::parallelRows(count / 1024 + 1, [&](std::size_t block) {
        for (std::size_t i = 1024 * block; i < std::min(count, 1024 * (block + 1)); ++i) centres[i] = centre(orbits[i], dimension, angles);
    });
    const auto alike = [&](std::size_t a, std::size_t b, double fraction) {
        const auto& x = orbits[a]; const auto& y = orbits[b];
        if (x.kind.family != y.kind.family || x.kind.parity != y.kind.parity) return false;
        const double scale = std::max(x.diameter, y.diameter);
        return distance(centres[a].data(), centres[b].data(), dimension, angles) <= fraction * scale + 1e-6;
    };
    Components components(count);
    // One parameter value: the same attractor reached from several starts or sweeps. Orbits of two
    // periodic attractors must also share their period (band count).
    std::vector<std::size_t> order(count);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return orbits[a].coordinate < orbits[b].coordinate; });
    for (std::size_t i = 0; i < count; ++i)
        for (std::size_t j = i + 1; j < count && orbits[order[j]].coordinate - orbits[order[i]].coordinate <= coordinateTolerance; ++j)
            if (orbits[order[i]].bands == orbits[order[j]].bands && components.find(order[i]) != components.find(order[j])
                && alike(order[i], order[j], 0.05)) components.join(order[i], order[j]);
    // Continuation: neighbours along a chain stay one attractor unless the family, parity or position jumps.
    for (const auto& [chain, members] : chains(orbits))
        for (std::size_t m = 1; m < members.size(); ++m)
            if (alike(members[m - 1], members[m], 0.25)) components.join(members[m - 1], members[m]);
    AttractorIdentity result;
    result.component.assign(count, 0);
    std::map<std::size_t, std::size_t> number;
    std::vector<double> low, high;
    std::vector<int> family, parity;
    for (const auto i : order) {
        const auto root = components.find(i);
        auto found = number.find(root);
        if (found == number.end()) {
            found = number.emplace(root, number.size()).first;
            result.size.push_back(0);
            low.push_back(orbits[i].coordinate); high.push_back(orbits[i].coordinate);
            family.push_back(orbits[i].kind.family); parity.push_back(orbits[i].kind.parity);
        }
        const auto id = found->second;
        result.component[i] = id;
        ++result.size[id];
        high[id] = std::max(high[id], orbits[i].coordinate);
    }
    // Twins: the opposite-parity component of the same family whose parameter range overlaps most.
    const std::size_t n = result.size.size();
    result.twin.assign(n, -1);
    // The components of one family and parity, still without a twin; numbered by increasing `low`, as the components are.
    struct Side { std::vector<std::size_t> members; std::unique_ptr<Reach> reach; };
    std::map<std::pair<int, int>, Side> sides;
    std::vector<std::size_t> place(n, 0);
    for (std::size_t a = 0; a < n; ++a) {
        auto& members = sides[{family[a], parity[a]}].members;
        place[a] = members.size();
        members.push_back(a);
    }
    for (auto& [kind, side] : sides) {
        std::vector<double> ends;
        for (const auto a : side.members) ends.push_back(high[a]);
        side.reach = std::make_unique<Reach>(ends);
    }
    for (std::size_t a = 0; a < n; ++a) {
        if (!parity[a] || result.twin[a] >= 0) continue;
        const auto side = sides.find({family[a], -parity[a]});
        if (side == sides.end()) continue;
        const auto& members = side->second.members;
        const auto end = std::partition_point(members.begin(), members.end(), [&](std::size_t b) { return low[b] <= high[a]; }) - members.begin();
        double best = 0;
        long chosen = -1;
        side->second.reach->visit(static_cast<std::size_t>(end), low[a], [&](std::size_t k) {
            const double overlap = std::min(high[a], high[members[k]]) - std::max(low[a], low[members[k]]);
            if (chosen < 0 || overlap > best) { best = overlap; chosen = static_cast<long>(members[k]); }
        });
        if (chosen < 0) continue;
        const auto b = static_cast<std::size_t>(chosen);
        result.twin[a] = chosen; result.twin[b] = static_cast<long>(a);
        side->second.reach->remove(place[b]);
        sides[{family[a], parity[a]}].reach->remove(place[a]);
    }
    return result;
}

std::vector<std::size_t> factorRadices(std::size_t p) {
    std::vector<std::size_t> result;
    if (p <= 1) return result;
    std::size_t odd = p, twos = 0;
    while (odd % 2 == 0) { odd /= 2; ++twos; }
    if (odd > 1) result.push_back(odd);
    result.insert(result.end(), twos, 2);
    return result;
}

std::vector<std::size_t> continueRadices(const std::vector<std::size_t>& previous, std::size_t p) {
    if (p <= 1) return {};
    std::size_t q = 1;
    for (std::size_t k = 0; k < previous.size(); ++k) {
        q *= previous[k];
        if (q == p) return {previous.begin(), previous.begin() + static_cast<std::ptrdiff_t>(k + 1)};   // same or a prefix
    }
    if (p % q) return factorRadices(p);
    auto result = previous;
    const auto more = factorRadices(p / q);
    result.insert(result.end(), more.begin(), more.end());
    return result;
}

std::vector<std::vector<std::size_t>> addressRadices(const std::vector<LabelledOrbit>& orbits) {
    std::vector<std::vector<std::size_t>> result(orbits.size());
    struct Last { std::vector<std::size_t> radices; int family{}; };
    std::map<std::string, Last> last;
    for (std::size_t i = 0; i < orbits.size(); ++i) {
        const auto& orbit = orbits[i];
        if (orbit.radices) result[i] = *orbit.radices;
        else if (orbit.bands == 0) continue;
        else if (const auto found = last.find(orbit.chain); !orbit.chain.empty() && found != last.end()
                 && found->second.family == orbit.kind.family)
            result[i] = continueRadices(found->second.radices, orbit.bands);
        else result[i] = factorRadices(orbit.bands);
        if (!orbit.chain.empty()) last[orbit.chain] = {result[i], orbit.kind.family};
    }
    return result;
}

std::vector<std::size_t> addressDigits(std::size_t address, const std::vector<std::size_t>& radices) {
    std::vector<std::size_t> digits;
    for (const auto radix : radices) { digits.push_back(radix ? address % radix : 0); address = radix ? address / radix : 0; }
    return digits;
}

}  // namespace dynsyslab::core
