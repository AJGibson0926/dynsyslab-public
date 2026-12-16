// Topological and metric entropy of one-dimensional maps (core/IntervalErgodicTheory.hpp): lap counting, the kneading
// series of a unimodal map, and block entropies of the lap itinerary.
#include <dynsyslab/core/IntervalErgodicTheory.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <unordered_map>

namespace dynsyslab::core {
namespace {
// One-sided value of f at a point of the domain, approached from above (inside an interval starting there) or below.
double valueFrom(const IntervalMap& map, const std::vector<double>& cuts, double x, bool fromAbove) {
    const double scale = 1e-12 * (map.upper() - map.lower());
    for (const double c : cuts) if (std::abs(x - c) <= scale) return fromAbove ? map.limitAbove(c) : map.limitBelow(c);
    if (map.circle()) {
        if (!fromAbove && std::abs(x - map.upper()) <= scale) {   // f(1-) of a degree-d circle map
            const double y = map.lift(map.upper()), below = std::floor(map.lift(map.upper() - 1e-9));
            return y - below;
        }
        return map.apply(std::min(x, map.upper() - 1e-300));
    }
    return map.apply(x);
}
}  // namespace

LapCounts lapCounts(const IntervalMap& map, std::size_t maxIterate, std::size_t maxPieces) {
    LapCounts result;
    if (!map.finitelyManyLaps()) { result.entropy = std::numeric_limits<double>::infinity(); return result; }
    const auto cuts = map.cuts();
    // Laps of f^n are counted by the images of the laps of f^(n-1): an image interval (u, v) of the domain carrying m laps
    // gives one lap of f^n per piece of (u, v) between the cuts of f, and that piece's image carries the m laps on.
    // Equal images are merged, so the work grows with the number of distinct images, not with the laps.
    std::map<std::pair<double, double>, double> images{{{map.lower(), map.upper()}, 1.0}};
    const auto key = [](double a, double b) { return std::pair{std::round(a * 1e12) / 1e12, std::round(b * 1e12) / 1e12}; };
    for (std::size_t n = 1; n <= maxIterate; ++n) {
        std::map<std::pair<double, double>, double> next;
        double laps = 0;
        for (const auto& [interval, count] : images) {
            std::vector<double> ends{interval.first};
            const double margin = 1e-11 * (map.upper() - map.lower());   // a cut at an image end (to rounding) does not split it
            for (const double c : cuts) if (c > interval.first + margin && c < interval.second - margin) ends.push_back(c);
            ends.push_back(interval.second);
            for (std::size_t i = 0; i + 1 < ends.size(); ++i) {
                const double a = valueFrom(map, cuts, ends[i], true), b = valueFrom(map, cuts, ends[i + 1], false);
                laps += count;
                if (std::abs(a - b) > 0) next[key(std::min(a, b), std::max(a, b))] += count;
            }
        }
        result.laps.push_back(laps);
        result.estimates.push_back(std::log(laps) / double(n));
        result.ratios.push_back(n == 1 ? std::log(laps) : std::log(laps / result.laps[n - 2]));
        images.swap(next);
        if (images.size() > maxPieces) { result.truncated = true; break; }
    }
    result.entropy = result.ratios.empty() ? 0.0 : std::max(0.0, result.ratios.back());
    return result;
}

Kneading kneading(const IntervalMap& map, std::size_t terms) {
    const auto turning = map.turningPoint();
    if (!turning) throw std::invalid_argument(map.identifier() + " has no single turning point: use lap counting");
    const double c = *turning;
    Kneading result;
    auto p = map.point(c);
    std::uint64_t jitter = 3;
    int theta = 1;
    std::vector<double> series{1.0};
    const double eps = 1e-15 * (map.upper() - map.lower());
    for (std::size_t k = 1; k <= terms; ++k) {
        p = map.step(p, jitter);
        const double x = p.x;
        if (std::abs(x - c) <= eps) { result.itinerary += 'C'; theta = 0; }
        else {
            result.itinerary += x < c ? 'L' : 'R';
            theta *= map.derivative(x) > 0 ? 1 : -1;
        }
        result.signs.push_back(theta);
        series.push_back(theta);
        if (theta == 0) break;
    }
    // The smallest zero of D(t) = sum theta_k t^k in (0, 1): entropy ln(1/s) (Milnor & Thurston 1988, Theorem 6.3).
    const auto value = [&](double t) { double sum = 0, power = 1; for (const double a : series) { sum += a * power; power *= t; } return sum; };
    double previous = value(0.01), lo = 0, hi = 0;
    for (double t = 0.011; t < 0.9995; t += 0.0005) {
        const double v = value(t);
        if ((v > 0) != (previous > 0)) { lo = t - 0.0005; hi = t; break; }
        previous = v;
    }
    if (hi > 0) {
        for (int i = 0; i < 100; ++i) { const double m = 0.5 * (lo + hi); ((value(m) > 0) == (value(lo) > 0) ? lo : hi) = m; }
        result.zero = 0.5 * (lo + hi);
        result.entropy = -std::log(result.zero);
    }
    return result;
}

BlockEntropy blockEntropy(const IntervalMap& map, const std::vector<double>& orbit, std::size_t maxBlock) {
    BlockEntropy result;
    if (orbit.size() < 16) return result;
    const auto cuts = map.cuts();
    std::vector<std::uint32_t> symbols;
    symbols.reserve(orbit.size());
    std::uint32_t alphabet = static_cast<std::uint32_t>(cuts.size() + 1);
    for (const double x : orbit) {
        if (map.finitelyManyLaps())
            symbols.push_back(static_cast<std::uint32_t>(std::upper_bound(cuts.begin(), cuts.end(), x) - cuts.begin()));
        else {   // Gauss: the continued-fraction digit, capped
            alphabet = 33;
            symbols.push_back(static_cast<std::uint32_t>(std::min(32.0, std::floor(1 / std::max(x, 1e-300)))));
        }
    }
    double previous = 0;
    const double limit = std::pow(2.0, 62);
    for (std::size_t n = 1; n <= maxBlock && std::pow(double(alphabet), double(n)) < limit && n < orbit.size(); ++n) {
        std::unordered_map<std::uint64_t, std::size_t> counts;
        std::uint64_t power = 1;
        for (std::size_t i = 1; i < n; ++i) power *= alphabet;
        std::uint64_t code = 0;
        for (std::size_t i = 0; i < symbols.size(); ++i) {
            if (i >= n) code -= symbols[i - n] * power;
            code = code * alphabet + symbols[i];
            if (i + 1 >= n) ++counts[code];
        }
        const double total = double(symbols.size() - n + 1);
        double h = 0;
        for (const auto& [block, count] : counts) { const double p = double(count) / total; h -= p * std::log(p); }
        result.blockEntropies.push_back(h);
        result.rates.push_back(h - previous);
        previous = h;
        if (double(counts.size()) > total / 20) break;   // blocks no longer sampled well
    }
    result.entropy = result.rates.empty() ? 0.0 : result.rates.back();
    return result;
}

}  // namespace dynsyslab::core
