// Newton's method and continuation in place of settling: Keller 1977; Parker & Chua 1989, ch. 4-5; the window's extent: Yorke,
// Grebogi, Ott & Tedeschini-Lalli 1985.
#include <dynsyslab/core/OrbitBranches.hpp>
#include <dynsyslab/core/PeriodicOrbitCensus.hpp>
#include <dynsyslab/core/StableWindows.hpp>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core {
namespace {

double gap(const std::vector<double>& a, const std::vector<double>& b, const std::vector<std::size_t>& angles, double wrap) {
    double sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        double d = a[i] - b[i];
        if (std::find(angles.begin(), angles.end(), i) != angles.end()) d = std::remainder(d, wrap);
        sum += d * d;
    }
    return std::sqrt(sum);
}

template <class Work> void inParallel(std::size_t count, std::size_t threads, const Work& work) {
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    const auto run = [&] { for (std::size_t i; (i = next++) < count;) try { work(i); } catch (const std::exception&) {} };
    for (std::size_t t = 1; t < std::min(threads, count); ++t) pool.emplace_back(run);
    run();
    for (auto& t : pool) t.join();
}

}  // namespace

StableWindows stableWindows(const DrivenFamily& family, const StroboscopicSettings& settings, double first, double last,
                            const StableWindowOptions& o) {
    if (!(first < last)) throw std::invalid_argument("stable windows: the range is empty");
    if (o.values < 1) throw std::invalid_argument("stable windows: at least one parameter value");
    StableWindows result;
    if (!supportsTaylorPeriodMap(*family(first).first)) return result;
    const auto value = [&](std::size_t k) { return first + (last - first) * (double(k) + 0.5) / double(o.values); };
    struct Cycle { std::size_t at; PrimeOrbit orbit; };
    std::vector<Cycle> cycles;
    std::vector<std::pair<std::shared_ptr<const ODESystem>, SinusoidalDriver>> members;   // made here: a family need not be thread-safe
    for (std::size_t k = 0; k < o.values; ++k) members.push_back(family(value(k)));
    for (std::size_t k = 0; k < o.values; ++k) {
        const TaylorPeriodMap map(*members[k].first, members[k].second, {16, 40, settings.angles});
        OrbitCensusOptions census;
        census.maxPeriod = o.maxPeriod;
        census.low = o.low;
        census.high = o.high;
        census.grid = o.seeds;
        census.maxCloseReturns = 400;
        census.threads = o.threads;
        auto found = periodicOrbitCensus(map, census);
        for (auto& orbit : found.orbits) cycles.push_back({k, std::move(orbit)});
    }
    result.cycles = cycles.size();
    std::sort(cycles.begin(), cycles.end(), [](const auto& a, const auto& b) {
        return a.orbit.period != b.orbit.period ? a.orbit.period < b.orbit.period : a.at != b.at ? a.at < b.at : a.orbit.points < b.orbit.points; });

    OrbitBranchOptions options;
    options.maxPeriods = o.maxPeriods;
    options.wrap = o.wrap;
    std::mutex familyLock;
    const DrivenFamily shared = [&](double m) { const std::lock_guard hold(familyLock); return family(m); };
    std::vector<char> covered(cycles.size(), 0);
    // A cycle met by an earlier curve at its value is not followed again; the curves of one round run side by side.
    const std::size_t round = std::max<std::size_t>(1, o.threads);
    for (std::size_t from = 0; from < cycles.size();) {
        std::vector<std::size_t> batch;
        for (; from < cycles.size() && batch.size() < round; ++from) if (!covered[from]) batch.push_back(from);
        struct Followed { std::vector<OrbitCurvePoint> curve; std::vector<StableWindow> windows; };
        std::vector<Followed> followed(batch.size());
        inParallel(batch.size(), o.threads, [&](std::size_t b) {
            const auto& cycle = cycles[batch[b]];
            auto& [curve, windows] = followed[b];
            curve = orbitCurve(shared, settings, cycle.orbit.points.front(), cycle.orbit.period, value(cycle.at), first, last, options);
            for (std::size_t i = 0; i < curve.size();) {
                if (!(curve[i].largest < 1 + 1e-6)) { ++i; continue; }
                std::size_t j = i;
                while (j + 1 < curve.size() && curve[j + 1].largest < 1 + 1e-6 && !curve[j + 1].turn) ++j;
                if (j + 1 < curve.size() && curve[j + 1].turn && curve[j].largest < 1) ++j;   // the fold closes the window
                const auto a = i, z = j;
                i = std::max(j, i + 1);
                if (!(std::abs(curve[a].parameter - curve[z].parameter) > o.narrowest * (last - first))) continue;
                StableWindow w;
                w.period = cycle.orbit.period;
                const bool backwards = !curve[a].turn && (curve[z].turn || (z + 1 == curve.size() && a > 0 && curve[a].largest > 1 - 1e-3));
                const auto& birth = curve[backwards ? z : a];
                const auto& end = curve[backwards ? a : z];
                w.birth = birth.parameter;
                w.end = end.parameter;
                w.fold = birth.turn;
                const double edge = 1e-9 * (last - first);
                w.birthInside = birth.parameter > first + edge && birth.parameter < last - edge;
                w.endInside = end.parameter > first + edge && end.parameter < last - edge;
                w.startParameter = w.birth + 0.1 * (w.end - w.birth);
                // The cycle there: the curve's nearest point, then Newton's method at the exact value.
                const auto near = std::min_element(curve.begin() + std::ptrdiff_t(a), curve.begin() + std::ptrdiff_t(z) + 1,
                    [&](const auto& x, const auto& y) { return std::abs(x.parameter - w.startParameter) < std::abs(y.parameter - w.startParameter); });
                if (auto exact = orbitNear(shared, settings, near->state, cycle.orbit.period, near->parameter, w.startParameter, options); !exact.empty())
                    w.start = std::move(exact);
                else {
                    w.startParameter = near->parameter;
                    w.start = orbitNear(shared, settings, near->state, cycle.orbit.period, near->parameter, near->parameter, options);
                }
                if (!w.start.empty()) windows.push_back(std::move(w));
            }
        });
        for (std::size_t b = 0; b < batch.size(); ++b) {      // in the cycles' order, whichever thread was first
            const auto& cycle = cycles[batch[b]];
            auto& [curve, windows] = followed[b];
            ++result.curves;
            for (std::size_t i = 0; i + 1 < curve.size(); ++i)
                for (std::size_t k = 0; k < o.values; ++k) {
                    const double p0 = curve[i].parameter, p1 = curve[i + 1].parameter, at = value(k);
                    if (p0 == p1 || (at - p0) * (at - p1) > 0) continue;
                    auto x = curve[i].state;
                    double step = 0;
                    for (std::size_t c = 0; c < x.size(); ++c) { const double d = curve[i + 1].state[c] - x[c]; step += d * d; x[c] += d * (at - p0) / (p1 - p0); }
                    const double reach = std::max(1e-6, 0.2 * step);   // the chord's distance from a curve: second order in the step
                    for (std::size_t c = 0; c < cycles.size(); ++c) {
                        if (covered[c] || cycles[c].at != k || cycles[c].orbit.period != cycle.orbit.period) continue;
                        for (const auto& point : cycles[c].orbit.points) if (gap(point, x, settings.angles, o.wrap) < reach) { covered[c] = 1; break; }
                    }
                }
            for (auto& w : windows) {
                const bool known = std::any_of(result.windows.begin(), result.windows.end(), [&](const auto& k) {
                    return k.period == w.period && std::abs(k.birth - w.birth) + std::abs(k.end - w.end) < 1e-3 * std::abs(w.end - w.birth)
                        && std::any_of(k.start.begin(), k.start.end(), [&](const auto& p) { return gap(p, w.start.front(), settings.angles, o.wrap) < 1e-3; }); });
                if (!known) result.windows.push_back(std::move(w));
            }
        }
    }
    std::sort(result.windows.begin(), result.windows.end(), [](const auto& a, const auto& b) {
        const double x = std::abs(a.end - a.birth), y = std::abs(b.end - b.birth);
        return x != y ? x > y : a.start < b.start; });
    return result;
}

}  // namespace dynsyslab::core
