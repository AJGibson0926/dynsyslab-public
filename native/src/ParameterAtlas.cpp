// Adaptive attractor atlas over a parameter plane (ParameterAtlas.hpp). Quadtree refinement where neighbouring cells differ
// (Berger & Oliger 1984); cycles by Newton on P^p (AttractorCensus.hpp); exponents after Benettin et al. 1980; mirror twins from
// the half-period symmetry (Swift & Wiesenfeld 1984). Numerical evidence only.
#include <dynsyslab/core/ParameterAtlas.hpp>

#include <dynsyslab/core/AttractorCensus.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <map>
#include <memory>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core {
namespace {
constexpr double kTwoPi = 6.283185307179586;
using Vec = std::vector<double>;

bool isAngle(const std::vector<std::size_t>& angles, std::size_t i) { return std::find(angles.begin(), angles.end(), i) != angles.end(); }
void wrap(Vec& x, const std::vector<std::size_t>& angles) { for (std::size_t a : angles) if (a < x.size()) x[a] -= kTwoPi * std::round(x[a] / kTwoPi); }
double distance(const Vec& a, const Vec& b, const std::vector<std::size_t>& angles) {
    double d = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        double e = a[i] - b[i];
        if (isAngle(angles, i)) e -= kTwoPi * std::round(e / kTwoPi);
        d = std::max(d, std::abs(e));
    }
    return d;
}

struct FamilyMap { std::unique_ptr<ODESystem> system; std::unique_ptr<TaylorPeriodMap> map; };
FamilyMap buildMap(const TaylorFamily& f, double p0, double p1) {
    SystemConfiguration config = f.configuration;
    SinusoidalDriver driver = f.driver;
    if (f.p0Name == "amplitude") driver.amplitude = p0 * f.p0Scale; else config.parameters[f.p0Name] = p0 * f.p0Scale;
    if (f.p1Name == "amplitude") driver.amplitude = p1 * f.p1Scale; else config.parameters[f.p1Name] = p1 * f.p1Scale;
    FamilyMap m;
    m.system = createSystem(config);
    m.map = std::make_unique<TaylorPeriodMap>(*m.system, driver, f.settings);
    return m;
}

// One start: the attractor it settles on.
AtlasAttractor settle(const TaylorPeriodMap& map, Vec x, const AtlasOptions& o, const std::vector<std::size_t>& angles,
                      std::size_t& periods) {
    AtlasAttractor a;
    wrap(x, angles);
    std::size_t done = 0;
    std::vector<Vec> orbit(o.maxPeriod + 1);
    while (done < o.maxSettle) {
        map.advance(x.data(), o.chunk);
        done += o.chunk; periods += o.chunk;
        if (done < o.minSettle) continue;
        orbit[0] = x;
        for (std::size_t k = 1; k <= o.maxPeriod; ++k) { orbit[k] = orbit[k - 1]; map.advance(orbit[k].data(), 1); }
        done += o.maxPeriod; periods += o.maxPeriod;
        for (std::size_t p = 1; p <= o.maxPeriod; ++p) {
            if (distance(orbit[p], x, angles) > o.newtonRadius) continue;
            const auto c = periodMapCycle(map, x, p);
            periods += 3 * p * std::max<std::size_t>(1, c.iterations);
            if (c.converged && c.largestMultiplier < 1 && distance(c.points[0], x, angles) < 10 * o.newtonRadius) {
                a.kind = "periodic"; a.period = c.period; a.largestMultiplier = c.largestMultiplier; a.point = c.points[0];
                wrap(a.point, angles);
                if (!angles.empty()) {
                    const Vec y = map.flow(a.point, a.period);
                    periods += a.period;
                    a.winding = int(std::lround((y[angles[0]] - a.point[angles[0]]) / kTwoPi));
                }
                return a;
            }
            break;   // the smallest close return failed; keep iterating
        }
        x = orbit[o.maxPeriod];
    }
    // Largest exponent with one renormalized tangent vector.
    Vec t{1.0, 0.0};
    t.resize(x.size(), 0.0);
    double sum = 0;
    for (std::size_t k = 0; k < o.lyapunovPeriods; ++k) {
        map.advance(x.data(), 1, t.data(), 1);
        double norm = 0;
        for (const double v : t) norm += v * v;
        norm = std::sqrt(norm);
        sum += std::log(norm);
        for (double& v : t) v /= norm;
    }
    periods += o.lyapunovPeriods;
    a.lyapunov = sum / double(std::max<std::size_t>(1, o.lyapunovPeriods));
    a.kind = a.lyapunov > o.chaosThreshold ? "chaotic" : "unresolved";
    a.point = x;
    return a;
}

bool same(const AtlasAttractor& a, const AtlasAttractor& b, const TaylorPeriodMap& map, const AtlasOptions& o,
          const std::vector<std::size_t>& angles) {
    if (a.kind != b.kind) return false;
    if (a.kind != "periodic") return true;   // chaotic (or unresolved) sets of one cell are merged
    if (a.period != b.period || a.winding != b.winding) return false;
    Vec y = b.point;
    for (std::size_t k = 0; k < b.period; ++k) {
        if (distance(a.point, y, angles) < o.sameAttractor) return true;
        map.advance(y.data(), 1);
    }
    return false;
}

std::string name(const AtlasAttractor& a) {
    if (a.kind == "chaotic") return "C";
    if (a.kind == "unresolved") return "U";
    std::string s = "P" + std::to_string(a.period);
    if (a.winding) s += "r" + std::to_string(a.winding);
    return s;
}
std::string className(const std::vector<AtlasAttractor>& atts) {
    std::vector<std::string> names;
    for (const auto& a : atts) names.push_back(name(a));
    std::sort(names.begin(), names.end());
    std::string s;
    for (const auto& n : names) s += (s.empty() ? "" : "+") + n;
    return s.empty() ? "U" : s;
}
}  // namespace

std::vector<AtlasAttractor> atlasAttractors(const TaylorPeriodMap& map, const AtlasOptions& o, const std::vector<std::size_t>& angles,
                                            const std::vector<double>& reflection, std::size_t* periodsOut) {
    std::size_t periods = 0;
    std::vector<AtlasAttractor> found;
    auto add = [&](AtlasAttractor a) {
        for (const auto& b : found) if (same(b, a, map, o, angles)) return false;
        found.push_back(std::move(a));
        return true;
    };
    auto twin = [&](const AtlasAttractor& a) {
        if (!o.mirrorTwins || a.kind != "periodic" || map.settings().stepsPerPeriod % 2) return;
        Vec y = map.flowSteps(a.point, map.settings().stepsPerPeriod / 2);
        periods += 1;
        for (std::size_t i = 0; i < y.size(); ++i) y[i] *= reflection.empty() ? -1.0 : reflection.at(i);
        wrap(y, angles);
        AtlasAttractor b = a;
        b.point = y;
        b.winding = -a.winding;   // S = -I reverses the angle, so the rotation number changes sign
        add(std::move(b));
    };
    std::size_t distinctFromStarts = 0;
    for (const auto& s : o.starts) {
        if (add(settle(map, s, o, angles, periods))) { ++distinctFromStarts; twin(found.back()); }
    }
    if (distinctFromStarts > 1)
        for (const auto& s : o.extraStarts)
            if (add(settle(map, s, o, angles, periods))) twin(found.back());
    if (periodsOut) *periodsOut += periods;
    return found;
}

AtlasResult parameterAtlas(const TaylorFamily& family, const AtlasOptions& o) {
    if (o.base0 < 1 || o.base1 < 1 || o.maxDepth > 8) throw std::invalid_argument("parameter atlas: base grid >= 1 and max depth <= 8");
    if (o.starts.empty()) throw std::invalid_argument("parameter atlas: no starts");
    const auto t0 = std::chrono::steady_clock::now();
    AtlasResult res;
    std::map<std::string, int> classIndex;
    std::vector<int> labels;            // current level grid
    std::size_t n0 = o.base0, n1 = o.base1;
    std::vector<char> evaluate(n0 * n1, 1);
    labels.assign(n0 * n1, -1);
    const std::size_t threads = std::max<std::size_t>(1, o.threads);
    for (std::size_t level = 0;; ++level) {
        const double d0 = (o.p0High - o.p0Low) / double(n0), d1 = (o.p1High - o.p1Low) / double(n1);
        std::vector<std::size_t> todo;
        for (std::size_t k = 0; k < evaluate.size(); ++k) if (evaluate[k]) todo.push_back(k);
        std::vector<AtlasCell> cells(todo.size());
        std::atomic<std::size_t> next{0};
        std::atomic<std::size_t> periods{0};
        auto worker = [&]() {
            for (std::size_t q; (q = next++) < todo.size();) {
                AtlasCell& c = cells[q];
                c.level = level; c.i = todo[q] % n0; c.j = todo[q] / n0;
                c.p0 = o.p0Low + (double(c.i) + 0.5) * d0; c.p1 = o.p1Low + (double(c.j) + 0.5) * d1;
                try {
                    const auto m = buildMap(family, c.p0, c.p1);
                    c.attractors = atlasAttractors(*m.map, o, family.settings.angles, family.reflection, &c.periods);
                } catch (const std::exception&) {
                    c.attractors.clear();   // an orbit that left every bound: unresolved
                }
                periods += c.periods;
            }
        };
        std::vector<std::thread> pool;
        for (std::size_t t = 1; t < std::min(threads, todo.size()); ++t) pool.emplace_back(worker);
        worker();
        for (auto& t : pool) t.join();
        res.periods += periods;
        res.evaluatedPerLevel.push_back(todo.size());
        for (std::size_t q = 0; q < todo.size(); ++q) {
            auto& c = cells[q];
            const auto nm = className(c.attractors);
            auto it = classIndex.find(nm);
            if (it == classIndex.end()) { it = classIndex.emplace(nm, int(res.classes.size())).first; res.classes.push_back(nm); }
            c.label = it->second;
            labels[todo[q]] = c.label;
            res.cells.push_back(std::move(c));
        }
        if (level == o.maxDepth) break;
        // Refine cells whose class differs from an edge neighbour's.
        std::vector<char> refine(n0 * n1, 0);
        for (std::size_t j = 0; j < n1; ++j)
            for (std::size_t i = 0; i < n0; ++i) {
                const std::size_t k = j * n0 + i;
                if (i + 1 < n0 && labels[k + 1] != labels[k]) refine[k] = refine[k + 1] = 1;
                if (j + 1 < n1 && labels[k + n0] != labels[k]) refine[k] = refine[k + n0] = 1;
            }
        const std::size_t m0 = 2 * n0, m1 = 2 * n1;
        std::vector<int> child(m0 * m1);
        std::vector<char> childEvaluate(m0 * m1, 0);
        for (std::size_t j = 0; j < m1; ++j)
            for (std::size_t i = 0; i < m0; ++i) {
                const std::size_t parent = (j / 2) * n0 + i / 2;
                child[j * m0 + i] = labels[parent];
                childEvaluate[j * m0 + i] = refine[parent];
            }
        labels = std::move(child); evaluate = std::move(childEvaluate); n0 = m0; n1 = m1;
    }
    res.n0 = n0; res.n1 = n1; res.labels = std::move(labels);
    res.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return res;
}

}  // namespace dynsyslab::core
