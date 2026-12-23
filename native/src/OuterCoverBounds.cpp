// The numerical half of the outer cover (core/OuterCover.hpp): certified Perron bounds of the weighted transition matrices
// and what the Palis programme reads from them. Collatz 1942, Math. Z. 48:221 and Wielandt 1950, Math. Z. 52:642 (the
// min-max characterisation behind the check); Moore, Kearfott and Cloud 2009 (interval arithmetic); Falconer 2014, ch. 3
// (box counting). Theory: docs/architecture/OUTER_COVER.md.
#include <dynsyslab/core/OuterCover.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::core {
using numerics::Interval;

namespace {
// c^t rounded up, for c >= 0: integer powers by repeated interval products, else exp(t log c) (c = 0 gives 0 for t > 0).
double upperPower(double c, double t) {
    if (t == 0.0) return 1.0;
    if (c <= 0.0) return 0.0;
    if (t == std::floor(t) && t > 0 && t <= 16) {
        Interval r(1.0);
        for (int k = 0; k < int(t); ++k) r = r * Interval(c);
        return r.hi;
    }
    return numerics::exp(Interval(t) * numerics::log(Interval(c))).hi;
}

struct Entry { int to{}; double w{}; };

// Certified rho for one strongly connected component given as local rows; returns v too.
ComponentBound boundComponent(const std::vector<int>& nodes, const std::vector<std::vector<Entry>>& rows) {
    ComponentBound cb;
    cb.nodes = nodes;
    const int m = int(nodes.size());
    // Power iteration on A + I (primitive when A is irreducible) for a positive vector; no proof needed for it.
    std::vector<double> v(static_cast<std::size_t>(m), 1.0 / m), nv(static_cast<std::size_t>(m), 0.0);
    for (int it = 0; it < 20000; ++it) {
        double sum = 0;
        for (int i = 0; i < m; ++i) {
            double s = v[std::size_t(i)];
            for (const auto& e : rows[std::size_t(i)]) s += e.w * v[std::size_t(e.to)];
            nv[std::size_t(i)] = s;
            sum += s;
        }
        double change = 0;
        for (int i = 0; i < m; ++i) {
            nv[std::size_t(i)] /= sum;
            change = std::max(change, std::abs(nv[std::size_t(i)] - v[std::size_t(i)]) / nv[std::size_t(i)]);
        }
        v.swap(nv);
        if (change < 1e-15) break;
    }
    // Collatz-Wielandt check in outward arithmetic: rho <= max_i (A v)_i / v_i for any v > 0.
    double rho = 0;
    for (int i = 0; i < m; ++i) {
        v[std::size_t(i)] = std::max(v[std::size_t(i)], 1e-300);
        Interval s(0.0);
        for (const auto& e : rows[std::size_t(i)]) s = s + Interval(e.w) * Interval(v[std::size_t(e.to)]);
        rho = std::max(rho, (Interval(s.hi) / Interval(v[std::size_t(i)])).hi);
    }
    Interval total(0.0);
    double vmin = std::numeric_limits<double>::infinity();
    for (const double x : v) { total = total + Interval(x); vmin = std::min(vmin, x); }
    cb.rho = rho;
    cb.v = v;
    cb.sumOverMin = (Interval(total.hi) / Interval(vmin)).hi;
    return cb;
}
}  // namespace

WeightedSpectralBound weightedSpectralBound(const OuterCover& cover, double t) {
    if (!(t >= 0)) throw std::invalid_argument("weighted spectral bound: t must be nonnegative");
    WeightedSpectralBound out;
    out.t = t;
    const int n = cover.size();
    std::vector<std::vector<int>> adj(static_cast<std::size_t>(n));
    for (int v = 0; v < n; ++v)
        for (const auto& e : cover.out[std::size_t(v)]) adj[std::size_t(v)].push_back(e.to);
    int count = 0;
    const auto comp = stronglyConnectedComponents(adj, count);
    std::vector<std::vector<int>> members(static_cast<std::size_t>(count));
    for (int v = 0; v < n; ++v) members[std::size_t(comp[std::size_t(v)])].push_back(v);
    std::vector<int> local(std::size_t(n), 0);
    for (const auto& mem : members)
        for (std::size_t k = 0; k < mem.size(); ++k) local[std::size_t(mem[k])] = int(k);
    for (int c = 0; c < count; ++c) {
        const auto& mem = members[std::size_t(c)];
        std::vector<std::vector<Entry>> rows(mem.size());
        bool loop = false;
        for (std::size_t k = 0; k < mem.size(); ++k)
            for (const auto& e : cover.out[std::size_t(mem[k])])
                if (comp[std::size_t(e.to)] == c) {
                    rows[k].push_back({local[std::size_t(e.to)], upperPower(e.contraction, t)});
                    loop = loop || e.to == mem[k];
                }
        if (mem.size() == 1 && !loop) continue;   // a trivial component: spectral radius 0, and it carries no recurrent set
        auto cb = boundComponent(mem, rows);
        out.rho = std::max(out.rho, cb.rho);
        out.components.push_back(std::move(cb));
    }
    return out;
}

double boxDimensionBound(double countingRho, double lambda) {
    if (!(lambda > 0)) throw std::invalid_argument("box dimension bound: the cone rate must be positive");
    if (countingRho <= 1.0) return 0.0;
    return (numerics::log(Interval(countingRho)) / Interval(lambda)).hi;
}

double boxCountBound(const WeightedSpectralBound& counting, double lambda, double cellWidth, double r) {
    if (counting.t != 0.0) throw std::invalid_argument("box count bound: needs the counting matrix (t = 0)");
    if (!(r > 0) || r > cellWidth) throw std::invalid_argument("box count bound: need 0 < r <= cell width");
    const double d = boxDimensionBound(counting.rho, lambda);
    Interval total(0.0);
    for (const auto& c : counting.components) {
        const double rho = std::max(c.rho, 1.0);
        total = total + Interval(2.0) * Interval(c.sumOverMin) * Interval(rho);
    }
    const Interval scale = numerics::exp(Interval(d) * numerics::log(Interval(cellWidth) / Interval(r)));
    return (total * scale).hi;
}

DimensionSumResult dimensionSumCondition(double dUnstable, double dStable) {
    DimensionSumResult r;
    r.sum = (Interval(dUnstable) + Interval(dStable)).hi;
    r.margin = (Interval(1.0) - Interval(dUnstable) - Interval(dStable)).lo;
    r.holds = r.sum < 1.0;
    return r;
}

MomentConditions momentConditions(const OuterCover& cover, double lambda) {
    MomentConditions m;
    m.rho1 = weightedSpectralBound(cover, 1.0).rho;
    m.rho2 = weightedSpectralBound(cover, 2.0).rho;
    m.lambdaSquaredRho2 = (Interval(lambda) * Interval(lambda) * Interval(m.rho2)).hi;
    m.holds = m.rho1 < 1.0 && m.lambdaSquaredRho2 < 1.0;
    return m;
}

}  // namespace dynsyslab::core
