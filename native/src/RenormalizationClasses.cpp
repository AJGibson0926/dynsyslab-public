// W^u of renormalization and the events along it for other universality classes (core/RenormalizationClasses.hpp).
#include <dynsyslab/core/RenormalizationClasses.hpp>

#include "RenormalizationClassSeries.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace renormalization_class;
constexpr int kP = 16;   // the largest order of the local series

struct UJet {   // a truncated power series in u, order <= kP
    std::array<D, kP + 1> c{};
};
int gOrder = kP;
UJet operator+(UJet a, const UJet& b) { for (int i = 0; i <= gOrder; ++i) a.c[std::size_t(i)] = a.c[std::size_t(i)] + b.c[std::size_t(i)]; return a; }
UJet operator*(const UJet& a, const UJet& b) {
    UJet r;
    for (int i = 0; i <= gOrder; ++i) {
        if (a.c[std::size_t(i)].hi == 0) continue;
        for (int j = 0; i + j <= gOrder; ++j) r.c[std::size_t(i + j)] = r.c[std::size_t(i + j)] + a.c[std::size_t(i)] * b.c[std::size_t(j)];
    }
    return r;
}
UJet inverse(const UJet& a) {   // 1/a by the recursion a0 r_k = -sum_{j>=1} a_j r_(k-j)
    UJet r;
    const D i0 = D(1) / a.c[0];
    r.c[0] = i0;
    for (int k = 1; k <= gOrder; ++k) {
        D s(0);
        for (int j = 1; j <= k; ++j) s = s + a.c[std::size_t(j)] * r.c[std::size_t(k - j)];
        r.c[std::size_t(k)] = -(s * i0);
    }
    return r;
}

D fixedPointOf(const Map<D>& f, int z) {   // the fixed point x > 0 of f(x) = sum c_i x^(z i)
    D x(0.6);
    for (int it = 0; it < 60; ++it) {
        D v = value(f, x, z) - x, d(0);
        D t(1), xp = power(x, z - 1);
        for (std::size_t i = 1; i < f.size(); ++i) { d = d + f[i] * D(double(z) * double(i)) * t * xp; t = t * power(x, z); }
        const D step = v / (d - D(1));
        x = x - step;
        if (!(std::abs(x.hi) < 10)) return D(NAN);
        if (std::abs(step.hi) < 1e-30) break;
    }
    return x;
}
D slopeAt(const Map<D>& f, D x, int z) {
    D d(0), t(1);
    const D xp = power(x, z - 1);
    for (std::size_t i = 1; i < f.size(); ++i) { d = d + f[i] * D(double(z) * double(i)) * t * xp; t = t * power(x, z); }
    return d;
}

}  // namespace

namespace renormalization_class {

void finishEvents(ClassManifold& out) {
    // An event implied by an earlier one (f^2(0) = 0 gives f^4(0) = 0; a merge is also a landing) is dropped: keep the first.
    std::vector<ClassEvent> kept;
    for (const auto& e : out.events)
        if (std::none_of(kept.begin(), kept.end(), [&](const ClassEvent& k) { return std::abs(k.position - e.position) < 1e-9 * (1 + std::abs(e.position)); }))
            kept.push_back(e);
    out.events = kept;
    std::sort(out.events.begin(), out.events.end(), [](const ClassEvent& a, const ClassEvent& b) { return a.position < b.position; });
    // Reference: for doubling the flip nearest u = 0 with u > 0; for tupling the superstable orbit of period n nearest 0.
    const std::string refName = out.tupling == 2 ? "flip" : "superstable_" + std::to_string(out.tupling);
    double ref = 0;
    for (const auto& e : out.events) if (e.name == refName && e.position > 0 && (ref == 0 || e.position < ref)) ref = e.position;
    for (const auto& e : out.events)   // no flip in range (degree 4): the superstable orbit of period n
        if (ref == 0 && e.name == "superstable_" + std::to_string(out.tupling) && e.position > 0) ref = e.position;
    for (auto& e : out.events) e.ratio = ref != 0 ? e.position / ref : 0;
}

}  // namespace renormalization_class

ClassManifold classManifold(int z, int n, std::size_t terms, int order, double range, const std::vector<double>& at) {
    // Degree 6 and above: the series in |x|^z converges too slowly on [0, 1]; Chebyshev collocation, with terms as the nodes.
    // Quartic tripling as well: the series seed loses that cascade.
    if (z >= 6 || (z == 4 && n == 3)) return classManifoldCollocation(z, n, int(terms), range, at);
    if ((z != 2 && z != 4) || (n != 2 && n != 3)) throw std::invalid_argument("class manifold: an even degree 2..16, tupling 2 or 3");
    if (terms < 20 || terms > 48 || order < 6 || order > kP) throw std::invalid_argument("class manifold: terms 20..48, order 6..16");
    gOrder = order;
    const auto g = fixedPoint(z, n, terms);
    const auto A = linearization(g, z, n);
    const std::size_t T = terms;
    // delta and its eigenvector by inverse iteration at a fixed shift near delta (each step gains |delta - shift| / gap).
    const D shift(n == 2 ? (z == 2 ? 4.6692 : 7.2847) : (z == 2 ? 55.247 : 120.0));
    std::vector<D> eta(T, D(1));
    auto S = A; for (std::size_t i = 0; i < T; ++i) S[i][i] = S[i][i] - shift;
    for (int it = 0; it < 12; ++it) {
        auto w = solveLinear(S, eta);
        std::size_t p = 0; for (std::size_t i = 0; i < T; ++i) if (std::abs(w[i].hi) > std::abs(w[p].hi)) p = i;
        const D scale = w[p];
        for (auto& x : w) x = x / scale;
        eta = w;
    }
    std::size_t p = 0; for (std::size_t i = 0; i < T; ++i) if (std::abs(eta[i].hi) > std::abs(eta[p].hi)) p = i;
    D delta(0); for (std::size_t j = 0; j < T; ++j) delta = delta + A[p][j] * eta[j];
    delta = delta / eta[p];
    { const D s = eta[0]; for (auto& x : eta) x = x / s; }
    // Local series: K_0 = g, K_1 = eta, then the cohomological equations order by order.
    Map<UJet> K(T + 1);
    for (std::size_t i = 0; i <= T; ++i) K[i].c[0] = g[i];
    for (std::size_t i = 0; i < T; ++i) K[i + 1].c[1] = eta[i];
    D dp = delta;
    for (int p = 2; p <= order; ++p) {
        dp = dp * delta;
        const auto r = renormalize(K, z, n);
        std::vector<D> b(T);
        for (std::size_t i = 0; i < T; ++i) b[i] = -r[i + 1].c[std::size_t(p)];
        auto S = A; for (std::size_t i = 0; i < T; ++i) S[i][i] = S[i][i] - dp;
        const auto x = solveLinear(S, b);
        for (std::size_t i = 0; i < T; ++i) K[i + 1].c[std::size_t(p)] = x[i];
    }
    ClassManifold out;
    out.degree = z; out.tupling = n;
    out.delta = delta.toDouble();
    out.alpha = (D(1) / criticalValue(g, z, n)).toDouble();
    for (int p = 0; p <= order; ++p) { double s = 0; for (std::size_t i = 0; i <= T; ++i) s += std::abs(K[i].c[std::size_t(p)].hi); out.seriesNorms.push_back(s); }
    // The map at u: R^k K(u / delta^k), k chosen so that |u| / delta^k stays well inside the series' radius.
    const int pull = n == 2 && z == 2 ? 4 : 2;
    D shrink(1); for (int k = 0; k < pull; ++k) shrink = shrink * delta;
    const auto mapAt = [&](D u) {
        const D w = u / shrink;
        Map<D> f(T + 1);
        for (std::size_t i = 0; i <= T; ++i) { D s(0), q(1); for (int p = 0; p <= order; ++p) { s = s + K[i].c[std::size_t(p)] * q; q = q * w; } f[i] = s; }
        for (int k = 0; k < pull; ++k) f = renormalize(f, z, n);
        return f;
    };
    for (const double u : at) { std::vector<double> m; for (const auto& c : mapAt(D(u))) m.push_back(c.toDouble()); out.samples.push_back(m); }
    struct Spec { std::string name; std::function<D(const Map<D>&)> phi; };
    std::vector<Spec> specs{
        {"flip", [&](const Map<D>& f) { const D x = fixedPointOf(f, z); return slopeAt(f, x, z) + D(1); }},
        {"merge", [&](const Map<D>& f) { return criticalValue(f, z, 3) - fixedPointOf(f, z); }}};
    for (int k = 2; k <= 2 * n; ++k) specs.push_back({"superstable_" + std::to_string(k), [&, k](const Map<D>& f) { return criticalValue(f, z, k); }});
    for (int k = 2; k <= n + 1; ++k) specs.push_back({"landing_" + std::to_string(k), [&, k](const Map<D>& f) { return criticalValue(f, z, k + 1) - criticalValue(f, z, k); }});
    const int steps = 480;
    std::vector<Map<D>> maps;
    std::vector<D> us;
    for (int i = 0; i <= steps; ++i) { const D u(-range + 2 * range * double(i) / steps); us.push_back(u); maps.push_back(mapAt(u)); }
    for (const auto& sp : specs) {
        std::vector<double> vals;
        for (const auto& f : maps) vals.push_back(sp.phi(f).toDouble());
        for (int i = 0; i < steps; ++i) {
            if (!std::isfinite(vals[std::size_t(i)]) || !std::isfinite(vals[std::size_t(i) + 1])) continue;
            if (vals[std::size_t(i)] * vals[std::size_t(i) + 1] > 0) continue;
            if (std::abs(vals[std::size_t(i)] - vals[std::size_t(i) + 1]) > 1) continue;   // a pole, not a zero
            D a = us[std::size_t(i)], b = us[std::size_t(i) + 1], fa(vals[std::size_t(i)]);
            for (int it = 0; it < 110; ++it) {
                const D c = D(0.5) * (a + b), fc = sp.phi(mapAt(c));
                if ((fc.hi <= 0) == (fa.hi <= 0)) { a = c; fa = fc; } else b = c;
            }
            const D u = D(0.5) * (a + b), h(1e-9);
            const D slope = (sp.phi(mapAt(u + h)) - sp.phi(mapAt(u - h))) / (h + h);
            ClassEvent e{sp.name, u.toDouble(), 0, slope.toDouble(), {}};
            for (const auto& c : mapAt(u)) e.map.push_back(c.toDouble());
            out.events.push_back(e);
        }
    }
    renormalization_class::finishEvents(out);
    return out;
}

}  // namespace dynsyslab::core
