// Jets of the event surfaces in Koopman coordinates of renormalization (UniversalJets.hpp).
#include <dynsyslab/core/UniversalJets.hpp>

#include "RenormalizationSeries.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace renormalization_series;
constexpr int kOrderU = 10;   // order of the local manifold in u
constexpr int kPull = 5;      // K(u, v) = R^kPull K_local(u / delta^kPull, v / lambda^kPull)

// A truncated polynomial in variables: an optional u (degree <= capU) and v_1..v_m (total degree <= capV).
struct Layout {
    std::vector<std::vector<int>> exponent;   // per monomial: [u, v_1, ..., v_m]
    struct Term { int a, b, c; };
    std::vector<Term> table;                  // monomial a * monomial b = monomial c
    int find(const std::vector<int>& e) const {
        for (std::size_t i = 0; i < exponent.size(); ++i) if (exponent[i] == e) return int(i);
        return -1;
    }
    Layout(int capU, int vars, int capV) {
        std::vector<int> e(std::size_t(vars) + 1, 0);
        std::function<void(int, int)> fill = [&](int k, int left) {
            if (k > vars) { exponent.push_back(e); return; }
            for (int d = 0; d <= left; ++d) { e[std::size_t(k)] = d; fill(k + 1, left - d); }
            e[std::size_t(k)] = 0;
        };
        for (int p = 0; p <= capU; ++p) { e[0] = p; fill(1, capV); }
        std::stable_sort(exponent.begin(), exponent.end(), [](const auto& x, const auto& y) {
            int a = 0, b = 0; for (int v : x) a += v; for (int v : y) b += v; return a < b; });
        for (std::size_t i = 0; i < exponent.size(); ++i)
            for (std::size_t j = 0; j < exponent.size(); ++j) {
                std::vector<int> s(exponent[i].size());
                int tv = 0;
                for (std::size_t k = 0; k < s.size(); ++k) { s[k] = exponent[i][k] + exponent[j][k]; if (k) tv += s[k]; }
                if (s[0] > capU || tv > capV) continue;
                table.push_back({int(i), int(j), find(s)});
            }
    }
};

struct Jet {
    const Layout* layout{};
    std::vector<D> c;
    Jet() = default;
    Jet(const Layout* l, D constant) : layout(l), c(l->exponent.size()) { c[0] = constant; }
};
const Layout* shared(const Jet& a, const Jet& b) { return a.layout ? a.layout : b.layout; }
Jet operator+(const Jet& a, const Jet& b) {
    if (!a.layout) return b;
    if (!b.layout) return a;
    Jet r = a;
    for (std::size_t i = 0; i < r.c.size(); ++i) r.c[i] += b.c[i];
    return r;
}
Jet operator*(const Jet& a, const Jet& b) {
    const Layout* l = shared(a, b);
    if (!a.layout || !b.layout) return Jet(l, D(0));
    Jet r(l, D(0));
    for (const auto& t : l->table) r.c[std::size_t(t.c)] += a.c[std::size_t(t.a)] * b.c[std::size_t(t.b)];
    return r;
}
Jet scaled(Jet a, D s) { for (auto& x : a.c) x = x * s; return a; }
Jet negative(Jet a) { for (auto& x : a.c) x = -x; return a; }
Jet inverse(const Jet& a) {   // 1/(c (1 + N)) = (1/c) sum (-N)^k, N without constant term
    const D c0 = a.c[0], ic = D(1) / c0;
    Jet n = scaled(a, ic); n.c[0] = D(0);
    Jet r(a.layout, D(1)), power(a.layout, D(1));
    for (std::size_t k = 1; k < a.c.size() && k < 16; ++k) {
        power = negative(power * n);
        bool zero = true;
        for (const auto& x : power.c) if (x.hi != 0) { zero = false; break; }
        if (zero) break;
        r = r + power;
    }
    return scaled(r, ic);
}
double leading(const Jet& a) { return a.c[0].hi; }
}  // namespace
}  // namespace dynsyslab::core

// value/slope/fixedPoint build constants as T(D(x)); a jet takes its layout from a thread-local context.
namespace dynsyslab::core {
namespace {
thread_local const Layout* context = nullptr;
struct LJet : Jet {   // a jet whose constructor from a number uses the current context
    LJet() = default;
    LJet(const Jet& j) : Jet(j) {}   // NOLINT
    explicit LJet(D x) : Jet(context, x) {}
};
LJet operator+(const LJet& a, const LJet& b) { return LJet(static_cast<const Jet&>(a) + static_cast<const Jet&>(b)); }
LJet operator*(const LJet& a, const LJet& b) { return LJet(static_cast<const Jet&>(a) * static_cast<const Jet&>(b)); }
LJet negative(const LJet& a) { return LJet(negative(static_cast<const Jet&>(a))); }
LJet inverse(const LJet& a) { return LJet(inverse(static_cast<const Jet&>(a))); }
double leading(const LJet& a) { return a.c[0].hi; }

struct EventSpec { const char* name; double low, high; std::function<LJet(const Map<LJet>&)> phi; };
LJet guessNearFixedPoint() { return LJet(D(0.55)); }
}  // namespace

UniversalJets universalJets(std::size_t terms, std::size_t modes, int order) {
    if (terms < 16 || terms > 36) throw std::invalid_argument("universal jets: terms must lie in 16..36");
    if (modes < 1 || modes > 3) throw std::invalid_argument("universal jets: modes must lie in 1..3");
    if (order < 1 || order > 3) throw std::invalid_argument("universal jets: order must lie in 1..3");
    const int m = int(modes);
    const auto g = feigenbaumFixedPoint(terms);
    const auto A = linearization(g);
    UniversalJets out;
    out.alpha = (D(1) / value(g, D(1))).toDouble();
    std::vector<D> unstable;
    const D delta = eigenpair(A, 4.6692, unstable);
    out.delta = delta.toDouble();
    { const D s = unstable[0]; for (auto& x : unstable) x = x / s; }
    // The scaling fields (Christiansen, Cvitanovic & Rugh 1990; Varin 2011), refined here; the coordinate changes alpha^-2k
    // are left out because every event surface is invariant under changes of coordinates.
    const double guesses[]{-0.123652712552687, -0.0573070210667, -0.0101458056721};
    std::vector<D> lambda;
    std::vector<std::vector<D>> vectors;
    for (int j = 0; j < m; ++j) { std::vector<D> v; lambda.push_back(eigenpair(A, guesses[j], v)); vectors.push_back(v); out.eigenvalues.push_back(lambda.back().toDouble()); }
    std::vector<double> spectrum{out.delta};   // for the resonance margin
    for (const double mu : {0.159628440382700, -0.123652712552687, -0.057307021066682, 0.025481238979013, -0.010145805672089,
                            0.004067642445, -0.001625278165367, 6.493e-4, -2.58777247166e-4})
        spectrum.push_back(mu);

    // Local manifold: monomials u^p v^n, solved in increasing total degree.
    const Layout local(kOrderU, m, order);
    Map<Jet> K(terms + 1);
    for (auto& x : K) x = Jet(&local, D(0));
    K[0].c[0] = D(1);
    for (std::size_t i = 0; i <= terms; ++i) K[i].c[0] = g[i];
    { std::vector<int> e(std::size_t(m) + 1, 0); e[0] = 1; const int at = local.find(e);
      for (std::size_t i = 0; i < terms; ++i) K[i + 1].c[std::size_t(at)] = unstable[i]; }
    for (int j = 0; j < m; ++j) { std::vector<int> e(std::size_t(m) + 1, 0); e[std::size_t(j) + 1] = 1; const int at = local.find(e);
      for (std::size_t i = 0; i < terms; ++i) K[i + 1].c[std::size_t(at)] = vectors[std::size_t(j)][i]; }
    double margin = 1e300;
    const int top = kOrderU + order;
    for (int degree = 2; degree <= top; ++degree) {
        const auto r = renormalize(K);
        for (std::size_t q = 0; q < local.exponent.size(); ++q) {
            const auto& e = local.exponent[q];
            int d = 0; for (int x : e) d += x;
            if (d != degree) continue;
            D rate(1);
            for (int p = 0; p < e[0]; ++p) rate *= delta;
            for (int j = 0; j < m; ++j) for (int p = 0; p < e[std::size_t(j) + 1]; ++p) rate *= lambda[std::size_t(j)];
            for (const double mu : spectrum) margin = std::min(margin, std::abs(rate.toDouble() - mu));
            std::vector<D> b(terms);
            for (std::size_t i = 0; i < terms; ++i) b[i] = -r[i + 1].c[q];
            const auto w = solve(shifted(A, rate), b);
            for (std::size_t i = 0; i < terms; ++i) K[i + 1].c[q] = w[i];
        }
    }
    out.resonanceMargin = margin;

    // Jets in v only, and K(u, v) for u a jet in v.
    const Layout vonly(0, m, order);
    context = &vonly;
    D pull(1); for (int i = 0; i < kPull; ++i) pull *= delta;
    std::vector<D> vpull(std::size_t(m), D(1));
    for (int j = 0; j < m; ++j) for (int i = 0; i < kPull; ++i) vpull[std::size_t(j)] = vpull[std::size_t(j)] / lambda[std::size_t(j)];
    const auto manifold = [&](const LJet& u) {
        const LJet z(scaled(u, D(1) / pull));
        std::vector<LJet> zp{LJet(D(1))};
        for (int p = 1; p <= kOrderU; ++p) zp.push_back(zp.back() * z);
        Map<LJet> q(terms + 1);
        for (std::size_t i = 0; i <= terms; ++i) {
            LJet s(D(0));
            for (std::size_t t = 0; t < local.exponent.size(); ++t) {
                const auto& e = local.exponent[t];
                std::vector<int> ev(e.size(), 0);
                D f = K[i].c[t];
                if (f.hi == 0) continue;
                for (int j = 0; j < m; ++j) { ev[std::size_t(j) + 1] = e[std::size_t(j) + 1]; for (int p = 0; p < e[std::size_t(j) + 1]; ++p) f = f * vpull[std::size_t(j)]; }
                LJet mono(D(0)); mono.c[std::size_t(vonly.find(ev))] = f;
                s = s + mono * zp[std::size_t(e[0])];
            }
            q[i] = s;
        }
        for (int i = 0; i < kPull; ++i) q = renormalize(q);
        return q;
    };
    const auto fixed = [](const Map<LJet>& q) { return fixedPoint(q, guessNearFixedPoint()); };
    const std::vector<EventSpec> events{
        {"flip", 0.85, 0.92, [&](const Map<LJet>& q) { return slope(q, fixed(q)) + LJet(D(1)); }},
        {"superstable", 0.49, 0.56, [](const Map<LJet>& q) { return critical(q, 2); }},
        {"merge", -0.19, -0.14, [&](const Map<LJet>& q) { return critical(q, 3) + negative(fixed(q)); }},
        {"window_3", -0.45, -0.39, [](const Map<LJet>& q) { return critical(q, 3); }},
        {"full_chaos", -0.80, -0.75, [](const Map<LJet>& q) { return critical(q, 3) + negative(critical(q, 2)); }}};
    for (const auto& ix : vonly.exponent) out.indices.push_back(std::vector<int>(ix.begin() + 1, ix.end()));
    std::vector<std::size_t> unit;   // position of v_j in the list of monomials
    for (int j = 0; j < m; ++j) { std::vector<int> z(std::size_t(m), 0); z[std::size_t(j)] = 1;
      unit.push_back(std::size_t(std::find(out.indices.begin(), out.indices.end(), z) - out.indices.begin())); }
    const auto constantAt = [&](const EventSpec& e, D u) { return e.phi(manifold(LJet{u})).c[0]; };
    for (const auto& e : events) {
        D x(e.low), y(e.high), p = constantAt(e, x);   // secant on W^u (v = 0)
        for (int it = 0; it < 60; ++it) {
            const D q = constantAt(e, y);
            if (q.hi == p.hi && q.lo == p.lo) break;
            const D z = y - q * (y - x) / (q - p);
            x = y; p = q; y = z;
            if (std::abs((y - x).hi) < 1e-28) break;
        }
        if (!(y.hi > e.low && y.hi < e.high)) throw std::runtime_error(std::string("universal jets: no crossing for ") + e.name);
        const D h(1e-12);
        const D along = (constantAt(e, y + h) - constantAt(e, y - h)) / (h + h);
        LJet u{y};   // u = H_E(v): Newton with the constant derivative gains one order per step
        for (int it = 0; it < order + 2; ++it) {
            const LJet phi = e.phi(manifold(u));
            for (std::size_t t = 1; t < u.c.size(); ++t) u.c[t] -= phi.c[t] / along;
        }
        EventJet out_e{e.name, y.toDouble(), {}, {}, {}};
        for (std::size_t t = 0; t < u.c.size(); ++t) out_e.coefficient.push_back(t ? u.c[t].toDouble() : y.toDouble());
        out.events.push_back(out_e);
    }
    context = nullptr;
    // Gauge fixed on the flips: I_E,n = (H_E,n / H_E,0) / prod_j (H_F,e_j / H_F,0)^n_j.
    const auto& flip = out.events[0].coefficient;
    for (auto& e : out.events) {
        for (std::size_t t = 0; t < out.indices.size(); ++t) {
            double ref = 1;
            for (int j = 0; j < m; ++j) for (int p = 0; p < out.indices[t][std::size_t(j)]; ++p) ref *= flip[unit[std::size_t(j)]] / flip[0];
            e.invariant.push_back(t ? (e.coefficient[t] / e.coefficient[0]) / ref : e.coefficient[0] / flip[0]);
        }
        if (order >= 2)
            for (int j = 0; j < m; ++j) {
                std::vector<int> two(std::size_t(m), 0); two[std::size_t(j)] = 2;
                const auto at = std::find(out.indices.begin(), out.indices.end(), two) - out.indices.begin();
                const double b = e.coefficient[unit[std::size_t(j)]];
                e.selfSecond.push_back(e.coefficient[std::size_t(at)] * e.coefficient[0] / (b * b));
            }
    }
    return out;
}

}  // namespace dynsyslab::core
