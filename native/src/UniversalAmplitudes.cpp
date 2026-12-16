// Universal amplitude ratios from the renormalization operator (UniversalAmplitudes.hpp).
#include <dynsyslab/core/UniversalAmplitudes.hpp>

#include <dynsyslab/core/RenormalizationModes.hpp>
#include "RenormalizationSeries.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using namespace renormalization_series;
constexpr int kOrder = 7;    // of W^u and of the carried directions, in u
constexpr int kPull = 9;     // points of W^u are computed at u / delta^kPull and renormalized kPull times

struct Series { std::array<D, kOrder + 1> c{}; };   // in u
Series operator+(Series a, const Series& b) { for (int i = 0; i <= kOrder; ++i) a.c[i] += b.c[i]; return a; }
Series operator*(const Series& a, const Series& b) {
    Series r;
    for (int i = 0; i <= kOrder; ++i) for (int j = 0; i + j <= kOrder; ++j) r.c[i + j] += a.c[i] * b.c[j];
    return r;
}
Series negative(Series a) { for (auto& x : a.c) x = -x; return a; }
Series inverse(const Series& a) {
    Series r;
    r.c[0] = D(1) / a.c[0];
    for (int n = 1; n <= kOrder; ++n) {
        D s(0);
        for (int k = 1; k <= n; ++k) s += a.c[k] * r.c[n - k];
        r.c[n] = -s / a.c[0];
    }
    return r;
}
D fixedPoint(const Map<D>& f) { return renormalization_series::fixedPoint(f, D(0.55)); }

struct Event { const char* name; double low, high; std::function<D(const Map<D>&)> phi; };   // bracket of u on W^u
}  // namespace

UniversalAmplitudes universalAmplitudes(std::size_t terms, std::size_t modes) {
    if (terms < 12 || terms > 40) throw std::invalid_argument("universal amplitudes: terms must lie in 12..40");
    if (modes < 1 || modes > 5) throw std::invalid_argument("universal amplitudes: modes must lie in 1..5");
    const auto g = feigenbaumFixedPoint(terms);
    UniversalAmplitudes out;
    const auto A = linearization(g);
    out.alpha = (D(1) / value(g, D(1))).toDouble();
    std::vector<D> unstable;
    const D delta = eigenpair(A, 4.6692, unstable);
    out.delta = delta.toDouble();
    const D sign = unstable[0];
    for (auto& x : unstable) x = x / sign;

    Map<Series> f(terms + 1);   // W^u: the coefficients of u^p solve (DR - delta^p) f_p = -(terms of lower order)
    for (std::size_t i = 0; i <= terms; ++i) f[i].c[0] = g[i];
    for (std::size_t i = 0; i < terms; ++i) f[i + 1].c[1] = unstable[i];
    D rate = delta;
    for (int p = 2; p <= kOrder; ++p) {
        rate *= delta;
        const auto r = renormalize(f);
        std::vector<D> b(terms);
        for (std::size_t i = 0; i < terms; ++i) b[i] = -r[i + 1].c[p];
        const auto w = solve(shifted(A, rate), b);
        for (std::size_t i = 0; i < terms; ++i) f[i + 1].c[p] = w[i];
    }
    D pull(1);
    for (int i = 0; i < kPull; ++i) pull *= delta;
    const auto at = [&](const Map<Series>& q, D u) {
        const D z = u / pull;
        Map<D> r(terms + 1);
        for (std::size_t i = 0; i <= terms; ++i) { D s = q[i].c[kOrder]; for (int k = kOrder; k-- > 0;) s = s * z + q[i].c[k]; r[i] = s; }
        return r;
    };
    const auto manifold = [&](D u) { auto q = at(f, u); for (int i = 0; i < kPull; ++i) q = renormalize(q); return q; };

    const std::vector<Event> events{
        {"flip", 0.85, 0.92, [](const Map<D>& q) { return slope(q, fixedPoint(q)) + D(1); }},
        {"superstable", 0.49, 0.56, [](const Map<D>& q) { return critical(q, 2); }},
        {"merge", -0.19, -0.14, [](const Map<D>& q) { return critical(q, 3) - fixedPoint(q); }},
        {"window_3", -0.45, -0.39, [](const Map<D>& q) { return critical(q, 3); }},
        {"full_chaos", -0.80, -0.75, [](const Map<D>& q) { return critical(q, 3) - critical(q, 2); }}};
    std::vector<D> position;
    for (const auto& e : events) {
        D x(e.low), y(e.high), p = e.phi(manifold(x));
        for (int it = 0; it < 60; ++it) {   // secant
            const D q = e.phi(manifold(y));
            if (q.hi == p.hi && q.lo == p.lo) break;
            const D z = y - q * (y - x) / (q - p);
            x = y; p = q; y = z;
            if (std::abs((y - x).hi) < 1e-27) break;
        }
        if (!(y.hi > e.low && y.hi < e.high)) throw std::runtime_error(std::string("universal amplitudes: no crossing for ") + e.name);
        position.push_back(y);
        out.events.push_back({e.name, y.toDouble(), {}});
    }
    out.rho = (-(position[2] / position[0]) * delta).toDouble();

    const auto spectrum = renormalizationModes();
    for (const auto& mode : spectrum.modes) {
        if (out.eigenvalues.size() >= modes || std::abs(mode.eigenvalue) < 1e-2) break;
        if (mode.eigenvalue > 1) continue;
        std::vector<D> v;
        const D lambda = eigenpair(A, mode.eigenvalue, v);
        Map<Series> w(terms + 1);
        for (std::size_t i = 0; i < terms; ++i) w[i + 1].c[0] = v[i];
        D mu = lambda;
        for (int p = 1; p <= kOrder; ++p) {
            mu *= delta;
            Map<Dual<Series>> q(terms + 1);
            for (std::size_t i = 0; i <= terms; ++i) { q[i].v = f[i]; q[i].e = w[i]; }
            const auto r = renormalize(q);
            std::vector<D> b(terms);
            for (std::size_t i = 0; i < terms; ++i) b[i] = -r[i + 1].e.c[p];
            const auto z = solve(shifted(A, mu), b);
            for (std::size_t i = 0; i < terms; ++i) w[i + 1].c[p] = z[i];
        }
        double largest = 0;
        for (std::size_t e = 0; e < events.size(); ++e) {
            const D u = position[e];
            const auto base = at(f, u), carried = at(w, u);
            Map<Dual<D>> q(terms + 1);
            for (std::size_t i = 0; i <= terms; ++i) q[i] = {base[i], carried[i]};
            for (int i = 0; i < kPull; ++i) { q = renormalize(q); for (auto& c : q) c.e = c.e / lambda; }
            const D h(1e-11);   // central differences: relative error ~1e-21
            Map<D> plus(terms + 1), minus(terms + 1);
            for (std::size_t i = 0; i <= terms; ++i) { plus[i] = q[i].v + h * q[i].e; minus[i] = q[i].v - h * q[i].e; }
            const D across = events[e].phi(plus) - events[e].phi(minus);
            const D along = events[e].phi(manifold(u + h)) - events[e].phi(manifold(u - h));
            const double b = (-across / (u * along)).toDouble();
            out.events[e].amplitude.push_back(b);
            largest = std::max(largest, std::abs(b));
        }
        out.eigenvalues.push_back(lambda.toDouble());
        out.nontrivial.push_back(largest > 1e-6);
    }
    return out;
}

}  // namespace dynsyslab::core
