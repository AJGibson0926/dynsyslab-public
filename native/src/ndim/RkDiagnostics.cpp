// Interval enclosures of the hypotheses (B), (Z), (S) for an enclosed map (core/ndim/RkDiagnostics.hpp).
#include <dynsyslab/core/ndim/RkDiagnostics.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::ndim {
namespace {
using numerics::abs;
PolyBall deriv(const PolyBall& f, int k, double shrink) {
    auto r = f.domain().r;
    for (int j = 0; j < f.domain().nv; ++j) r[std::size_t(j)] *= shrink;
    return derivative(f, k, f.domain().with(r, f.domain().cap));
}
// Lower bound of |x| over an interval.
double minAbs(const Interval& x) { return (x.lo <= 0 && x.hi >= 0) ? 0.0 : std::min(std::abs(x.lo), std::abs(x.hi)); }
}  // namespace

LevelDiagnostics diagnose(const TriMap& F, const DiagnosticRegion& g) {
    LevelDiagnostics out;
    const PolyBall t11 = deriv(F.f1, 1, g.shrink), t12 = deriv(F.f1, 2, g.shrink), t21 = deriv(F.f3, 1, g.shrink), t22 = deriv(F.f3, 2, g.shrink);
    const PolyBall dx = deriv(F.f1, 0, g.shrink);
    out.derivativeBallErr = std::max({t11.err, t12.err, t21.err, t22.err});
    out.ePolydisc = std::max(numerics::roundUp(t11.norm() + t12.norm()), numerics::roundUp(t21.norm() + t22.norm()));
    out.minAbsT11 = 1e300; out.maxAbsT11 = 0; out.t11NonZero = true;
    const double zlo = -g.zb, zhi = g.zb;
    const Interval Z(zlo, zhi);
    for (int i = 0; i < g.boxes; ++i)
        for (int j = 0; j < g.boxes; ++j) {
            const Interval X(g.xlo + (g.xhi - g.xlo) * i / g.boxes, g.xlo + (g.xhi - g.xlo) * (i + 1) / g.boxes);
            const Interval Y(g.ylo + (g.yhi - g.ylo) * j / g.boxes, g.ylo + (g.yhi - g.ylo) * (j + 1) / g.boxes);
            const std::array<Interval, kMaxVars> p{X, Y, Z, Interval(0)};
            const Interval a = evaluate(t11, p), b = evaluate(t12, p), c = evaluate(t21, p), d = evaluate(t22, p);
            out.maxAbsT11 = std::max(out.maxAbsT11, abs(a).hi);
            out.eReal = std::max({out.eReal, abs(a).hi + abs(b).hi, abs(c).hi + abs(d).hi});
            const double lo = minAbs(a);
            out.minAbsT11 = std::min(out.minAbsT11, lo);
            if (lo == 0) { out.t11NonZero = false; continue; }
            const Interval beta = b / a, gamma = c / a, q22 = d / a;
            out.supBeta = std::max(out.supBeta, abs(beta).hi);
            out.supGamma = std::max(out.supGamma, abs(gamma).hi);
            out.supKappaBound = std::max(out.supKappaBound, numerics::roundUp(abs(q22).hi + abs(beta).hi * abs(gamma).hi));
        }
    const std::array<Interval, kMaxVars> pz{Interval(0), Interval(0), Interval(0), Interval(0)};
    const auto atX = [&](double lo, double hi) {
        std::array<Interval, kMaxVars> p = pz;
        p[0] = Interval(lo, hi);
        return evaluate(dx, p);
    };
    const Interval nu = atX(g.nuLo, g.nuHi), mu = atX(g.muLo, g.muHi);
    out.nu = minAbs(nu);
    out.muMinus = 1 / std::max(abs(mu).hi, 1e-300);
    return out;
}

}  // namespace dynsyslab::core::ndim
