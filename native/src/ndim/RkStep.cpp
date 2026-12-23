// One renormalization step of 3-D Henon-like maps in rigorous ball arithmetic (core/ndim/RkStep.hpp; method and references
// there; docs/architecture/RK_ENCLOSURE.md).
#include <dynsyslab/core/ndim/RkStep.hpp>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace dynsyslab::core::ndim {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double addUp(double a, double b) { return roundUp(a + b); }
double mulUp(double a, double b) { return roundUp(a * b); }
using Q4 = std::array<PolyBall, kMaxVars>;
PolyBall at(const PolyBall& f, const PolyBall& a, const PolyBall& b, const PolyBall& c, bool check = true) {
    return compose(f, Q4{a, b, c, a}, check);
}
std::array<int, kMaxVars> lowerCaps(const std::array<int, kMaxVars>& cap, int bound) {
    std::array<int, kMaxVars> r = cap;
    for (auto& c : r) c = std::min(c, bound);
    return r;
}
// Same function on the same polydisc with other caps (terms beyond the new caps go into err).
PolyBall withCaps(const PolyBall& a, std::array<int, kMaxVars> caps, int total) { return rebase(a, a.domain().with(a.domain().r, caps, total)); }

struct Branch { PolyBall xi; double Y{}, Z0{}, M2{}, r{}; };

// The decreasing branch of f1(xi, y, z) = u: float Newton at low degree, then at full degree, then the radii-polynomial test.
Branch solveBranch(const PolyBall& F1, const PolyBall& u, const PolyBall& y, const PolyBall& z, double start) {
    const PolyDomain& Dq = u.domain();
    const PolyDomain& Df = F1.domain();
    const auto scalarXi = [&]() {
        double x = start;
        const double u0 = u.coefficient(0), y0 = y.coefficient(0), z0 = z.coefficient(0);
        for (int i = 0; i < 200; ++i) {
            const double dx = (evaluateFloat(F1, x, y0, z0) - u0) / evaluateFloat(F1, x, y0, z0, 0);
            x -= dx;
            if (std::abs(dx) < 1e-15) break;
        }
        return x;
    };
    const auto iterate = [&](const PolyBall& f1, const PolyBall& uu, const PolyBall& yy, const PolyBall& zz, PolyBall xi, int maxIt) {
        PolyDomain dd = f1.domain();
        auto rr = dd.r; rr[0] *= 0.99;
        const PolyBall fx = derivative(f1, 0, dd.with(rr, dd.cap));
        for (int it = 0; it < maxIt; ++it) {
            const PolyBall H = polynomialPart(at(f1, xi, yy, zz, false) - uu);
            const PolyBall inv = approximateInverse(at(fx, xi, yy, zz, false));
            const PolyBall upd = polynomialPart(inv * H);
            double mx = 0;
            for (std::size_t i = 0; i < upd.size(); ++i) mx = std::max(mx, std::abs(upd.coefficient(i)));
            xi = polynomialPart(xi - upd);
            if (std::getenv("RK_DEBUG")) std::fprintf(stderr, "  newton it %d: max update coefficient %.3e  ||H||=%.3e\n", it, mx, H.norm());
            if (mx < 1e-15) break;
        }
        return xi;
    };
    // low-degree float Newton
    const auto lowCap = lowerCaps(Dq.cap, 10);
    const PolyDomain Dlow = Dq.with(Dq.r, lowCap, std::min(Dq.total, 10));
    PolyBall xi = PolyBall::constant(Dlow, Interval(scalarXi()));
    xi.err = 0;
    xi = iterate(withCaps(F1, lowerCaps(Df.cap, 10), std::min(Df.total, 10)), rebase(u, Dlow), rebase(y, Dlow), rebase(z, Dlow), xi, 14);
    xi = rebase(xi, Dq);
    xi = iterate(F1, u, y, z, xi, 4);
    // radii polynomial
    const double nxi = xi.norm(), rx = Df.r[0];
    const double rd = std::min(0.9999 * rx, up(nxi - 0 + 0.05));
    if (!(nxi < rd)) throw std::domain_error("solveBranch: the branch leaves the domain of f1 (no room for the derivative)");
    auto r1 = Df.r, r2 = Df.r;
    r1[0] = 0.5 * (rd + rx); r2[0] = rd;
    const PolyBall Fxm = derivative(F1, 0, Df.with(r1, Df.cap));
    const PolyBall Fxx = derivative(Fxm, 0, Df.with(r2, Df.cap));
    const PolyBall Fx = rebase(Fxm, Df.with(r2, Df.cap));
    Branch b;
    const PolyBall H = at(F1, xi, y, z) - u;
    const PolyBall Fx0 = at(Fx, xi, y, z);
    const PolyBall A = approximateInverse(Fx0);
    b.Y = (A * H).norm();
    if (std::getenv("RK_DEBUG")) std::fprintf(stderr, "  H: poly %.3e err %.3e | Fx0 norm %.3e err %.3e | A norm %.3e err %.3e | xi norm %.3e err %.3e\n", H.polyNorm(), H.err, Fx0.norm(), Fx0.err, A.norm(), A.err, xi.norm(), xi.err);
    b.Z0 = (PolyBall::constant(Dq, Interval(1)) - A * Fx0).norm();
    if (!(b.Z0 < 1)) throw std::domain_error("solveBranch: the approximate inverse of f1_x does not contract");
    b.r = up(2 * b.Y / roundDown(1 - b.Z0));
    if (!(addUp(nxi, b.r) <= rd)) throw std::domain_error("solveBranch: the Newton ball leaves the derivative domain");
    b.M2 = at(Fxx, widened(xi, b.r), y, z).norm();
    const double aN = A.norm(), aM = mulUp(aN, b.M2);
    const double self = addUp(addUp(b.Y, mulUp(b.Z0, b.r)), mulUp(0.5 * aM, mulUp(b.r, b.r)));
    if (!(self <= b.r) || !(addUp(b.Z0, mulUp(aM, b.r)) < 1)) throw std::domain_error("solveBranch: the Newton-Kantorovich test failed");
    b.xi = widened(xi, b.r);
    return b;
}

struct GOut { PolyBall g1, g3; Branch br; };
GOut gPipeline(const TriMap& F, const PolyBall& u, const PolyBall& y, const PolyBall& z, double start, bool needG1) {
    GOut o;
    o.br = solveBranch(F.f1, u, y, z, start);
    const PolyBall d0 = at(F.f3, o.br.xi, y, z);
    const PolyBall a = at(F.f1, u, o.br.xi, d0);
    o.g3 = at(F.f3, u, o.br.xi, d0);
    if (needG1) o.g1 = at(F.f1, a, u, o.g3);
    return o;
}
// phi as a function of one variable (which = 0 or 1): G3(t + s x_which, t, c) on a thin polydisc, then embedded in D.
PolyBall phiOf(const TriMap& F, const StepNormalization& n, const PolyDomain& D, int which, double start) {
    std::array<int, kMaxVars> caps{};
    caps[std::size_t(which)] = D.cap[std::size_t(which)];
    const PolyDomain Dt = D.with(D.r, caps);
    const PolyBall u = PolyBall::variable(Dt, which, Interval(n.t), Interval(n.sigma));
    const GOut g = gPipeline(F, u, PolyBall::constant(Dt, Interval(n.t)), PolyBall::constant(Dt, Interval(n.c)), start, false);
    return rebase(g.g3, D);
}
}  // namespace

TriMap familyMap(const FamilyCoefficients& p, const PolyDomain& d) {
    const PolyBall x = PolyBall::variable(d, 0, Interval(0), Interval(1)), y = PolyBall::variable(d, 1, Interval(0), Interval(1)),
                   z = PolyBall::variable(d, 2, Interval(0), Interval(1));
    TriMap F;
    F.f1 = (PolyBall::constant(d, Interval(1)) - p.a * (x * x)) + p.b1 * y + p.c * z + p.q * (x * z);
    F.f3 = p.k * z + p.d * y + p.s * (x * x);
    return F;
}

StepResult renormalize(const TriMap& F, const PolyDomain& out, double xiStart) {
    StepResult R;
    const StepNormalization n = normalizationOf(F, xiStart);
    const Interval t(n.t), s(n.sigma);
    const PolyBall u = PolyBall::variable(out, 0, t, s), yy = PolyBall::variable(out, 1, t, s);
    const PolyBall phi0 = phiOf(F, n, out, 0, xiStart), phi1 = phiOf(F, n, out, 1, xiStart);
    const PolyBall zz = PolyBall::variable(out, 2, Interval(0), s) + phi1;
    const GOut G = gPipeline(F, u, yy, zz, xiStart, true);
    const Interval inv = Interval(1) / s;
    R.map.f1 = inv * (G.g1 - t);
    R.map.f3 = inv * (G.g3 - phi0);
    R.report.n = n;
    R.report.branchY = G.br.Y; R.report.branchZ = G.br.Z0; R.report.branchRadius = G.br.r;
    R.report.compositionErr = std::max(R.map.f1.err, R.map.f3.err);
    return R;
}

std::array<Interval, 2> normalizationDefect(const TriMap& F) {
    const std::array<Interval, kMaxVars> pt{Interval(0), Interval(0), Interval(0), Interval(0)};
    return {evaluate(F.f1, pt) - Interval(1), evaluateDerivative(F.f1, pt, 0, 1)};
}

}  // namespace dynsyslab::core::ndim
