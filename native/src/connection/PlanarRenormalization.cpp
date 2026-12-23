// Planar period-doubling renormalization of Hénon-like recurrences in bivariate ball arithmetic, and its derivative
// (core/connection/PlanarRenormalization.hpp; references there; docs/architecture/GLOBAL_CONNECTION.md).
#include <dynsyslab/core/connection/PlanarRenormalization.hpp>

#include "../certify/BallSeries.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double mulUp(double a, double b) { return roundUp(a * b); }

BiBall noError(BiBall a) { a.err = 0; return a; }
BiBall cmp(const BiBall& f, const BiBall& a, const BiBall& b, bool rigorous, int dx = 0, int dy = 0) {
    return rigorous ? compose(f, a, b, dx, dy) : composeFloat(f, noError(a), noError(b), dx, dy);
}

// Scalar Newton for the root of g(tau) = sum_j c_j tau^j near 0.
double polynomialRoot(const std::vector<double>& c) {
    double tau = 0;
    for (int k = 0; k < 60; ++k) {
        double g = 0, d = 0;
        for (std::size_t j = c.size(); j-- > 0;) { d = d * tau + g; g = g * tau + c[j]; }
        if (d == 0) break;
        const double step = g / d;
        tau -= step;
        if (std::abs(step) < 1e-18) break;
    }
    return tau;
}
}  // namespace

Normalization normalization(const BiBall& phi, const PlanarSettings& s, bool rigorous, double tGuess) {
    const Bidisc E{0, 0, s.normRadius, s.normRadius};
    const int nE = s.normDegree;
    const BiBall alpha = BiBall::affine(nE, E, 0, Interval(0), Interval(1));
    const BiBall tau = BiBall::affine(nE, E, 1, Interval(0), Interval(1));
    double t0 = tGuess, xiC = s.xiStart;
    BiBall xiF, G;
    for (int k = 0; k < 12; ++k) {
        const BiBall u = alpha + tau + Interval(t0), y = tau + Interval(t0);
        xiF = solveFirstArgumentFloat(phi, noError(u), noError(y), xiC);
        const BiBall x1 = composeFloat(phi, noError(u), xiF);
        G = composeFloat(phi, x1, noError(u));
        std::vector<double> g(std::size_t(nE), 0.0);
        for (int j = 0; j + 1 <= nE; ++j) g[std::size_t(j)] = G.coefficient(1, j);
        const double step = polynomialRoot(g);
        if (!std::isfinite(step) || std::abs(step) > 1) throw std::domain_error("planar normalization: no critical point near t");
        t0 += step;
        xiC = xiF.coefficient(0, 0);
        if (std::abs(step) < 1e-16 * (1 + std::abs(t0))) break;
        if (k == 11 && std::abs(step) > 1e-12) throw std::domain_error("planar normalization: Newton for t did not converge");
    }
    Normalization n;
    n.xiCentre = xiC;
    if (!rigorous) {
        const BiBall u = alpha + tau + Interval(t0), y = tau + Interval(t0);
        xiF = solveFirstArgumentFloat(phi, noError(u), noError(y), xiC);
        G = composeFloat(phi, composeFloat(phi, noError(u), xiF), noError(u));
        n.t = Interval(t0);
        n.sigma = Interval(G.coefficient(0, 0) - t0);
        return n;
    }
    const BiBall u = alpha + tau + Interval(t0), y = tau + Interval(t0);
    const auto xi = solveFirstArgument(phi, u, y, solveFirstArgumentFloat(phi, noError(u), noError(y), xiC));
    G = compose(phi, compose(phi, u, xi.xi), u);
    // g(tau) = d/dalpha G(0, tau) = sum_j (G_1j + e_1j) tau^j with sum_j |e_1j| r^j <= err / r_alpha.
    const double eg = up(G.err / roundDown(s.normRadius));
    const Interval g0 = G.enclosure(1, 0);
    for (double delta = std::max(1e-15, up(4 * g0.mag())); delta < 0.25 * s.normRadius; delta *= 8) {
        const Interval T(-delta, delta);
        Interval d(0);
        for (int j = nE - 1; j >= 1; --j) d = d * T + Interval(G.coefficient(1, j)) * Interval(double(j));
        const double ed = up(mulUp(eg, certify::binomialSup(1, up(delta / s.normRadius))) / roundDown(s.normRadius));
        d = d + Interval(-ed, ed);
        if (d.lo <= 0 && d.hi >= 0) break;
        const Interval N = Interval(0) - g0 / d;
        if (!(T.lo < N.lo && N.hi < T.hi)) continue;
        Interval v(0);   // G(0, tau) on N, the ball part bounded by err
        for (int j = nE; j >= 0; --j) v = v * N + Interval(G.coefficient(0, j));
        v = v + Interval(-G.err, G.err);
        n.t = Interval(t0) + N;
        n.sigma = v - n.t;
        return n;
    }
    throw std::domain_error("planar normalization: the interval Newton test for t failed (g(0) = " + std::to_string(g0.mag()) +
                            ", ball " + std::to_string(G.err) + ", xi r " + std::to_string(xi.r) + ")");
}

namespace {
Renormalized rescaled(const BiBall& phi, const PlanarSettings& s, const Normalization& n, bool rigorous);
}  // namespace

// With an interval normalization the rescaled map is computed at the midpoint (t_m, s_m) and widened by the mean value
// bound ||dR/dt|| |t - t_m| + ||dR/ds|| |s - s_m| over the box; the inner maps are kept from the box computation (they
// enclose those of every (t, s) in it). Composing through interval inner maps instead would multiply their widths by the
// l1 derivative norms of phi.
Renormalized renormalizeWith(const BiBall& phi, const PlanarSettings& s, const Normalization& n, bool rigorous) {
    Renormalized box = rescaled(phi, s, n, rigorous);
    const double rt = up(std::max(n.t.hi - n.t.mid(), n.t.mid() - n.t.lo)), rs = up(std::max(n.sigma.hi - n.sigma.mid(), n.sigma.mid() - n.sigma.lo));
    if (!rigorous || (rt == 0 && rs == 0)) return box;
    Normalization m = n;
    m.t = Interval(n.t.mid());
    m.sigma = Interval(n.sigma.mid());
    const Renormalized mid = rescaled(phi, s, m, true);
    const RenormalizationDerivative D(phi, box);
    const auto [na, nb] = D.parameterNorms();
    const BiBall sharp = widened(mid.phi, up(up(na * rt) + up(nb * rs)));
    if (sharp.err < box.phi.err) box.phi = sharp;
    return box;
}

namespace {
Renormalized rescaled(const BiBall& phi, const PlanarSettings& s, const Normalization& n, bool rigorous) {
    Renormalized r;
    r.n = n;
    const Bidisc& D = s.domain;
    const Interval t = r.n.t, sg = r.n.sigma;
    r.u = BiBall::affine(s.degree, D, 0, t + sg * Interval(D.cx), sg);
    r.y = BiBall::affine(s.degree, D, 1, t + sg * Interval(D.cy), sg);
    const BiBall xiF = solveFirstArgumentFloat(phi, noError(r.u), noError(r.y), r.n.xiCentre);
    if (rigorous) {
        const auto sol = solveFirstArgument(phi, r.u, r.y, xiF);
        r.xi = sol.xi; r.xiY = sol.Y; r.xiZ = sol.Z; r.xiR = sol.r;
    } else {
        r.xi = xiF;
    }
    r.x1 = cmp(phi, r.u, r.xi, rigorous);
    r.G = cmp(phi, r.x1, r.u, rigorous);
    const Interval inv = Interval(1) / sg;
    r.phi = inv * (r.G + (Interval(0) - t));
    if (!rigorous) r.phi.err = 0;
    return r;
}
}  // namespace

Renormalized renormalize(const BiBall& phi, const PlanarSettings& s, bool rigorous, double tGuess) {
    return renormalizeWith(phi, s, normalization(phi, s, rigorous, tGuess), rigorous);
}

Renormalized renormalizeBall(const BiBall& phi0in, double radius, const PlanarSettings& s, double tGuess) {
    BiBall phi0 = phi0in;
    phi0.err = 0;
    const Normalization n0 = normalization(phi0, s, true, tGuess);
    const BiBall B = widened(phi0, radius);
    const Renormalized crude = renormalize(B, s, true, n0.t.mid());
    if (radius == 0) return crude;
    const RenormalizationDerivative D(B, crude);
    const auto [lt, ls] = D.normalizationBounds();
    Normalization n = n0;
    const double et = up(lt * radius), es = up(ls * radius);
    n.t = Interval(n0.t.lo - et, n0.t.hi + et);
    n.sigma = Interval(n0.sigma.lo - es, n0.sigma.hi + es);
    n.t = numerics::intersect(n.t, crude.n.t);
    n.sigma = numerics::intersect(n.sigma, crude.n.sigma);
    return renormalizeWith(B, s, n, true);
}

RenormalizationDerivative::RenormalizationDerivative(const BiBall& phi, const Renormalized& r, bool rigorous) : phi_(phi), r_(r) {
    const auto compose = [rigorous](const BiBall& f, const BiBall& a, const BiBall& b, int dx, int dy) { return cmp(f, a, b, rigorous, dx, dy); };
    const Bidisc D = r.u.domain();
    const int n = r.u.degree();
    X_ = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1));
    Y_ = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
    const BiBall fxXiY = compose(phi, r.xi, r.y, 1, 0);
    fyXiY_ = compose(phi, r.xi, r.y, 0, 1);
    fxUXi_ = compose(phi, r.u, r.xi, 1, 0);
    fyUXi_ = compose(phi, r.u, r.xi, 0, 1);
    fxX1U_ = compose(phi, r.x1, r.u, 1, 0);
    fyX1U_ = compose(phi, r.x1, r.u, 0, 1);
    inv_ = rigorous ? reciprocal(fxXiY) : noError(reciprocal(noError(fxXiY)));
    const BiBall one = BiBall::constant(n, D, Interval(1));
    const Interval is = Interval(1) / r.n.sigma;
    // t' = 1: u' = y' = 1.  s' = 1: u' = X, y' = Y.
    const BiBall xiA = inv_ * (one - fyXiY_);
    const BiBall xiB = inv_ * (X_ - fyXiY_ * Y_);
    const BiBall x1A = fxUXi_ + fyUXi_ * xiA, x1B = fxUXi_ * X_ + fyUXi_ * xiB;
    const BiBall GA = fxX1U_ * x1A + fyX1U_, GB = fxX1U_ * x1B + fyX1U_ * X_;
    A_ = is * (GA - one);
    B_ = is * (GB - r.phi);
    const auto ratio = [&](const BiBall& q1, const BiBall& q2) {
        const auto& d = phi.domain();
        return std::max(up((q1 + Interval(-d.cx)).norm() / roundDown(d.rx)), up((q2 + Interval(-d.cy)).norm() / roundDown(d.ry)));
    };
    theta_ = std::max({ratio(r.xi, r.y), ratio(r.u, r.xi), ratio(r.x1, r.u)});
    if (!rigorous) for (BiBall* b : {&inv_, &fyXiY_, &fxUXi_, &fyUXi_, &fxX1U_, &fyX1U_, &A_, &B_}) b->err = 0;
}

BiBall RenormalizationDerivative::finish(const BiBall& hXiY, const BiBall& hUXi, const BiBall& hX1U, Interval* tpOut, Interval* spOut) const {
    const Interval is = Interval(1) / r_.n.sigma;
    const BiBall xiP = -(inv_ * hXiY);
    const BiBall x1P = hUXi + fyUXi_ * xiP;
    const BiBall P = is * (hX1U + fxX1U_ * x1P);
    // (t', s') from P + t' A + s' B vanishing with its X-derivative at (0, 0).
    const Interval z(0);
    const Interval P0 = evaluate(P, z, z), P1 = evaluateDx(P, z, z);
    const Interval A0 = evaluate(A_, z, z), A1 = evaluateDx(A_, z, z);
    const Interval B0 = evaluate(B_, z, z), B1 = evaluateDx(B_, z, z);
    const Interval det = A0 * B1 - B0 * A1;
    const Interval tp = (B0 * P1 - P0 * B1) / det;
    const Interval sp = (A1 * P0 - A0 * P1) / det;
    if (tpOut) *tpOut = tp;
    if (spOut) *spOut = sp;
    return P + tp * A_ + sp * B_;
}

BiBall RenormalizationDerivative::apply(const BiBall& h) const {
    return finish(compose(h, r_.xi, r_.y), compose(h, r_.u, r_.xi), compose(h, r_.x1, r_.u));
}

const BiBall& RenormalizationDerivative::power(int which, int k) const {
    auto& p = pow_[which];
    if (p.empty()) {
        const auto& d = phi_.domain();
        const BiBall* base[6] = {&r_.xi, &r_.y, &r_.u, &r_.xi, &r_.x1, &r_.u};
        const double c = which % 2 == 0 ? d.cx : d.cy;
        p.push_back(BiBall::constant(r_.u.degree(), r_.u.domain(), Interval(1)));
        p.push_back(withDegree(*base[which], r_.u.degree()) + Interval(-c));
    }
    while (int(p.size()) <= k) p.push_back(p.back() * p[1]);
    return p[std::size_t(k)];
}

BiBall RenormalizationDerivative::applyMonomial(int i, int j, Interval* tp, Interval* sp) const {
    return finish(power(0, i) * power(1, j), power(2, i) * power(3, j), power(4, i) * power(5, j), tp, sp);
}

std::string RenormalizationDerivative::errorReport(int i, int j) const {
    const auto sci = [](double x) { char b[32]; std::snprintf(b, sizeof b, "%.2e", x); return std::string(b); };
    const auto e = [&](const char* name, const BiBall& b) { return std::string(name) + " " + sci(b.err) + " (" + sci(b.norm()) + ") "; };
    std::string out = e("xi", r_.xi) + e("x1", r_.x1) + e("u", r_.u) + e("inv", inv_) + e("fyXiY", fyXiY_) + e("fxUXi", fxUXi_) +
                      e("fyUXi", fyUXi_) + e("fxX1U", fxX1U_) + e("fyX1U", fyX1U_) + e("A", A_) + e("B", B_);
    const BiBall h1 = power(0, i) * power(1, j), h2 = power(2, i) * power(3, j), h3 = power(4, i) * power(5, j);
    out += e("h(xi,y)", h1) + e("h(u,xi)", h2) + e("h(x1,u)", h3);
    const Interval is = Interval(1) / r_.n.sigma;
    const BiBall xiP = -(inv_ * h1);
    const BiBall x1P = h2 + fyUXi_ * xiP;
    const BiBall P = is * (h3 + fxX1U_ * x1P);
    out += e("xiP", xiP) + e("x1P", x1P) + e("P", P);
    Interval tp, sp;
    const BiBall col = finish(h1, h2, h3, &tp, &sp);
    out += "t' " + sci(tp.mid()) + " +- " + sci(0.5 * (tp.hi - tp.lo)) + " s' " + sci(sp.mid()) + " +- " + sci(0.5 * (sp.hi - sp.lo)) + " " +
           e("column", col);
    return out;
}

std::vector<double> RenormalizationDerivative::ratios() const {
    const auto& d = phi_.domain();
    const BiBall* q[6] = {&r_.xi, &r_.y, &r_.u, &r_.xi, &r_.x1, &r_.u};
    std::vector<double> out;
    for (int k = 0; k < 6; ++k) out.push_back((*q[k] + Interval(k % 2 == 0 ? -d.cx : -d.cy)).norm() / (k % 2 == 0 ? d.rx : d.ry));
    return out;
}

std::pair<double, double> RenormalizationDerivative::normalizationBounds() const {
    BiBall z(r_.u.degree(), r_.u.domain());
    z.err = 1;   // ||h o q|| <= ||h|| <= 1 for every inner map q inside phi's bidisc
    Interval tp, sp;
    (void)finish(z, z, z, &tp, &sp);
    return {tp.mag(), sp.mag()};
}

BiBall RenormalizationDerivative::applyTail(int N, Interval* tp, Interval* sp) const {
    if (!(theta_ < 1)) throw std::domain_error("planar renormalization: inner maps not strictly inside the bidisc");
    double b = 1;
    for (int k = 0; k <= N; ++k) b = mulUp(b, theta_);
    BiBall z(r_.u.degree(), r_.u.domain());
    z.err = b;
    return finish(z, z, z, tp, sp);
}

}  // namespace dynsyslab::core::connection
