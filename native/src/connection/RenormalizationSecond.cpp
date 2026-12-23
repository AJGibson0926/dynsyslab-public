// D^2 R(phi)[v, h] in rigorous ball arithmetic (core/connection/RenormalizationSecond.hpp; formula and references there).
#include <dynsyslab/core/connection/RenormalizationSecond.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::connection {
namespace {
using numerics::roundDown;
using numerics::roundUp;
double up(double x) { return roundUp(x); }
double mulUp(double a, double b) { return roundUp(a * b); }
}  // namespace

RenormalizationSecondDerivative::RenormalizationSecondDerivative(const BiBall& phi, const Renormalized& r, const BiBall& v)
    : phi_(phi), v_(v), r_(r), D_(phi, r) {
    const Bidisc D = r.u.domain();
    const int n = r.u.degree();
    X_ = BiBall::affine(n, D, 0, Interval(D.cx), Interval(1));
    Y_ = BiBall::affine(n, D, 1, Interval(D.cy), Interval(1));
    one_ = BiBall::constant(n, D, Interval(1));
    const BiBall* p[3][2] = {{&r.xi, &r.y}, {&r.u, &r.xi}, {&r.x1, &r.u}};
    for (int k = 0; k < 3; ++k) {
        pxx_[k] = compose(phi, *p[k][0], *p[k][1], 2, 0);
        pxy_[k] = compose(phi, *p[k][0], *p[k][1], 1, 1);
        pyy_[k] = compose(phi, *p[k][0], *p[k][1], 0, 2);
        vq_[k] = compose(v, *p[k][0], *p[k][1]);
        vx_[k] = compose(v, *p[k][0], *p[k][1], 1, 0);
        vy_[k] = compose(v, *p[k][0], *p[k][1], 0, 1);
    }
    const BiBall a1 = compose(phi, r.xi, r.y, 1, 0);
    a2_ = compose(phi, r.xi, r.y, 0, 1);
    b1_ = compose(phi, r.u, r.xi, 1, 0);
    b2_ = compose(phi, r.u, r.xi, 0, 1);
    c1_ = compose(phi, r.x1, r.u, 1, 0);
    c2_ = compose(phi, r.x1, r.u, 0, 1);
    inv_ = reciprocal(a1);
    inv2_ = inv_ * inv_;
    is_ = Interval(1) / r.n.sigma;
    oneMinusA2_ = one_ - a2_;
    xMinusA2Y_ = X_ - a2_ * Y_;
    xiA_ = inv_ * oneMinusA2_;
    xiB_ = inv_ * xMinusA2Y_;
    x1A_ = b1_ + b2_ * xiA_;
    x1B_ = b1_ * X_ + b2_ * xiB_;
    GA_ = c1_ * x1A_ + c2_;
    GB_ = c1_ * x1B_ + c2_ * X_;
    A_ = is_ * (GA_ - one_);
    B_ = is_ * (GB_ - r.phi);
    xiP_ = -(inv_ * vq_[0]);
    x1P_ = vq_[1] + b2_ * xiP_;
    Pin_ = vq_[2] + c1_ * x1P_;
    const BiBall P = is_ * Pin_;
    const Interval z(0);
    A0_ = evaluate(A_, z, z); A1_ = evaluateDx(A_, z, z);
    B0_ = evaluate(B_, z, z); B1_ = evaluateDx(B_, z, z);
    det_ = A0_ * B1_ - B0_ * A1_;
    const Interval P0 = evaluate(P, z, z), P1 = evaluateDx(P, z, z);
    tp_ = (B0_ * P1 - P0 * B1_) / det_;
    sp_ = (A1_ * P0 - A0_ * P1) / det_;
    first_ = P + tp_ * A_ + sp_ * B_;
    theta_ = D_.theta();
}

BiBall RenormalizationSecondDerivative::second(const Direction& d) const {
    const BiBall uh = d.sh * X_ + d.th, yh = d.sh * Y_ + d.th;
    const BiBall xih = inv_ * (uh - d.h1 - a2_ * yh);
    const BiBall x1h = d.h2 + b1_ * uh + b2_ * xih;
    const BiBall a1h = d.hx1 + pxx_[0] * xih + pxy_[0] * yh;
    const BiBall a2h = d.hy1 + pxy_[0] * xih + pyy_[0] * yh;
    const BiBall b1h = d.hx2 + pxx_[1] * uh + pxy_[1] * xih;
    const BiBall b2h = d.hy2 + pxy_[1] * uh + pyy_[1] * xih;
    const BiBall c1h = d.hx3 + pxx_[2] * x1h + pxy_[2] * uh;
    const BiBall c2h = d.hy3 + pxy_[2] * x1h + pyy_[2] * uh;
    const BiBall invh = -(inv2_ * a1h);
    const Interval ish = Interval(0) - d.sh * is_ * is_;
    const BiBall xiAh = invh * oneMinusA2_ - inv_ * a2h;
    const BiBall xiBh = invh * xMinusA2Y_ - inv_ * (a2h * Y_);
    const BiBall x1Ah = b1h + b2h * xiA_ + b2_ * xiAh;
    const BiBall x1Bh = b1h * X_ + b2h * xiB_ + b2_ * xiBh;
    const BiBall GAh = c1h * x1A_ + c1_ * x1Ah + c2h;
    const BiBall GBh = c1h * x1B_ + c1_ * x1Bh + c2h * X_;
    const BiBall Ah = ish * (GA_ - one_) + is_ * GAh;
    const BiBall Bh = ish * (GB_ - r_.phi) + is_ * (GBh - d.Rh);
    const BiBall v1h = vx_[0] * xih + vy_[0] * yh;
    const BiBall v2h = vx_[1] * uh + vy_[1] * xih;
    const BiBall v3h = vx_[2] * x1h + vy_[2] * uh;
    const BiBall xiPh = -(invh * vq_[0] + inv_ * v1h);
    const BiBall x1Ph = v2h + b2h * xiP_ + b2_ * xiPh;
    const BiBall Ph = ish * Pin_ + is_ * (v3h + c1h * x1P_ + c1_ * x1Ph);
    const BiBall Q = Ph + tp_ * Ah + sp_ * Bh;
    const Interval z(0);
    const Interval Q0 = evaluate(Q, z, z), Q1 = evaluateDx(Q, z, z);
    const Interval tau = (B0_ * Q1 - Q0 * B1_) / det_;
    const Interval vs = (A1_ * Q0 - A0_ * Q1) / det_;
    return Q + tau * A_ + vs * B_;
}

const BiBall& RenormalizationSecondDerivative::power(int which, int k) const {
    auto& p = pow_[which];
    if (p.empty()) {
        const auto& d = phi_.domain();
        const BiBall* base[6] = {&r_.xi, &r_.y, &r_.u, &r_.xi, &r_.x1, &r_.u};
        const double c = which % 2 == 0 ? d.cx : d.cy;
        p.push_back(one_);
        p.push_back(withDegree(*base[which], r_.u.degree()) + Interval(-c));
    }
    while (int(p.size()) <= k) p.push_back(p.back() * p[1]);
    return p[std::size_t(k)];
}

BiBall RenormalizationSecondDerivative::applyMonomial(int i, int j) const {
    Direction d;
    BiBall* h[3] = {&d.h1, &d.h2, &d.h3};
    BiBall* hx[3] = {&d.hx1, &d.hx2, &d.hx3};
    BiBall* hy[3] = {&d.hy1, &d.hy2, &d.hy3};
    const BiBall zero(r_.u.degree(), r_.u.domain());
    for (int k = 0; k < 3; ++k) {
        const int a = 2 * k, b = 2 * k + 1;
        *h[k] = power(a, i) * power(b, j);
        *hx[k] = i > 0 ? Interval(double(i)) * (power(a, i - 1) * power(b, j)) : zero;
        *hy[k] = j > 0 ? Interval(double(j)) * (power(a, i) * power(b, j - 1)) : zero;
    }
    d.Rh = D_.applyMonomial(i, j, &d.th, &d.sh);
    return second(d);
}

BiBall RenormalizationSecondDerivative::applyTail(int N) const {
    if (!(theta_ < 1)) throw std::domain_error("second derivative: inner maps not strictly inside the bidisc");
    // ||h o q|| <= theta^(N+1); ||h_x o q|| <= sup_{k > N} k theta^(k-1) / r_x, decreasing in k once k ln(1/theta) >= 1.
    if (double(N + 1) * -std::log(theta_) < 1) throw std::domain_error("second derivative: tail degree too low for theta");
    double b = 1;
    for (int k = 0; k < N; ++k) b = mulUp(b, theta_);
    const auto& dom = phi_.domain();
    const double bx = up(mulUp(double(N + 1), b) / roundDown(dom.rx)), by = up(mulUp(double(N + 1), b) / roundDown(dom.ry));
    b = mulUp(b, theta_);
    Direction d;
    BiBall z(r_.u.degree(), r_.u.domain());
    z.err = b;
    d.h1 = d.h2 = d.h3 = z;
    z.err = bx;
    d.hx1 = d.hx2 = d.hx3 = z;
    z.err = by;
    d.hy1 = d.hy2 = d.hy3 = z;
    d.Rh = D_.applyTail(N, &d.th, &d.sh);
    return second(d);
}

BiBall RenormalizationSecondDerivative::applyGeneric() const {
    if (!(theta_ < 1)) throw std::domain_error("second derivative: inner maps not strictly inside the bidisc");
    // ||h o q|| <= ||h||; ||h_x o q|| <= sup_{k >= 1} k theta^(k-1) / r_x (decreasing once k ln(1/theta) >= 1).
    const int kmax = int(std::ceil(1 / -std::log(theta_))) + 1;
    double g = 1, p = 1;
    for (int k = 2; k <= kmax; ++k) { p = mulUp(p, theta_); g = std::max(g, mulUp(double(k), p)); }
    const auto& dom = phi_.domain();
    Direction d;
    BiBall z(r_.u.degree(), r_.u.domain());
    z.err = 1;
    d.h1 = d.h2 = d.h3 = z;
    z.err = up(g / roundDown(dom.rx));
    d.hx1 = d.hx2 = d.hx3 = z;
    z.err = up(g / roundDown(dom.ry));
    d.hy1 = d.hy2 = d.hy3 = z;
    d.Rh = D_.applyTail(-1, &d.th, &d.sh);
    return second(d);
}

double bilinearBound(const BiBall& phiBall, const Renormalized& r) {
    BiBall unit(r.u.degree(), phiBall.domain());
    unit.err = 1;
    return RenormalizationSecondDerivative(phiBall, r, unit).applyGeneric().norm();
}

double RenormalizationSecondDerivative::bound(int N) const {
    const BiBall shape(N, phi_.domain());
    double m = applyTail(N).norm();
    for (int i = 0; i <= N; ++i)
        for (int j = 0; i + j <= N; ++j) m = std::max(m, up(applyMonomial(i, j).norm() / shape.weightLow(i, j)));
    return m;
}

BiBall centredImage(const BiBall& phi0in, const PlanarSettings& s, double radius, const BiBall& v, double tGuess, double* bound) {
    BiBall phi0 = withDegree(phi0in, s.degree);
    phi0.err = 0;
    const Renormalized r0 = renormalize(phi0, s, true, tGuess);
    BiBall w = RenormalizationDerivative(phi0, r0).apply(v);
    double m = 0;
    if (radius > 0) {
        const Renormalized rb = renormalizeBall(phi0, radius, s, r0.n.t.mid());
        m = RenormalizationSecondDerivative(widened(phi0, radius), rb, v).bound(s.degree);
        w = widened(w, mulUp(radius, m));
    }
    if (bound) *bound = m;
    return w;
}

}  // namespace dynsyslab::core::connection
