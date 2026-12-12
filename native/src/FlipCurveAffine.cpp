// The augmented flip system over a damping box in first-order affine form (FlipCurveAffine.hpp).
//
// Each period-map jet is expanded at the curve's point for beta0 (a thin, degree-2 jet: the signed terms of the variational
// equations cancel there) and bounded over the box by the next derivative (a degree-3 jet over the box), the second-order
// mean-value form (Moore, Kearfott & Cloud 2009, sec. 6.2). The jets are the C^r-Lohner jets of OscillatorJets.hpp
// (Zgliczynski 2002; Wilczak & Zgliczynski 2011).
#include "FlipCurveAffine.hpp"

#include <stdexcept>

namespace dynsyslab::core::flipaffine {
namespace {
using numerics::IVec2;

AMat2 identity() { return {constant(Interval(1)), constant(Interval(0)), constant(Interval(0)), constant(Interval(1))}; }
AMat2 multiply(const AMat2& a, const AMat2& b, Interval S) {
    return {mul(a[0], b[0], S) + mul(a[1], b[2], S), mul(a[0], b[1], S) + mul(a[1], b[3], S),
            mul(a[2], b[0], S) + mul(a[3], b[2], S), mul(a[2], b[1], S) + mul(a[3], b[3], S)};
}
Aff trace(const AMat2& m) { return m[0] + m[3]; }

struct PointAffine {
    IVec2 image;                       // P at the centre (thin jet)
    AMat2 D;                           // dP/dx over the box
    std::array<AMat2, 4> dD;           // d D / d u_m, m = x, v, beta, A
    std::array<std::array<Aff, 2>, 2>  dParam;   // d P / d beta, d P / d A
};

// delta_l = T_l s + Y_l for the variables (x, v, beta, A) of one point.
PointAffine pointAffine(const FlipCurveSettings& s, std::size_t node, std::array<double, 2> x0, double beta0, double a0, Interval S,
                        const std::array<double, 4>& T, const std::array<Interval, 4>& Y) {
    std::array<Interval, 4> box;
    for (std::size_t l = 0; l < 4; ++l) box[l] = Interval(l == 0 ? x0[0] : l == 1 ? x0[1] : l == 2 ? beta0 : a0) + Interval(T[l]) * S + Y[l];
    const PeriodJet Jc = enclosePeriodJet(segmentBox(s, Interval(beta0), Interval(a0), node),
                                          LohnerSet::box({Interval(x0[0]), Interval(x0[1])}), 4, 2);
    const PeriodJet Jb = enclosePeriodJet(segmentBox(s, box[2], box[3], node), LohnerSet::box({box[0], box[1]}), 4, 3);
    PointAffine out;
    out.image = Jc.image.hull();
    for (std::size_t r = 0; r < 2; ++r) {
        const auto &fc = Jc.map[r], &fb = Jb.map[r];
        // Value at the centre plus (next derivative over the box) . delta.
        auto lift1 = [&](int a) {
            Aff v = constant(firstDerivative(fc, a));
            for (int l = 0; l < 4; ++l) {
                const Interval d2 = secondDerivative(fb, a, l);
                v.b += d2 * Interval(T[std::size_t(l)]);
                v.r += d2 * Y[std::size_t(l)];
            }
            return v;
        };
        auto lift2 = [&](int a, int m) {
            Aff v = constant(secondDerivative(fc, a, m));
            for (int l = 0; l < 4; ++l) {
                const Interval d3 = thirdDerivative(fb, a, m, l);
                v.b += d3 * Interval(T[std::size_t(l)]);
                v.r += d3 * Y[std::size_t(l)];
            }
            return v;
        };
        for (int c = 0; c < 2; ++c) {
            out.D[r * 2 + std::size_t(c)] = lift1(c);
            for (int m = 0; m < 4; ++m) out.dD[std::size_t(m)][r * 2 + std::size_t(c)] = lift2(c, m);
        }
        out.dParam[0][r] = lift1(2);
        out.dParam[1][r] = lift1(3);
    }
    return out;
}

}  // namespace

AffineSystem encloseAffine(const FlipCurveSettings& s, const FlipPoint& centre, double beta0, Interval S, const std::vector<double>& T,
                           const std::vector<Interval>& Y) {
    const std::size_t p = centre.points.size(), n = 2 * p + 1, cols = n + 1;
    if (T.size() != n || Y.size() != n || centre.winding.size() != p) throw std::invalid_argument("flip curves: sizes do not match");
    std::vector<PointAffine> pts;
    for (std::size_t i = 0; i < p; ++i)
        pts.push_back(pointAffine(s, i, centre.points[i], beta0, centre.amplitude, S, {T[2 * i], T[2 * i + 1], 1.0, T[n - 1]},
                                  {Y[2 * i], Y[2 * i + 1], Interval(0), Y[n - 1]}));
    std::vector<Aff> full(n * cols);   // n x (n + 1): the last column is beta
    auto at = [&](std::size_t r, std::size_t c) -> Aff& { return full[r * cols + c]; };
    std::vector<Interval> g0(n);
    const Interval twoPi = Interval(2) * numerics::piInterval();
    for (std::size_t i = 0; i < p; ++i) {
        const std::size_t j = (i + 1) % p;
        g0[2 * i] = pts[i].image[0] - Interval(centre.points[j][0]) - twoPi * Interval(double(centre.winding[i]));
        g0[2 * i + 1] = pts[i].image[1] - Interval(centre.points[j][1]);
        for (std::size_t r = 0; r < 2; ++r) {
            for (std::size_t c = 0; c < 2; ++c) at(2 * i + r, 2 * i + c) += pts[i].D[r * 2 + c];
            at(2 * i + r, 2 * j + r) -= constant(Interval(1));
            at(2 * i + r, n - 1) = pts[i].dParam[1][r];
            at(2 * i + r, n) = pts[i].dParam[0][r];
        }
    }
    // g = 1 + tr M + exp(-2 pi p beta / omega); dg/du = sum_j tr(dD_j R_j) (see encloseAugmented).
    AMat2 M = identity();
    for (std::size_t i = 0; i < p; ++i) M = multiply(pts[i].D, M, S);
    const Interval scale = twoPi * Interval(double(p / s.segments)) / Interval(s.omega);
    const Interval e0 = numerics::exp(-(Interval(beta0) * scale));
    const Interval S2(0, (S.hi * S.hi) * (1 + 1e-15) + 1e-300);
    // exp(-scale (beta0 + s)) = e0 - scale e0 s + (scale^2 / 2) exp(-scale xi) s^2.
    const Aff liouville{e0, -(scale * e0), Interval(0.5) * scale * scale * numerics::exp(-((Interval(beta0) + S) * scale)) * S2};
    g0[n - 1] = Interval(1) + trace(M).c + e0;
    for (std::size_t j = 0; j < p; ++j) {
        AMat2 R = identity();
        for (std::size_t k = 1; k < p; ++k) R = multiply(pts[(j + k) % p].D, R, S);
        for (std::size_t m = 0; m < 2; ++m) at(n - 1, 2 * j + m) = trace(multiply(pts[j].dD[m], R, S));
        at(n - 1, n - 1) += trace(multiply(pts[j].dD[3], R, S));
        at(n - 1, n) += trace(multiply(pts[j].dD[2], R, S));
    }
    at(n - 1, n) -= scale * liouville;
    AffineSystem out;
    out.n = n;
    out.derivative.resize(n * n);
    out.value.resize(n);
    for (std::size_t r = 0; r < n; ++r) {
        for (std::size_t c = 0; c < n; ++c) out.derivative[r * n + c] = at(r, c);
        // On the curve: G(U0 + T s, beta0 + s) = G0 + [DG over the box . (T, 1)] s (mean value), with DG = c + b s + r.
        Aff slope;
        for (std::size_t c = 0; c <= n; ++c) slope += Interval(c < n ? T[c] : 1.0) * at(r, c);
        out.value[r] = {g0[r], slope.c, slope.b * S2 + slope.r * S};
    }
    return out;
}

}  // namespace dynsyslab::core::flipaffine
