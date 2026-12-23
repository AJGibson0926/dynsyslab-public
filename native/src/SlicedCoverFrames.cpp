// Fixed points, frames and the sink block of the half-period map for the time-sliced cover (core/SlicedCover.hpp).
// Images and frame Jacobians are the Morse-Smale certificate's validated slices (Lohner 1987; Zgliczynski 2002, Found. Comput.
// Math. 2:429; Wilczak and Zgliczynski 2011). Sink blocks follow the sliced sink block of MorseSmaleSlices.cpp, here for
// Q = S phi_{0 -> T/2} with S = -I (Swift and Wiesenfeld 1984, Phys. Rev. Lett. 52:705). Cones: Newhouse 2004.
#include "SlicedCoverInternal.hpp"

#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace dynsyslab::core::detail::sc {
namespace {
OscillatorBox thin(OscillatorBox b) {
    b.beta = Interval(b.beta.mid());
    b.amplitude = Interval(b.amplitude.mid());
    return b;
}
Mat2 normalizedColumns(Mat2 m) {
    for (int j = 0; j < 2; ++j) {
        const double n = std::hypot(m[std::size_t(j)], m[std::size_t(2 + j)]);
        if (n > 0) { m[std::size_t(j)] /= n; m[std::size_t(2 + j)] /= n; }
    }
    return m;
}
Mat2 mul(const Mat2& a, const Mat2& b) {
    return {a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]};
}
}  // namespace

HalfMap halfMapAt(const std::vector<OscillatorBox>& boxes, std::array<double, 2> x) {
    HalfMap out;
    Mat2 D{1, 0, 0, 1};
    for (const auto& b : boxes) {
        const PeriodJet J = enclosePeriodJet(thin(b), LohnerSet::box({Interval(x[0]), Interval(x[1])}), 2, 1);
        const Mat2 d{firstDerivative(J.map[0], 0).mid(), firstDerivative(J.map[0], 1).mid(), firstDerivative(J.map[1], 0).mid(),
                     firstDerivative(J.map[1], 1).mid()};
        D = mul(d, D);
        const IVec2 h = J.image.hull();
        x = {h[0].mid(), h[1].mid()};
    }
    out.y = {-x[0], -x[1]};
    for (auto& v : D) v = -v;
    out.D = D;
    return out;
}

FixedPoint halfFixedPoint(const std::vector<OscillatorBox>& boxes, std::array<double, 2> x) {
    FixedPoint f;
    const double twoPi = 2 * kPi;
    for (int it = 0; it < 30; ++it) {
        HalfMap m;
        try { m = halfMapAt(boxes, x); } catch (const std::exception&) { return f; }
        const double dx = m.y[0] - x[0];
        const double w = std::round(dx / twoPi);
        const double r0 = dx - twoPi * w, r1 = m.y[1] - x[1];
        if (std::hypot(r0, r1) < 1e-12) {
            f.found = true;
            f.x = x;
            f.winding = int(w);
            const double tr = m.D[0] + m.D[3], det = m.D[0] * m.D[3] - m.D[1] * m.D[2], disc = tr * tr / 4 - det;
            if (disc < 0) { f.real = false; f.mu1 = f.mu2 = std::sqrt(det); return f; }
            f.real = true;
            const double s = std::sqrt(disc);
            double l1 = tr / 2 + s, l2 = tr / 2 - s;
            if (std::abs(l2) > std::abs(l1)) std::swap(l1, l2);
            f.mu1 = l1; f.mu2 = l2;
            std::array<double, 2> v[2];
            const double ls[2] = {l1, l2};
            for (int q = 0; q < 2; ++q) {   // (A - l I) v = 0: the better-conditioned of the two row choices
                const std::array<double, 2> c1{m.D[1], ls[q] - m.D[0]}, c2{ls[q] - m.D[3], m.D[2]};
                v[q] = std::hypot(c1[0], c1[1]) >= std::hypot(c2[0], c2[1]) ? c1 : c2;
                const double n = std::hypot(v[q][0], v[q][1]);
                v[q] = {v[q][0] / n, v[q][1] / n};
            }
            f.frame = {v[0][0], v[1][0], v[0][1], v[1][1]};
            return f;
        }
        // Newton step on Q(x) - x (wrapped): (DQ - I) dx = -(r0, r1)
        const double a = m.D[0] - 1, b = m.D[1], c = m.D[2], d = m.D[3] - 1, det = a * d - b * c;
        if (!(std::abs(det) > 1e-14)) return f;
        const double s0 = (-r0 * d + b * r1) / det, s1 = (c * r0 - a * r1) / det;
        x = {x[0] + s0, x[1] + s1};
    }
    return f;
}

std::vector<Mat2> pushedFrames(const std::vector<OscillatorBox>& boxes, std::array<double, 2> c, const Mat2& M0, double scale) {
    const int K = int(boxes.size());
    std::vector<Mat2> M(std::size_t(K) + 1, M0);
    for (int k = 1; k < K; ++k) {
        const PeriodJet J = enclosePeriodJet(thin(boxes[std::size_t(k - 1)]), LohnerSet::box({Interval(c[0]), Interval(c[1])}), 2, 1);
        const Mat2 D{firstDerivative(J.map[0], 0).mid(), firstDerivative(J.map[0], 1).mid(), firstDerivative(J.map[1], 0).mid(),
                     firstDerivative(J.map[1], 1).mid()};
        const Mat2 pushed = normalizedColumns(mul(D, M[std::size_t(k - 1)]));
        // Second column: the pushed second direction (the stable direction when M0's is) while it stays transverse to the first,
        // otherwise the normal of the first column.
        double n0 = pushed[1], n1 = pushed[3];
        const double cross = pushed[0] * pushed[3] - pushed[2] * pushed[1];
        if (std::abs(cross) < 0.1) { n0 = -pushed[2]; n1 = pushed[0]; if (n0 * pushed[1] + n1 * pushed[3] < 0) { n0 = -n0; n1 = -n1; } }
        M[std::size_t(k)] = {pushed[0], scale * n0, pushed[2], scale * n1};
        const IVec2 h = J.image.hull();
        c = {h[0].mid(), h[1].mid()};
    }
    return M;
}

LohnerSet negated(const LohnerSet& s) {
    LohnerSet o = s;
    o.center = {-s.center[0], -s.center[1]};
    for (auto& v : o.basis) v = -v;
    return o;
}

MorseSmaleBlock mirrored(const MorseSmaleBlock& b) {
    MorseSmaleBlock o = b;
    o.center = {-b.center[0], b.center[1]};
    o.frame = {-b.frame[0], -b.frame[1], b.frame[2], b.frame[3]};
    o.winding = -b.winding;
    return o;
}

MorseSmaleBlock proveHalfSink(const std::vector<OscillatorBox>& boxes, const FixedPoint& f, double radius) {
    MorseSmaleBlock b;
    b.kind = "sink";
    b.center = f.x;
    b.winding = f.winding;
    const int K = int(boxes.size());
    Mat2 eig = f.frame;
    if (!f.real) eig = {1, 0, 0, 1};
    const Mat2 schur{eig[0], -eig[2], eig[2], eig[0]};
    for (const auto& [F, scale] : std::vector<std::pair<Mat2, double>>{{schur, 1.0}, {schur, 0.3}, {schur, 0.1}, {schur, 0.01}, {eig, 1.0}}) {
        std::vector<Mat2> M;
        try { M = pushedFrames(boxes, f.x, F, scale); } catch (const std::exception&) { continue; }
        for (double r = radius; r >= 1e-4 && !b.proved; r *= 0.5) {
            LohnerSet E;
            E.center = f.x;
            E.basis = F;
            E.radius = {Interval(-r, r), Interval(-r, r)};
            IMat2 P{Interval(1.0), Interval(0.0), Interval(0.0), Interval(1.0)};   // the product of the slices' frame Jacobians (chain rule), not of their norms
            try {
                for (int k = 0; k < K; ++k) {
                    const IMat2 A = ms::sliceJacobian(boxes[std::size_t(k)], E, M[std::size_t(k)], numerics::inverseEnclosure(M[std::size_t(k) + 1]));
                    P = numerics::multiply(A, P);
                    E = ms::sliceImage(boxes[std::size_t(k)], E);
                }
            } catch (const std::exception&) { continue; }
            const double q = std::max(P[0].mag() + P[1].mag(), P[2].mag() + P[3].mag());
            if (std::getenv("SC_PROGRESS")) std::fprintf(stderr, "half sink r %g scale %g: contraction %g  P [%g,%g] [%g,%g] [%g,%g] [%g,%g]\n", r, scale, q, P[0].lo, P[0].hi, P[1].lo, P[1].hi, P[2].lo, P[2].hi, P[3].lo, P[3].hi);
            const IVec2 h = negated(E).hull();
            const IVec2 y = numerics::multiply(numerics::inverseEnclosure(F),
                                               IVec2{h[0] - Interval(2.0 * f.winding) * numerics::piInterval() - Interval(f.x[0]), h[1] - Interval(f.x[1])});
            if (y[0].lo > -r && y[0].hi < r && y[1].lo > -r && y[1].hi < r && q < 1) {
                b.proved = true;
                b.frame = F;
                b.radius = {r, r};
                b.contraction = q;
            }
        }
        if (b.proved) break;
    }
    if (!b.proved) b.note = "no trapping contraction block for the half-period map";
    return b;
}
}  // namespace dynsyslab::core::detail::sc
