// The augmented flip system of the driven pendulum and its numerical solution (CertifiedFlipCurves.hpp).
#include <dynsyslab/core/CertifiedFlipCurves.hpp>
#include <dynsyslab/core/CertifiedFlips.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;

IMat2 identity() { return {Interval(1), Interval(0), Interval(0), Interval(1)}; }
Interval trace(const IMat2& m) { return m[0] + m[3]; }

// The period map's value, first and second derivatives over the box X x beta x A. A thin box uses one degree-2 jet. A wide box
// uses the second-order (mean-value) form: derivatives at the box's centre (thin, so the signed terms of the variational
// equations cancel as they should) plus the next derivative over the box times the box's offset from the centre. Enclosing the
// derivatives directly over the box sums the magnitudes of those terms along the orbit and overestimates them about twentyfold
// here (Moore, Kearfott & Cloud 2009, sec. 6.2; Wilczak & Zgliczynski 2011 for the C^r-Lohner jets).
struct PointJets { IVec2 image; IMat2 D; std::array<IMat2, 4> dD; std::array<IVec2, 2> dParam; };

PointJets pointJets(const OscillatorBox& o, const IVec2& X) {
    const std::array<Interval, 4> box{X[0], X[1], o.beta, o.amplitude};
    bool thin = true;
    for (const auto& b : box) thin = thin && b.lo == b.hi;
    PointJets out;
    auto fill = [&](const PeriodJet& J) {
        for (int r = 0; r < 2; ++r) {
            for (int c = 0; c < 2; ++c) {
                out.D[std::size_t(r * 2 + c)] = firstDerivative(J.map[std::size_t(r)], c);
                for (int m = 0; m < 4; ++m) out.dD[std::size_t(m)][std::size_t(r * 2 + c)] = secondDerivative(J.map[std::size_t(r)], c, m);
            }
            out.dParam[0][std::size_t(r)] = firstDerivative(J.map[std::size_t(r)], 2);
            out.dParam[1][std::size_t(r)] = firstDerivative(J.map[std::size_t(r)], 3);
        }
    };
    if (thin) {
        const PeriodJet J = enclosePeriodJet(o, LohnerSet::box(X), 4, 2);
        out.image = J.image.hull();
        fill(J);
        return out;
    }
    std::array<Interval, 4> delta;
    std::array<double, 4> mid;
    for (std::size_t m = 0; m < 4; ++m) { mid[m] = box[m].mid(); delta[m] = box[m] - Interval(mid[m]); }
    OscillatorBox centre = o;
    centre.beta = Interval(mid[2]);
    centre.amplitude = Interval(mid[3]);
    const PeriodJet Jc = enclosePeriodJet(centre, LohnerSet::box({Interval(mid[0]), Interval(mid[1])}), 4, 2);
    const PeriodJet Jb = enclosePeriodJet(o, LohnerSet::box(X), 4, 3);
    fill(Jc);
    const IVec2 hc = Jc.image.hull(), hb = Jb.image.hull();
    for (int r = 0; r < 2; ++r) {
        const auto& f = Jb.map[std::size_t(r)];
        auto change = [&](int a) {   // first derivative in u_a over the box minus its value at the centre
            Interval acc(0);
            for (int l = 0; l < 4; ++l) acc += secondDerivative(f, a, l) * delta[std::size_t(l)];
            return acc;
        };
        Interval img = hc[std::size_t(r)];
        for (int c = 0; c < 4; ++c) img += firstDerivative(f, c) * delta[std::size_t(c)];   // mean value over the box
        out.image[std::size_t(r)] = numerics::intersect(img, hb[std::size_t(r)]);
        for (int c = 0; c < 2; ++c) {
            out.D[std::size_t(r * 2 + c)] += change(c);
            for (int m = 0; m < 4; ++m) {
                Interval acc(0);
                for (int l = 0; l < 4; ++l) acc += thirdDerivative(f, c, m, l) * delta[std::size_t(l)];
                out.dD[std::size_t(m)][std::size_t(r * 2 + c)] += acc;
            }
        }
        out.dParam[0][std::size_t(r)] += change(2);
        out.dParam[1][std::size_t(r)] += change(3);
    }
    return out;
}

std::vector<IVec2> thinBoxes(const FlipPoint& f) {
    std::vector<IVec2> b;
    for (const auto& x : f.points) b.push_back({Interval(x[0]), Interval(x[1])});
    return b;
}

}  // namespace

OscillatorBox segmentBox(const FlipCurveSettings& s, Interval beta, Interval amplitude, std::size_t node) {
    if (s.segments == 0 || s.stepsPerPeriod % s.segments != 0) throw std::invalid_argument("flip curves: segments must divide the steps");
    OscillatorBox o;
    o.beta = beta;
    o.amplitude = amplitude;
    o.a = s.a;
    o.kappa = s.kappa;
    o.omega = s.omega;
    o.phase = s.phase;
    o.stepsPerPeriod = s.stepsPerPeriod;
    o.order = s.order;
    o.steps = s.stepsPerPeriod / s.segments;
    o.firstStep = (node % s.segments) * o.steps;
    return o;
}

FlipPoint subdivideFlipPoint(const FlipCurveSettings& s, double beta, const FlipPoint& f) {
    if (s.segments <= 1) return f;
    FlipPoint out;
    out.amplitude = f.amplitude;
    for (std::size_t i = 0; i < f.points.size(); ++i) {
        std::array<double, 2> x = f.points[i];
        for (std::size_t k = 0; k < s.segments; ++k) {
            out.points.push_back(x);
            out.winding.push_back(k + 1 == s.segments ? f.winding[i] : 0);
            if (k + 1 == s.segments) break;
            const auto J = enclosePeriodJet(segmentBox(s, Interval(beta), Interval(f.amplitude), k),
                                            LohnerSet::box({Interval(x[0]), Interval(x[1])}), 2, 1);
            const IVec2 h = J.image.hull();
            x = {h[0].mid(), h[1].mid()};
        }
    }
    return out;
}

AugmentedEnclosure encloseAugmented(const FlipCurveSettings& s, const std::vector<IVec2>& X, Interval amplitude, Interval beta,
                                    const std::vector<int>& winding) {
    const std::size_t p = X.size(), n = 2 * p + 1, cols = n + 1;
    if (p == 0 || winding.size() != p) throw std::invalid_argument("flip curves: points and windings must match");
    if (p % s.segments != 0) throw std::invalid_argument("flip curves: nodes must be whole periods");
    std::vector<IMat2> D(p);
    std::vector<std::array<IMat2, 4>> dD(p);    // d D_i / d u_m, m = x, v, beta, A
    std::vector<std::array<IVec2, 2>> dParam(p);   // d P / d beta, d P / d A
    std::vector<IVec2> image(p);
    for (std::size_t i = 0; i < p; ++i) {
        const PointJets e = pointJets(segmentBox(s, beta, amplitude, i), X[i]);
        image[i] = e.image;
        D[i] = e.D;
        dD[i] = e.dD;
        dParam[i] = e.dParam;
    }
    AugmentedEnclosure out;
    out.n = n;
    out.value.assign(n, Interval(0));
    out.derivative.assign(n * cols, Interval(0));
    auto at = [&](std::size_t r, std::size_t c) -> Interval& { return out.derivative[r * cols + c]; };
    const Interval twoPi = Interval(2) * numerics::piInterval();
    for (std::size_t i = 0; i < p; ++i) {
        const std::size_t j = (i + 1) % p;
        out.value[2 * i] = image[i][0] - X[j][0] - twoPi * Interval(double(winding[i]));
        out.value[2 * i + 1] = image[i][1] - X[j][1];
        for (std::size_t r = 0; r < 2; ++r) {
            for (std::size_t c = 0; c < 2; ++c) at(2 * i + r, 2 * i + c) += D[i][r * 2 + c];
            at(2 * i + r, 2 * j + r) -= Interval(1);
            at(2 * i + r, n - 1) = dParam[i][1][r];
            at(2 * i + r, n) = dParam[i][0][r];
        }
    }
    // g = 1 + tr M + exp(-2 pi p beta / omega); dg/du = sum_j tr(dD_j R_j), R_j = D_{j-1}..D_0 D_{p-1}..D_{j+1}.
    IMat2 M = identity();
    for (std::size_t i = 0; i < p; ++i) M = numerics::multiply(D[i], M);
    const Interval scale = twoPi * Interval(double(p / s.segments)) / Interval(s.omega);   // the time of p / m periods
    const Interval liouville = numerics::exp(-(beta * scale));
    out.value[n - 1] = Interval(1) + trace(M) + liouville;
    for (std::size_t j = 0; j < p; ++j) {
        IMat2 R = identity();
        for (std::size_t k = 1; k < p; ++k) R = numerics::multiply(D[(j + k) % p], R);   // D_{j+1}, ..., D_{j-1} applied in turn
        // R = D_{j-1} ... D_{j+1} (cyclically), so tr(L dD_j Rr) = tr(dD_j R).
        for (std::size_t m = 0; m < 2; ++m) at(n - 1, 2 * j + m) = trace(numerics::multiply(dD[j][m], R));
        at(n - 1, n - 1) += trace(numerics::multiply(dD[j][3], R));
        at(n - 1, n) += trace(numerics::multiply(dD[j][2], R));
    }
    at(n - 1, n) -= scale * liouville;
    return out;
}

FlipPoint refineFlipPoint(const FlipCurveSettings& s, double beta, FlipPoint f, int iterations, double* residual) {
    const std::size_t p = f.points.size(), n = 2 * p + 1;
    for (int it = 0; it <= iterations; ++it) {
        const auto e = encloseAugmented(s, thinBoxes(f), Interval(f.amplitude), Interval(beta), f.winding);
        double norm = 0;
        for (const auto& v : e.value) norm = std::max(norm, std::abs(v.mid()));
        if (residual) *residual = norm;
        if (it == iterations) break;
        std::vector<double> a(n * n);
        for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) a[r * n + c] = e.derivative[r * (n + 1) + c].mid();
        const auto inv = detail::approximateInverse(a, n);
        for (std::size_t r = 0; r < n; ++r) {
            double d = 0;
            for (std::size_t c = 0; c < n; ++c) d += inv[r * n + c] * e.value[c].mid();
            if (r + 1 < n) f.points[r / 2][r % 2] -= d;
            else f.amplitude -= d;
        }
    }
    return f;
}

std::vector<double> flipTangent(const FlipCurveSettings& s, double beta, const FlipPoint& f) {
    const std::size_t p = f.points.size(), n = 2 * p + 1;
    const auto e = encloseAugmented(s, thinBoxes(f), Interval(f.amplitude), Interval(beta), f.winding);
    std::vector<double> a(n * n);
    for (std::size_t r = 0; r < n; ++r) for (std::size_t c = 0; c < n; ++c) a[r * n + c] = e.derivative[r * (n + 1) + c].mid();
    const auto inv = detail::approximateInverse(a, n);
    std::vector<double> t(n, 0.0);
    for (std::size_t r = 0; r < n; ++r)
        for (std::size_t c = 0; c < n; ++c) t[r] -= inv[r * n + c] * e.derivative[c * (n + 1) + n].mid();
    return t;
}

}  // namespace dynsyslab::core
