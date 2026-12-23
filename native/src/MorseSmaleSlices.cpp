// Time slices of the period map for the Morse-Smale certificate (core/MorseSmaleCertificate.hpp): the period is cut into K
// sub-maps phi_K o ... o phi_1. Each slice expands by about lambda^(1/K) only, so its interval enclosures wrap far less, and
// the cone conditions and the cell graph are checked slice by slice (docs/architecture/MORSE_SMALE_CERTIFICATE.md, "Slices").
// Images are taken in mean-value form in the state and both parameters (Lohner 1987; the parameter-as-Lohner-coordinate idea
// of Zgliczynski 2002, "C^1 Lohner algorithm", Found. Comput. Math. 2:429), jets from OscillatorJets.hpp (Wilczak &
// Zgliczynski 2011, "C^r-Lohner algorithm", Schedae Informaticae 20:9). Cones: Newhouse 2004, "Cone-fields, domination, and
// hyperbolicity". Covering relations: Zgliczynski & Gidea 2004, J. Differential Equations 202:32.
#include "MorseSmaleInternal.hpp"

#include <dynsyslab/core/CoveringRelations.hpp>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
namespace detail::ms {

// Cone aspect k, C^u = { |eta| <= k |xi| }:
//   unstable: |c| + k |d| <= k (mig a - k |b|): every mean Jacobian maps C^u into C^u, multiplying |xi| by >= mig a - k |b|;
//   stable:   theta = |c| / k + |d|: off C^u every mean Jacobian multiplies |eta| by at most theta.
// Statements about every matrix of the convex enclosure, hence about the mean Jacobian of the mean value theorem; no
// determinant is used (the determinant of a mean of Jacobians is not Liouville's value).
Cones cones(const IMat2& A, double k) {
    Cones c;
    const double a = A[0].lo > 0 ? A[0].lo : (A[0].hi < 0 ? -A[0].hi : 0.0);   // mig(a)
    const double b = A[1].mag(), cc = A[2].mag(), d = A[3].mag();
    c.expansion = a - k * b;
    c.unstableInvariant = c.expansion > 0 && cc + k * d <= k * c.expansion;
    c.theta = cc / k + d;
    c.stableBackward = c.theta < 1;
    return c;
}

OscillatorBox sliceBox(const DrivenSineOscillator& osc, int k, int K) {
    OscillatorBox b = toBox(osc);
    const std::size_t n = osc.halfPeriod ? osc.stepsPerPeriod / 2 : osc.stepsPerPeriod;   // G: the steps of [0, T/2]
    b.firstStep = n * std::size_t(k) / std::size_t(K);
    b.steps = n * std::size_t(k + 1) / std::size_t(K) - b.firstStep;
    b.reflect = osc.halfPeriod && k == K - 1;   // S after the last slice
    if (b.steps == 0) throw std::invalid_argument("morse smale: more slices than steps per period");
    return b;
}

namespace {
// The same set recentred at the midpoint of its radius box, so that its centre lies in it and the mean-value segments stay
// inside the convex set. c' = fl(c + B m); the rounding residue c + B m - c' is enclosed and moved into the radius.
LohnerSet centred(const LohnerSet& s) {
    const Interval m0(s.radius[0].mid()), m1(s.radius[1].mid());
    LohnerSet out = s;
    out.center = {s.center[0] + s.basis[0] * m0.lo + s.basis[1] * m1.lo, s.center[1] + s.basis[2] * m0.lo + s.basis[3] * m1.lo};
    const IVec2 delta{Interval(s.center[0]) + Interval(s.basis[0]) * m0 + Interval(s.basis[1]) * m1 - Interval(out.center[0]),
                      Interval(s.center[1]) + Interval(s.basis[2]) * m0 + Interval(s.basis[3]) * m1 - Interval(out.center[1])};
    const IVec2 shift = numerics::multiply(numerics::inverseEnclosure(s.basis), delta);
    out.radius = {s.radius[0] - m0 + shift[0], s.radius[1] - m1 + shift[1]};
    for (auto& r : out.radius) r = numerics::hull(r, Interval(0));   // a no-op up to rounding
    return out;
}
void requireFinite(const LohnerSet& s, double limit, const char* what) {
    for (const auto& r : s.radius)
        if (!std::isfinite(r.lo) || !std::isfinite(r.hi) || r.hi - r.lo > limit) throw std::runtime_error(what);
    if (!std::isfinite(s.center[0]) || !std::isfinite(s.center[1])) throw std::runtime_error(what);
}
OscillatorBox thin(OscillatorBox b) {
    b.beta = Interval(b.beta.mid());
    b.amplitude = Interval(b.amplitude.mid());
    return b;
}
}  // namespace

LohnerSet sliceImage(const OscillatorBox& box, const LohnerSet& in) {
    const LohnerSet set = centred(in);
    const PeriodJet Jc = enclosePeriodJet(thin(box), LohnerSet::box({Interval(set.center[0]), Interval(set.center[1])}), 2, 1);
    const IVec2 Pc = Jc.image.hull();
    const PeriodJet J = enclosePeriodJet(box, set, 4, 1);
    IMat2 D;
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c) D[std::size_t(r * 2 + c)] = firstDerivative(J.map[std::size_t(r)], c);
    const IMat2 DB = numerics::multiply(D, point(set.basis));
    // Q R basis from the midpoint of D B: the image is centre + Q (R r + Q^-1 E).
    double c0[2] = {DB[0].mid(), DB[2].mid()}, c1[2] = {DB[1].mid(), DB[3].mid()};
    double n0 = std::hypot(c0[0], c0[1]);
    if (!(n0 > 0) || !std::isfinite(n0)) { c0[0] = 1; c0[1] = 0; n0 = 1; }
    Mat2 Q{c0[0] / n0, -c0[1] / n0, c0[1] / n0, c0[0] / n0};
    if (Q[1] * c1[0] + Q[3] * c1[1] < 0) { Q[1] = -Q[1]; Q[3] = -Q[3]; }
    const IMat2 Qi = numerics::inverseEnclosure(Q);
    LohnerSet out;
    out.center = {Pc[0].mid(), Pc[1].mid()};
    out.basis = Q;
    const Interval db = box.beta - Interval(box.beta.mid()), da = box.amplitude - Interval(box.amplitude.mid());
    IVec2 E;
    for (int r = 0; r < 2; ++r)
        E[std::size_t(r)] = Pc[std::size_t(r)] - Interval(out.center[std::size_t(r)]) + firstDerivative(J.map[std::size_t(r)], 2) * db +
                            firstDerivative(J.map[std::size_t(r)], 3) * da;
    const IVec2 Rr = numerics::multiply(numerics::multiply(Qi, DB), set.radius), QE = numerics::multiply(Qi, E);
    out.radius = {Rr[0] + QE[0], Rr[1] + QE[1]};
    requireFinite(out, 1e3, "sliceImage: the enclosure diverged");
    // The jet's own image is also an enclosure: keep the narrower (by hull area).
    const IVec2 h1 = out.hull(), h2 = J.image.hull();
    const double a1 = (h1[0].hi - h1[0].lo) * (h1[1].hi - h1[1].lo), a2 = (h2[0].hi - h2[0].lo) * (h2[1].hi - h2[1].lo);
    if (std::isfinite(a2) && a2 < a1) return J.image;
    return out;
}

IMat2 sliceJacobian(const OscillatorBox& box, const LohnerSet& in, const Mat2& Min, const IMat2& MoutInv) {
    const LohnerSet set = centred(in);
    const PeriodJet Jc = enclosePeriodJet(thin(box), LohnerSet::box({Interval(set.center[0]), Interval(set.center[1])}), 2, 1);
    const PeriodJet Jb = enclosePeriodJet(box, set, 4, 2);
    const Mat2& B = set.basis;
    IMat2 D, H[4];
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c) {
            D[std::size_t(r * 2 + c)] = firstDerivative(Jc.map[std::size_t(r)], c);
            for (int l = 0; l < 4; ++l) H[l][std::size_t(r * 2 + c)] = secondDerivative(Jb.map[std::size_t(r)], c, l);
        }
    const std::array<Interval, 4> offset{set.radius[0], set.radius[1], box.beta - Interval(box.beta.mid()),
                                         box.amplitude - Interval(box.amplitude.mid())};
    for (int j = 0; j < 4; ++j) {
        IMat2 Hj = H[j];
        if (j < 2)
            for (std::size_t k = 0; k < 4; ++k) Hj[k] = H[0][k] * Interval(B[std::size_t(j)]) + H[1][k] * Interval(B[std::size_t(2 + j)]);
        for (std::size_t k = 0; k < 4; ++k) D[k] += Hj[k] * offset[std::size_t(j)];
    }
    return numerics::multiply(numerics::multiply(MoutInv, D), point(Min));
}
}  // namespace detail::ms

namespace detail {
using namespace detail::ms;

std::array<double, 2> absorbingBandAt(const MorseSmaleSettings& s, Interval beta, Interval amplitude, int k, int K) {
    // w(t) = kappa A (beta cos(omega t + phase) + omega sin(omega t + phase)) / (beta^2 + omega^2) at t_k = 2 pi k / (K omega):
    // |x' - w(t)| <= W is kept at every time once entered (the absorbing band lemma holds from any start time).
    const double angle = s.phase + (s.halfPeriod ? kPi : 2 * kPi) * k / K;   // G: layers cover [0, T/2]
    const Interval cs(std::cos(angle) - 1e-12, std::cos(angle) + 1e-12), sn(std::sin(angle) - 1e-12, std::sin(angle) + 1e-12);
    const Interval w = Interval(s.kappa) * amplitude * (beta * cs + Interval(s.omega) * sn) / (beta * beta + Interval(s.omega * s.omega));
    const double W = 1.02 * s.a / beta.lo;
    return {w.lo - W, w.hi + W};
}

namespace {
Mat2 normalized(Mat2 m) {
    for (int j = 0; j < 2; ++j) {
        const double n = std::hypot(m[std::size_t(j)], m[std::size_t(2 + j)]);
        if (n > 0) { m[std::size_t(j)] /= n; m[std::size_t(2 + j)] /= n; }
    }
    return m;
}
// Frames along the orbit of the centre (thin parameters): M_s = [q1, scale q2] with q1 the direction of D phi_s pushed along
// the first column of M_(s-1) and q2 its normal (a QR frame: pushed-forward covariant directions of a strongly dissipative
// map can be nearly parallel at intermediate times, which would make M_s^-1 huge); M_K = M_0.
std::vector<Mat2> sliceFrames(const std::vector<OscillatorBox>& boxes, std::array<double, 2> c, const Mat2& M0, double scale = 1) {
    const int K = int(boxes.size());
    std::vector<Mat2> M(std::size_t(K) + 1, M0);
    for (int k = 1; k < K; ++k) {
        OscillatorBox tb = boxes[std::size_t(k - 1)];
        tb.beta = Interval(tb.beta.mid());
        tb.amplitude = Interval(tb.amplitude.mid());
        const PeriodJet J = enclosePeriodJet(tb, LohnerSet::box({Interval(c[0]), Interval(c[1])}), 2, 1);
        const Mat2 D{firstDerivative(J.map[0], 0).mid(), firstDerivative(J.map[0], 1).mid(), firstDerivative(J.map[1], 0).mid(),
                     firstDerivative(J.map[1], 1).mid()};
        const Mat2& P = M[std::size_t(k - 1)];
        const Mat2 pushed = normalized({D[0] * P[0] + D[1] * P[2], D[0] * P[1] + D[1] * P[3], D[2] * P[0] + D[3] * P[2],
                                        D[2] * P[1] + D[3] * P[3]});
        double n0 = pushed[0], n1 = -pushed[2];                 // q2 = normal of q1, oriented like the second pushed column
        if (n1 * pushed[1] + n0 * pushed[3] < 0) { n0 = -n0; n1 = -n1; }
        M[std::size_t(k)] = {pushed[0], scale * n1, pushed[2], scale * n0};
        const IVec2 h = J.image.hull();
        c = {h[0].mid(), h[1].mid()};
    }
    return M;
}
// Slice images and frame Jacobians of a block: A_k encloses M_k^-1 D phi_k M_(k-1) over E_(k-1) x box; returns the image of
// the whole period.
LohnerSet sliceChain(const std::vector<OscillatorBox>& boxes, const std::vector<Mat2>& M, LohnerSet E, std::vector<IMat2>& A) {
    A.clear();
    for (std::size_t k = 0; k < boxes.size(); ++k) {
        A.push_back(sliceJacobian(boxes[k], E, M[k], numerics::inverseEnclosure(M[k + 1])));
        E = sliceImage(boxes[k], E);
    }
    return E;
}
}  // namespace

MorseSmaleBlock proveSinkSliced(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int K) {
    // Sink block D = c + M [-r, r]^2: P(D) inside the open block (composed slice images), and the product over the slices of the
    // sup norms of the frame Jacobians below 1, so P contracts the norm |M^-1 u|_inf on D (mean value theorem slice by slice).
    MorseSmaleBlock b;
    b.kind = "sink";
    b.center = g.x;
    b.winding = g.winding;
    std::vector<OscillatorBox> boxes;
    for (int k = 0; k < K; ++k) boxes.push_back(sliceBox(osc, k, K));
    const Mat2 eig = normalized(g.frame);
    const Mat2 schur{eig[0], -eig[2], eig[2], eig[0]};
    for (const auto& [F, scale] : std::vector<std::pair<Mat2, double>>{{schur, 1.0}, {schur, 0.1}, {schur, 0.01}, {eig, 1.0}}) {
        std::vector<Mat2> M;
        try { M = sliceFrames(boxes, g.x, F, scale); } catch (const std::exception&) { continue; }
        for (double r = radius; r >= 1e-4 && !b.proved; r *= 0.5) {
            LohnerSet E;
            E.center = g.x;
            E.basis = F;
            E.radius = {Interval(-r, r), Interval(-r, r)};
            std::vector<IMat2> A;
            LohnerSet image;
            try { image = sliceChain(boxes, M, E, A); } catch (const std::exception& ex) {
                if (std::getenv("MS_DEBUG")) std::fprintf(stderr, "sliced sink r %g: %s\n", r, ex.what());
                continue;
            }
            if (std::getenv("MS_DEBUG"))
                for (const auto& a : A)
                    std::fprintf(stderr, "sliced sink r %g A [%g,%g] [%g,%g] [%g,%g] [%g,%g]\n", r, a[0].lo, a[0].hi, a[1].lo, a[1].hi, a[2].lo,
                                 a[2].hi, a[3].lo, a[3].hi);
            double q = 1;
            for (const auto& a : A) q *= std::max(a[0].mag() + a[1].mag(), a[2].mag() + a[3].mag());
            const IVec2 h = image.hull();
            const IVec2 y = numerics::multiply(numerics::inverseEnclosure(F),
                                               IVec2{h[0] - Interval(2.0 * g.winding) * numerics::piInterval() - Interval(g.x[0]), h[1] - Interval(g.x[1])});
            const bool inside = y[0].lo > -r && y[0].hi < r && y[1].lo > -r && y[1].hi < r;
            if (inside && q < 1) {
                b.proved = true;
                b.frame = F;
                b.radius = {r, r};
                b.contraction = q;
            }
        }
        if (b.proved) break;
    }
    if (!b.proved) { b.frame = eig; b.note = "no sliced trapping contraction block"; }
    return b;
}

MorseSmaleBlock proveSaddleSliced(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int K) {
    MorseSmaleBlock b;
    b.kind = "saddle";
    b.center = g.x;
    b.winding = g.winding;
    b.frame = normalized(g.frame);
    std::vector<OscillatorBox> boxes;
    for (int k = 0; k < K; ++k) boxes.push_back(sliceBox(osc, k, K));
    std::vector<Mat2> M;
    try { M = sliceFrames(boxes, g.x, b.frame); } catch (const std::exception&) { b.note = "slice frames failed"; return b; }
    for (double r = radius; r >= 1e-4 && !b.proved; r *= 0.5) {
        b.radius = {r, r};
        std::vector<IMat2> A;
        try {
            LohnerSet E;
            E.center = b.center;
            E.basis = b.frame;
            E.radius = {Interval(-r, r), Interval(-r, r)};
            (void)sliceChain(boxes, M, E, A);
        } catch (const std::exception& ex) {
            if (std::getenv("MS_DEBUG")) std::fprintf(stderr, "sliced saddle r %g: %s\n", r, ex.what());
            continue;
        }
        if (std::getenv("MS_DEBUG"))
            for (const auto& a : A)
                std::fprintf(stderr, "sliced saddle r %g A [%g,%g] [%g,%g] [%g,%g] [%g,%g]\n", r, a[0].lo, a[0].hi, a[1].lo, a[1].hi, a[2].lo,
                             a[2].hi, a[3].lo, a[3].hi);
        // The product cone conditions: C^u_(k-1) -> C^u_k for every slice, |xi| grows by prod lambda_k > 1 over the period,
        // and off C^u |eta| shrinks by prod theta_k < 1 (MORSE-SMALE.md, the sliced form of the saddle block).
        double aspect = 0, lambda = 1, theta = 1;
        for (const double k : {1.0, 3.0, 10.0, 30.0, 100.0, 0.3, 0.1}) {
            bool ok = true;
            double l = 1, t = 1;
            for (const auto& a : A) {
                const auto c = cones(a, k);
                ok = ok && c.unstableInvariant;
                l *= c.expansion;
                t *= c.theta;
            }
            if (ok && l > 1 && t < 1) { aspect = k; lambda = l; theta = t; break; }
        }
        if (aspect == 0) continue;
        HSet h;
        h.center = b.center;
        h.frame = {b.frame[0] * r, b.frame[1] * r, b.frame[2] * r, b.frame[3] * r};
        const ValidatedSetMap period = [boxes](const LohnerSet& piece) {
            LohnerSet p = piece;
            for (const auto& bx : boxes) p = sliceImage(bx, p);
            return p;
        };
        const auto cov = checkCoverings(period, h, {h}, {Interval(2.0 * b.winding) * numerics::piInterval()});
        if (cov.outcomes.empty() || !cov.outcomes[0].proved) {
            if (std::getenv("MS_DEBUG"))
                std::fprintf(stderr, "sliced saddle r %g aspect %g: covering failed (%s)\n", r, aspect,
                             cov.outcomes.empty() ? "no outcome" : cov.outcomes[0].reason.c_str());
            continue;
        }
        b.proved = true;
        b.contraction = aspect;
        b.unstable = Interval(lambda, std::max(lambda, lambda));
        b.stable = Interval(-theta, theta);
    }
    if (!b.proved) b.note = "sliced cone or covering test failed";
    return b;
}
}  // namespace detail

}  // namespace dynsyslab::core
