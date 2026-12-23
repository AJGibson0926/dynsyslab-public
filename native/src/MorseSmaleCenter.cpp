// Center blocks of the Morse-Smale certificate (core/MorseSmaleCertificate.hpp): a block around two or three nearly
// degenerate fixed points with a strong stable cone, an order-preserving center direction and a reduced function
// g(xi) = F1(xi, eta*(xi)) (Lyapunov-Schmidt; Chow & Hale 1982, "Methods of Bifurcation Theory", ch. 2) whose derivative of
// order k (2: fold, 3: pitchfork) has a fixed sign. Theory: research/pendulum-atlas/MORSE-SMALE.md, section 4 (the center
// block theorem, the certified fold box theorem and the pitchfork block theorem). Jets: OscillatorJets.hpp (Wilczak &
// Zgliczynski 2011). Cones: Newhouse 2004.
#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::detail {
using namespace detail::ms;

namespace {
bool definite(const Interval& x) { return x.lo > 0 || x.hi < 0; }

// Partial derivatives of F = M^-1 (P(c + M y) - c) - y, of orders 1..3, in the frame variables 0 = xi, 1 = eta and the
// parameter 2 = A (the jet's variable 3), from a jet over the block and the parameter box.
struct FramePartials {
    const PeriodJet& J;
    IMat2 Minv;
    Mat2 M;
    int var(int i) const { return i == 2 ? 3 : -1; }
    // d^n P_r / d(index list), contracting frame indices with the columns of M.
    Interval raw(int r, const std::vector<int>& idx) const {
        std::vector<int> pick(idx.size(), 0);
        Interval total(0);
        const std::size_t n = idx.size();
        std::size_t combos = 1;
        for (std::size_t i = 0; i < n; ++i) combos *= idx[i] == 2 ? 1 : 2;
        for (std::size_t m = 0; m < combos; ++m) {
            std::size_t code = m;
            Interval weight(1);
            std::vector<int> u(n);
            for (std::size_t i = 0; i < n; ++i) {
                if (idx[i] == 2) { u[i] = 3; continue; }
                const int st = int(code % 2);
                code /= 2;
                u[i] = st;
                weight = weight * Interval(M[std::size_t(st * 2 + idx[i])]);
            }
            const auto& f = J.map[std::size_t(r)];
            Interval d = n == 1 ? firstDerivative(f, u[0]) : n == 2 ? secondDerivative(f, u[0], u[1]) : thirdDerivative(f, u[0], u[1], u[2]);
            total += weight * d;
        }
        return total;
    }
    Interval operator()(int k, std::vector<int> idx) const {
        Interval v = Minv[std::size_t(k * 2)] * raw(0, idx) + Minv[std::size_t(k * 2 + 1)] * raw(1, idx);
        if (idx.size() == 1 && idx[0] == k) v -= Interval(1);
        return v;
    }
};
}  // namespace

MorseSmaleBlock proveCenter(const DrivenSineOscillator& osc, const MorseSmaleSettings& s, const std::vector<FixedPointGuess>& pts,
                            double radius, int order) {
    MorseSmaleBlock b;
    b.kind = order == 3 ? "pitchfork" : "fold";
    if (pts.empty()) { b.note = "no fixed points"; return b; }
    // The extreme pair spans the center direction; eta along the strong stable eigenvector of the first point.
    std::size_t ip = 0, iq = 0;
    double span = 0;
    for (std::size_t i = 0; i < pts.size(); ++i)
        for (std::size_t j = i + 1; j < pts.size(); ++j) {
            const double d = std::hypot(wrap(pts[i].x[0] - pts[j].x[0]), pts[i].x[1] - pts[j].x[1]);
            if (d > span) { span = d; ip = i; iq = j; }
        }
    const FixedPointGuess& p = pts[ip];
    const FixedPointGuess& q = pts[iq];
    b.winding = p.winding;
    const double dx = wrap(p.x[0] - q.x[0]), dv = p.x[1] - q.x[1];
    b.center = {q.x[0] + 0.5 * dx, 0.5 * (p.x[1] + q.x[1])};
    double e0 = p.frame[0], e1 = p.frame[2];
    if (span > 1e-6) { e0 = dx / span; e1 = dv / span; }
    const double s0 = p.frame[1], s1 = p.frame[3];
    b.frame = {e0, s0, e1, s1};
    for (double r = std::max(radius, span); r >= 0.6 * span && r >= 1e-5 && !b.proved; r *= 0.75) {
        for (const double rs : {r, 0.3 * r, 3.0 * r}) {
            b.radius = {r, rs};
            const auto fi = frameImage(osc, b, true);
            if (!fi.ok) continue;
            // (F1)-(F2): strong stable cone (eta shrinks off C^u) and an order-preserving center cone.
            double aspect = 0;
            for (const double k : {1.0, 3.0, 10.0, 30.0, 0.3, 0.1}) {
                const auto c = cones(fi.jac, k);
                if (c.unstableInvariant && c.stableBackward && fi.jac[0].lo > 0) { aspect = k; break; }
            }
            if (aspect == 0) continue;
            // (F3): F2_eta < 0, F2 < 0 on the top edge and > 0 on the bottom edge.
            const Interval F2eta = fi.jac[3] - Interval(1);
            if (!(F2eta.hi < 0)) continue;
            bool edges = true;
            for (const int side : {-1, 1}) {
                MorseSmaleBlock edge = b;
                edge.center = {b.center[0] + side * rs * s0, b.center[1] + side * rs * s1};
                edge.radius = {r, 0};
                const auto ei = frameImage(osc, edge, false);
                edges = edges && ei.ok && (side > 0 ? ei.image[1].hi < 0 : ei.image[1].lo > 0);
            }
            if (!edges) continue;
            LohnerSet set;
            set.center = {b.center[0], b.center[1]};
            set.basis = b.frame;
            set.radius = {Interval(-r, r), Interval(-rs, rs)};
            PeriodJet J;
            try { J = enclosePeriodJet(toBox(osc), set, 4, order); } catch (const std::exception&) { continue; }
            const FramePartials F{J, numerics::inverseEnclosure(b.frame), b.frame};
            const Interval F1e = fi.jac[1], F2x = fi.jac[2], F2e = F2eta;
            const Interval ep = -F2x / F2e;   // eta*'
            const Interval epp = -(F(1, {0, 0}) + Interval(2) * F(1, {0, 1}) * ep + F(1, {1, 1}) * ep * ep) / F2e;
            if (order == 2) {
                // (F4)-(F5): g'' and dg/dA of fixed sign.
                const Interval g2 = F(0, {0, 0}) + Interval(2) * F(0, {0, 1}) * ep + F(0, {1, 1}) * ep * ep + F1e * epp;
                const Interval gA = F(0, {2}) - F1e * F(1, {2}) / F2e;
                if (definite(g2) && definite(gA)) {
                    b.proved = true;
                    b.contraction = aspect;
                    b.unstable = g2;
                    b.stable = gA;
                    break;
                }
                continue;
            }
            // Order 3: g''' of fixed sign (at most three fixed points; g' convex or concave along xi) and d(g')/dA of fixed
            // sign (min g' strictly monotone along each line of constant damping).
            auto third = [&](int k) {
                return F(k, {0, 0, 0}) + Interval(3) * F(k, {0, 0, 1}) * ep + Interval(3) * F(k, {0, 1, 1}) * ep * ep +
                       F(k, {1, 1, 1}) * ep * ep * ep + Interval(3) * F(k, {0, 1}) * epp + Interval(3) * F(k, {1, 1}) * ep * epp;
            };
            const Interval eppp = -third(1) / F2e;
            const Interval g3 = third(0) + F1e * eppp;
            const Interval eA = -F(1, {2}) / F2e;   // d eta* / dA
            const Interval epA = -(F(1, {0, 2}) + F(1, {0, 1}) * eA + (F(1, {1, 2}) + F(1, {1, 1}) * eA) * ep) / F2e;
            const Interval gxA = F(0, {0, 2}) + F(0, {0, 1}) * eA + (F(0, {1, 2}) + F(0, {1, 1}) * eA) * ep + F1e * epA;
            if (!definite(g3) || !definite(gxA)) continue;
            // g' on a strip of W (xi in [x0, x1], all eta, all parameters of `o`), from the strip's frame Jacobian:
            // g' = F1_xi + F1_eta eta*' with eta*' = -F2_xi / F2_eta.
            auto gprime = [&](const DrivenSineOscillator& o, double x0, double x1) {
                const Interval whole(-1e300, 1e300);
                MorseSmaleBlock strip = b;
                const double xm = 0.5 * (x0 + x1);
                strip.center = {b.center[0] + xm * e0, b.center[1] + xm * e1};
                strip.radius = {0.5 * (x1 - x0), rs};
                const auto si = frameImage(o, strip, true);
                if (!si.ok) return whole;
                const Interval d = si.jac[3] - Interval(1);
                if (!(d.hi < 0)) return whole;
                return si.jac[0] - Interval(1) - si.jac[1] * si.jac[2] / d;
            };
            const int sg = g3.lo > 0 ? 1 : -1, sa = gxA.lo > 0 ? 1 : -1;
            auto signed_ = [](const Interval& x, int sign) { return sign > 0 ? x.lo > 0 : x.hi < 0; };
            // (P7): g' has the sign of g''' on both xi-edges of W for every parameter, so both critical points of g lie in W.
            const double edge = r / 8;
            if (!signed_(gprime(osc, -r, -r + edge), sg) || !signed_(gprime(osc, r - edge, r), sg)) continue;
            // (P8): the extreme value of g' has the sign opposite to g''' on the whole gamma-edge of the box on the side where
            // it decreases (sg * sa < 0: the high-amplitude edge), so U = {sg * extreme(g') < 0} contains that edge and is
            // connected (each line of constant damping meets U in an interval ending on the edge).
            DrivenSineOscillator onEdge = osc;
            onEdge.amplitude = Interval(sg * sa < 0 ? osc.amplitude.hi : osc.amplitude.lo);
            bool edgeInU = false;
            for (int w = 0; w < 16 && !edgeInU; ++w)
                edgeInU = signed_(gprime(onEdge, -r + 2 * r * w / 16, -r + 2 * r * (w + 1) / 16), -sg);
            if (!edgeInU) continue;
            // Witness of three simple zeros at the census parameters: g alternates in sign at four abscissae (the sign of g(t)
            // is the sign of F1 on the whole segment {t} x [-rs, rs], which contains eta*(t) by (F3)).
            if (pts.size() < 3) continue;
            std::vector<double> xi;
            const IMat2 Minv = numerics::inverseEnclosure(b.frame);
            for (const auto& f : pts) {
                const IVec2 y = numerics::multiply(Minv, IVec2{Interval(wrap(f.x[0] - b.center[0])), Interval(f.x[1] - b.center[1])});
                xi.push_back(y[0].mid());
            }
            std::sort(xi.begin(), xi.end());
            const double gap = std::min(xi[1] - xi[0], xi[2] - xi[1]);
            const std::array<double, 4> t{xi[0] - 0.5 * gap, 0.5 * (xi[0] + xi[1]), 0.5 * (xi[1] + xi[2]), xi[2] + 0.5 * gap};
            if (!(gap > 0) || t[0] < -r || t[3] > r) continue;
            DrivenSineOscillator at = osc;
            at.beta = Interval(p.beta);
            at.amplitude = Interval(p.amplitude);
            int last = 0;
            bool alternates = true;
            for (const double tk : t) {
                MorseSmaleBlock seg = b;
                seg.center = {b.center[0] + tk * e0, b.center[1] + tk * e1};
                seg.radius = {0, rs};
                const auto si = frameImage(at, seg, false);
                const int sign = !si.ok ? 0 : si.image[0].lo > 0 ? 1 : si.image[0].hi < 0 ? -1 : 0;
                alternates = alternates && sign != 0 && sign != last;
                last = sign;
            }
            if (!alternates) continue;
            b.proved = true;
            b.contraction = aspect;
            b.unstable = g3;
            b.stable = gxA;
            break;
        }
    }
    (void)s;
    if (!b.proved) b.note = b.kind + " block conditions failed";
    return b;
}

}  // namespace dynsyslab::core::detail
