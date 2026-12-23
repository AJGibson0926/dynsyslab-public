// Moving sink blocks for the Morse-Smale certificate (core/MorseSmaleCertificate.hpp): a sink block centred on the validated
// fixed-point curve p -> x*(p) over the parameter box, instead of one fixed block for all parameters.
//
// Step 1 (parametric Krawczyk; Krawczyk 1969, Computing 4:187; Neumaier 1990, Interval Methods for Systems of Equations,
// sec. 5.1): for X = c + [-d, d]^2 and C ~ (DP(c) - I)^-1,
//   K = c - C (P(c, Pi) - c - 2 pi k e1) + (I - C (DP(X, Pi) - I)) (X - c)  inside int X
// proves that for every p in Pi the map P_p has exactly one fixed point x*(p) (with winding k) in X.
// Step 2 (adapted norm): in the sink's frame M (real Jordan frame of the focus, or the eigenframe of a node) let A enclose
// M^-1 DP M over E x Pi, E = c + M [-(r + rho), r + rho]^2 with rho the frame radius of X - c. If |A|_inf < 1, then for every p
// the block D_p = x*(p) + M [-r, r]^2 lies in E, and P_p(D_p) - x*(p) = A_p (x - x*(p)) by the mean value theorem, so P_p maps
// D_p into itself with contraction |A|_inf: D_p is in the basin of x*(p). The fixed block c + M [-(r - rho), r - rho]^2 lies in
// every D_p, so it serves the cell graph as the sink's terminal block (cells whose images lie in it have no successors).
// Theory in docs/architecture/MORSE_SMALE_CERTIFICATE.md ("Moving sink blocks").
#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace dynsyslab::core::detail {
using namespace detail::ms;

namespace {
// P(c, Pi) - c - 2 pi k e1: the hull of the whole-period image of the point and of the composed slice images (both enclose it).
IVec2 pointResidual(const DrivenSineOscillator& osc, std::array<double, 2> c, int winding, int K) {
    LohnerSet point = LohnerSet::box({Interval(c[0]), Interval(c[1])});
    IVec2 h = detail::periodImage(osc, point).hull();
    try {
        LohnerSet s = point;
        for (int k = 0; k < K; ++k) s = sliceImage(sliceBox(osc, k, K), s);
        const IVec2 g = s.hull();
        if (std::getenv("MS_DEBUG"))
            std::fprintf(stderr, "moving sink: point image whole [%g,%g]x[%g,%g] sliced [%g,%g]x[%g,%g]\n", h[0].lo, h[0].hi, h[1].lo, h[1].hi,
                         g[0].lo, g[0].hi, g[1].lo, g[1].hi);
        for (int i = 0; i < 2; ++i) h[std::size_t(i)] = numerics::intersect(h[std::size_t(i)], g[std::size_t(i)]);
    } catch (const std::exception& ex) {
        if (std::getenv("MS_DEBUG")) std::fprintf(stderr, "moving sink: sliced point image failed: %s\n", ex.what());
    }
    const Interval shift = Interval(2.0 * winding) * numerics::piInterval();
    return {h[0] - shift - Interval(c[0]), h[1] - Interval(c[1])};
}
double frameRadius(const IMat2& Minv, double d) {
    const IVec2 y = numerics::multiply(Minv, IVec2{Interval(-d, d), Interval(-d, d)});
    return std::max(y[0].mag(), y[1].mag());
}
}  // namespace

namespace {
MorseSmaleBlock movingPiece(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int K) {
    MorseSmaleBlock b;
    b.kind = "sink";
    b.center = g.x;
    b.winding = g.winding;
    b.frame = g.frame;
    const bool debug = std::getenv("MS_DEBUG") != nullptr;
    // Step 1: Krawczyk box of the fixed-point curve.
    IVec2 res;
    try { res = pointResidual(osc, g.x, g.winding, K); } catch (const std::exception& ex) {
        b.note = std::string("moving sink: point image failed: ") + ex.what();
        return b;
    }
    double d = 0;
    bool krawczyk = false;
    MorseSmaleBlock X;
    X.center = g.x;
    X.winding = g.winding;
    X.frame = {1, 0, 0, 1};
    for (double grow = 4; grow <= 64 && !krawczyk; grow *= 2) {
        d = grow * std::max(res[0].mag(), res[1].mag()) + 1e-9;
        X.radius = {d, d};
        const FrameImage fx = frameImage(osc, X, true);
        if (!fx.ok) continue;
        const Mat2 Dm = midpoint(fx.jac);
        const IMat2 C = numerics::inverseEnclosure(Mat2{Dm[0] - 1, Dm[1], Dm[2], Dm[3] - 1});
        const Mat2 Cm = midpoint(C);
        const IMat2 DPI{fx.jac[0] - Interval(1), fx.jac[1], fx.jac[2], fx.jac[3] - Interval(1)};
        const IMat2 CD = numerics::multiply(IMat2{Interval(Cm[0]), Interval(Cm[1]), Interval(Cm[2]), Interval(Cm[3])}, DPI);
        const IMat2 R{Interval(1) - CD[0], -CD[1], -CD[2], Interval(1) - CD[3]};
        const IMat2 Cp{Interval(Cm[0]), Interval(Cm[1]), Interval(Cm[2]), Interval(Cm[3])};
        const IVec2 step = numerics::multiply(Cp, res);
        const IVec2 lin = numerics::multiply(R, IVec2{Interval(-d, d), Interval(-d, d)});
        const IVec2 k{lin[0] - step[0], lin[1] - step[1]};
        krawczyk = k[0].lo > -d && k[0].hi < d && k[1].lo > -d && k[1].hi < d;
        if (debug) std::fprintf(stderr, "moving sink: Krawczyk d %g K [%g,%g]x[%g,%g] %d\n", d, k[0].lo, k[0].hi, k[1].lo, k[1].hi, int(krawczyk));
    }
    if (!krawczyk) { b.note = "moving sink: Krawczyk test failed"; return b; }
    // Step 2: contraction in the adapted frame over E x Pi. Frames: the real Jordan frame (eigenframe), with its second column
    // scaled to balance a focus' rotation, then the Schur frame.
    const Mat2 eig = g.frame;
    const double n0 = std::hypot(eig[0], eig[2]);
    const Mat2 schur{eig[0] / n0, -eig[2] / n0, eig[2] / n0, eig[0] / n0};
    for (double r = radius; r >= 1e-4 && !b.proved; r *= 0.5) {
        for (const Mat2& F : {eig, schur}) {
            for (const double scale : {1.0, 0.5, 2.0, 0.1, 10.0}) {
                const Mat2 M{F[0], F[1] * scale, F[2], F[3] * scale};
                const double rho = frameRadius(numerics::inverseEnclosure(M), d);
                if (rho >= 0.5 * r) continue;
                MorseSmaleBlock E = b;
                E.frame = M;
                E.radius = {r + rho, r + rho};
                const FrameImage fe = frameImage(osc, E, true, r > 0.01 ? std::min(6, int(std::ceil(r / 0.01))) : 1);
                if (!fe.ok) continue;
                const double q = std::max(fe.jac[0].mag() + fe.jac[1].mag(), fe.jac[2].mag() + fe.jac[3].mag());
                if (debug) std::fprintf(stderr, "moving sink: r %g scale %g rho %g q %g\n", r, scale, rho, q);
                if (q < 1) {
                    b.proved = true;
                    b.frame = M;
                    b.radius = {r - rho, r - rho};
                    b.contraction = q;
                    b.note = "moving block: fixed-point curve within " + std::to_string(d) + " of the centre";
                    break;
                }
            }
            if (b.proved) break;
        }
    }
    if (!b.proved) b.note = "moving sink: no contraction in the adapted frame";
    return b;
}
}  // namespace

// The parameter box split into n x n pieces (n = 1, 2, 4, 8): the wrapping of the parameter intervals over one period grows
// faster than linearly with the box width, so pieces give far tighter enclosures. Each piece gets its own Krawczyk box and
// contraction frame around the same centre c. The terminal block c + M1 [-s, s]^2 (M1 the first piece's frame) lies in every
// piece's fixed block c + Mi [-ti, ti]^2 when |Mi^-1 M1|_inf s <= ti, so s = min ti / |Mi^-1 M1|_inf.
MorseSmaleBlock proveSinkMoving(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius, int K) {
    MorseSmaleBlock last;
    for (const int n : {1, 2, 4, 8}) {
        std::vector<MorseSmaleBlock> pieces;
        bool all = true;
        for (int i = 0; i < n && all; ++i)
            for (int j = 0; j < n && all; ++j) {
                DrivenSineOscillator o = osc;
                const double b0 = osc.beta.lo, b1 = osc.beta.hi, a0 = osc.amplitude.lo, a1 = osc.amplitude.hi;
                o.beta = Interval(i == 0 ? b0 : b0 + (b1 - b0) * i / n, i == n - 1 ? b1 : b0 + (b1 - b0) * (i + 1) / n);
                o.amplitude = Interval(j == 0 ? a0 : a0 + (a1 - a0) * j / n, j == n - 1 ? a1 : a0 + (a1 - a0) * (j + 1) / n);
                auto piece = movingPiece(o, g, radius, K);
                all = piece.proved;
                last = piece;
                pieces.push_back(piece);
            }
        if (std::getenv("MS_DEBUG")) std::fprintf(stderr, "moving sink: %d x %d pieces, proved %d (%s)\n", n, n, int(all), last.note.c_str());
        if (!all) continue;
        MorseSmaleBlock b = pieces[0];
        double s = 1e300, q = 0;
        for (const auto& p : pieces) {
            const IMat2 T = numerics::multiply(numerics::inverseEnclosure(p.frame), b.frame);
            s = std::min(s, p.radius[0] / std::max(T[0].mag() + T[1].mag(), T[2].mag() + T[3].mag()));
            q = std::max(q, p.contraction);
        }
        b.radius = {s, s};
        b.contraction = q;
        b.note = "moving block on " + std::to_string(n * n) + " parameter pieces";
        return b;
    }
    return last;
}
}  // namespace dynsyslab::core::detail
