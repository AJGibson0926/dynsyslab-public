// Fixed-point census and the block proofs of the Morse-Smale certificate (MorseSmaleCertificate.hpp): sink blocks, saddle
// blocks (cone conditions and a covering relation) and fold blocks. Theory: research/pendulum-atlas/MORSE-SMALE.md, section 3.
#include <dynsyslab/core/MorseSmaleCertificate.hpp>
#include <dynsyslab/core/CoveringRelations.hpp>
#include <dynsyslab/core/OscillatorJets.hpp>
#include "MorseSmaleInternal.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace dynsyslab::core {
namespace detail::ms {
using numerics::Interval;
using numerics::IMat2;
using numerics::IVec2;
using numerics::Mat2;

// ---- double-precision period map with its Jacobian (RK4; census only, never part of a proof) ----
struct Flow { double a, kappa, omega, phase, beta, amp; bool half; };
void field(const Flow& f, double t, const double* y, double* dy) {
    const double c = f.a * std::cos(y[0]);
    dy[0] = y[1];
    dy[1] = -f.beta * y[1] - f.a * std::sin(y[0]) + f.kappa * f.amp * std::cos(f.omega * t + f.phase);
    for (int k = 0; k < 2; ++k) { dy[2 + k] = y[4 + k]; dy[4 + k] = -f.beta * y[4 + k] - c * y[2 + k]; }
}
void periodMap(const Flow& f, const double x[2], double out[2], Mat2& J) {
    double y[6] = {x[0], x[1], 1, 0, 0, 1};   // columns of the variational matrix: (dx, dv) per initial direction
    const int n = 256;
    const double h = 2 * kPi / f.omega / n;
    const int steps = f.half ? n / 2 : n;   // G = S o phi_{T/2}: half the steps, then x, v -> -x, -v
    for (int i = 0; i < steps; ++i) {
        const double t = i * h;
        double k1[6], k2[6], k3[6], k4[6], z[6];
        field(f, t, y, k1);
        for (int j = 0; j < 6; ++j) z[j] = y[j] + 0.5 * h * k1[j];
        field(f, t + 0.5 * h, z, k2);
        for (int j = 0; j < 6; ++j) z[j] = y[j] + 0.5 * h * k2[j];
        field(f, t + 0.5 * h, z, k3);
        for (int j = 0; j < 6; ++j) z[j] = y[j] + h * k3[j];
        field(f, t + h, z, k4);
        for (int j = 0; j < 6; ++j) y[j] += h / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
    }
    const double sgn = f.half ? -1.0 : 1.0;
    out[0] = sgn * y[0];
    out[1] = sgn * y[1];
    J = {sgn * y[2], sgn * y[3], sgn * y[4], sgn * y[5]};   // row-major: d(x, v)_out / d(x, v)_in
}
double wrap(double x) { return x - 2 * kPi * std::floor((x + kPi) / (2 * kPi)); }

// Eigen (or real Jordan) frame of a 2x2 matrix, columns normalised; for real eigenvalues the first column belongs to the
// eigenvalue of larger modulus.
void frameOf(const Mat2& J, FixedPointGuess& g) {
    const double tr = J[0] + J[3], det = J[0] * J[3] - J[1] * J[2], disc = tr * tr / 4 - det;
    auto vec = [&](double mu, double out[2]) {
        double u0 = J[1], u1 = mu - J[0];
        if (std::abs(u0) + std::abs(u1) < 1e-14 * (1 + std::abs(mu))) { u0 = mu - J[3]; u1 = J[2]; }
        const double n = std::hypot(u0, u1);
        out[0] = u0 / n;
        out[1] = u1 / n;
    };
    if (disc >= 0) {
        const double r = std::sqrt(disc), m1 = tr / 2 + (tr >= 0 ? r : -r), m2 = m1 != 0 ? det / m1 : tr / 2 - r;
        g.mu1 = m1;
        g.mu2 = m2;
        g.complex = false;
        double e1[2], e2[2];
        vec(m1, e1);
        vec(m2, e2);
        g.frame = {e1[0], e2[0], e1[1], e2[1]};
    } else {
        const double re = tr / 2, im = std::sqrt(-disc);
        g.mu1 = re;
        g.mu2 = im;
        g.complex = true;
        // A v = mu v with v = (J[1], mu - J[0]): real Jordan frame [Re v, Im v].
        const double r0 = J[1], r1 = re - J[0], i1 = im, n = std::hypot(r0, r1) + std::abs(i1);
        g.frame = {r0 / n, 0.0, r1 / n, i1 / n};
    }
}

IMat2 point(const Mat2& m) { return {Interval(m[0]), Interval(m[1]), Interval(m[2]), Interval(m[3])}; }
OscillatorBox toBox(const DrivenSineOscillator& o) {
    OscillatorBox ob;
    ob.beta = o.beta;
    ob.amplitude = o.amplitude;
    ob.a = o.a;
    ob.kappa = o.kappa;
    ob.omega = o.omega;
    ob.phase = o.phase;
    ob.stepsPerPeriod = o.stepsPerPeriod;
    ob.order = o.order;
    if (o.halfPeriod) { ob.steps = o.stepsPerPeriod / 2; ob.reflect = true; }   // G = S o phi_{T/2}
    return ob;
}
// DP over a set and the parameter box in the second-order mean-value form: DP at the set's centre and the box's central
// parameters (thin, so the signed terms of the variational equation cancel), plus the second derivatives over the whole box
// times the offsets (as in FlipCurveSystem.cpp; enclosing DP directly over the box overestimates it many times; Moore,
// Kearfott & Cloud 2009, Introduction to Interval Analysis, sec. 6.2; Wilczak & Zgliczynski 2011 for the C^r-Lohner jets).
// Returned in the set's frame M (the set's basis): M^-1 DP M. The second-order term is contracted along the frame directions
// before the offsets enter, sum_j (M^-1 H_j M) rho_j with H_j = sum_l H_l M_lj, so the offsets are the frame radii and the
// strongly contracted row is not mixed with the expanded one by the interval products.
IMat2 meanValueJacobianPiece(const DrivenSineOscillator& osc, const LohnerSet& set, const IMat2& Minv) {
    OscillatorBox centre = toBox(osc);
    centre.beta = Interval(osc.beta.mid());
    centre.amplitude = Interval(osc.amplitude.mid());
    const PeriodJet Jc = enclosePeriodJet(centre, LohnerSet::box({Interval(set.center[0]), Interval(set.center[1])}), 2, 1);
    const PeriodJet Jb = enclosePeriodJet(toBox(osc), set, 4, 2);
    const IMat2 M = point(set.basis);
    auto frame = [&](const IMat2& D) { return numerics::multiply(numerics::multiply(Minv, D), M); };
    IMat2 Dc, H[4];
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c) {
            Dc[std::size_t(r * 2 + c)] = firstDerivative(Jc.map[std::size_t(r)], c);
            for (int l = 0; l < 4; ++l) H[l][std::size_t(r * 2 + c)] = secondDerivative(Jb.map[std::size_t(r)], c, l);
        }
    IMat2 out = frame(Dc);
    const std::array<Interval, 4> offset{set.radius[0], set.radius[1], osc.beta - Interval(osc.beta.mid()),
                                         osc.amplitude - Interval(osc.amplitude.mid())};
    for (int j = 0; j < 4; ++j) {
        IMat2 Hj;
        if (j < 2) {
            for (std::size_t k = 0; k < 4; ++k) Hj[k] = H[0][k] * M[std::size_t(j)] + H[1][k] * M[std::size_t(2 + j)];
        } else {
            Hj = H[j];
        }
        const IMat2 F = frame(Hj);
        for (std::size_t k = 0; k < 4; ++k) out[k] += F[k] * offset[std::size_t(j)];
    }
    return out;
}
// The hull over an n x n partition of the set (frame coordinates) of the piecewise mean-value enclosures: the error term is
// second order in the piece size, so pieces shrink the overestimate.
IMat2 meanValueJacobian(const DrivenSineOscillator& osc, const LohnerSet& set, int pieces, const IMat2& Minv) {
    IMat2 hullD{};
    bool first = true;
    for (int i = 0; i < pieces; ++i) {
        for (int j = 0; j < pieces; ++j) {
            LohnerSet piece = set;
            const double u0 = set.radius[0].lo + (set.radius[0].hi - set.radius[0].lo) * (i + 0.5) / pieces;
            const double u1 = set.radius[1].lo + (set.radius[1].hi - set.radius[1].lo) * (j + 0.5) / pieces;
            const double h0 = 0.5 * (set.radius[0].hi - set.radius[0].lo) / pieces, h1 = 0.5 * (set.radius[1].hi - set.radius[1].lo) / pieces;
            piece.center = {set.center[0] + set.basis[0] * u0 + set.basis[1] * u1, set.center[1] + set.basis[2] * u0 + set.basis[3] * u1};
            // The piece's centre is rounded: widen its radius by the rounding so that the pieces still cover the set.
            const double slack = 1e-12 * (1 + std::abs(u0) + std::abs(u1));
            piece.radius = {Interval(-h0 - slack, h0 + slack), Interval(-h1 - slack, h1 + slack)};
            const IMat2 D = meanValueJacobianPiece(osc, piece, Minv);
            for (int k = 0; k < 4; ++k) hullD[std::size_t(k)] = first ? D[std::size_t(k)] : numerics::hull(hullD[std::size_t(k)], D[std::size_t(k)]);
            first = false;
        }
    }
    return hullD;
}
// The block's Lohner set c + M [-r0, r0] x [-r1, r1] and its frame Jacobian M^-1 DP M over the block and the parameter box.
FrameImage frameImage(const DrivenSineOscillator& osc, const MorseSmaleBlock& b, bool derivative, int pieces) {
    FrameImage out;
    LohnerSet set;
    set.center = {b.center[0], b.center[1]};
    set.basis = b.frame;
    set.radius = {Interval(-b.radius[0], b.radius[0]), Interval(-b.radius[1], b.radius[1])};
    try {
        const LohnerSet image = detail::periodImage(osc, set);
        const IMat2 Minv = numerics::inverseEnclosure(b.frame);
        const auto h = image.hull();
        const Interval shift = Interval(2.0 * b.winding) * numerics::piInterval();
        out.image = numerics::multiply(Minv, IVec2{h[0] - shift - Interval(b.center[0]), h[1] - Interval(b.center[1])});
        if (derivative) out.jac = meanValueJacobian(osc, set, pieces, Minv);
        out.ok = true;
    } catch (const std::exception& ex) {
        if (std::getenv("MS_DEBUG"))
            std::fprintf(stderr, "frame image failed (%s): c %g %g frame %g %g %g %g r %g %g\n", ex.what(), b.center[0], b.center[1],
                         b.frame[0], b.frame[1], b.frame[2], b.frame[3], b.radius[0], b.radius[1]);
    }
    return out;
}
}  // namespace detail::ms
using namespace detail::ms;

namespace detail {
LohnerSet periodImage(const DrivenSineOscillator& osc, const LohnerSet& set) {
    // G: the mean-value image in the state and both parameters of the reflected half-period segment (MorseSmaleSlices.cpp).
    if (osc.halfPeriod) return ms::sliceImage(ms::sliceBox(osc, 0, 1), set);
    auto area = [](const LohnerSet& l) {
        const auto h = l.hull();
        const double w = h[0].hi - h[0].lo, v = h[1].hi - h[1].lo;
        return std::isfinite(w) && std::isfinite(v) ? w * v : std::numeric_limits<double>::infinity();
    };
    LohnerSet best;
    double bestArea = std::numeric_limits<double>::infinity();
    try {
        best = enclosePeriodFamily(osc, set.hull(), osc.amplitude.mid()).at(osc.amplitude);
        bestArea = area(best);
    } catch (const std::exception&) {}
    if (bestArea > 1e-2) {
        const LohnerSet jet = enclosePeriodJet(toBox(osc), set, 2, 1).image;
        if (area(jet) < bestArea) { best = jet; bestArea = area(jet); }
    }
    if (!std::isfinite(bestArea) || bestArea > 1e6) throw std::runtime_error("periodImage: the enclosure diverged");
    return best;
}

DrivenSineOscillator morseSmaleOscillator(const MorseSmaleSettings& s, Interval beta, Interval amplitude) {
    DrivenSineOscillator o;
    o.beta = beta;
    o.amplitude = amplitude;
    o.a = s.a;
    o.kappa = s.kappa;
    o.omega = s.omega;
    o.phase = s.phase;
    o.halfPeriod = s.halfPeriod;
    // Adaptive steps: x turns by at most about maxStepAngle per step, |x'| bounded by the absorbing band and the forcing
    // scale sqrt(a + kappa A); a multiple of 8 at least the setting.
    const auto band = absorbingBand(s, beta, amplitude);
    const double speed = std::max(std::abs(band[0]), std::abs(band[1])) + std::sqrt(s.a + s.kappa * std::abs(amplitude.hi));
    const auto need = std::size_t(std::ceil(2 * kPi * speed / (s.omega * s.maxStepAngle)));
    // A multiple of 8; of 16 for G, so that half a period is a multiple of 8 steps and cuts into 2, 4 or 8 slices of whole steps.
    const std::size_t unit = s.halfPeriod ? 16 : 8;
    o.stepsPerPeriod = std::max((s.stepsPerPeriod + unit - 1) / unit * unit, (need + unit - 1) / unit * unit);
    o.order = s.order;
    return o;
}

std::array<double, 2> absorbingBand(const MorseSmaleSettings& s, Interval beta, Interval amplitude) {
    // w(0) = kappa A (beta cos phase + omega sin phase) / (beta^2 + omega^2): the response of w' = -beta w + kappa A cos(omega t +
    // phase) at t = 0 (= t = T). With z = x' - w, |z| <= W is entered by every orbit and kept, for W > a / beta (MORSE-SMALE.md,
    // the absorbing band lemma); W is taken 2% above a / beta_lo.
    const Interval w0 = Interval(s.kappa) * amplitude * (beta * Interval(std::cos(s.phase)) + Interval(s.omega * std::sin(s.phase))) /
                        (beta * beta + Interval(s.omega * s.omega));
    const double W = 1.02 * s.a / beta.lo;
    return {w0.lo - W, w0.hi + W};
}

bool cellInBlock(const MorseSmaleBlock& b, const IVec2& cell, bool strict) {
    const IMat2 Minv = numerics::inverseEnclosure(b.frame);
    for (int k = -1; k <= 1; ++k) {
        const IVec2 d{cell[0] + Interval(2.0 * k) * numerics::piInterval() - Interval(b.center[0]), cell[1] - Interval(b.center[1])};
        const IVec2 y = numerics::multiply(Minv, d);
        bool in = true;
        for (int i = 0; i < 2; ++i) {
            const double r = b.radius[std::size_t(i)];
            in = in && (strict ? (y[std::size_t(i)].lo > -r && y[std::size_t(i)].hi < r) : (y[std::size_t(i)].lo >= -r && y[std::size_t(i)].hi <= r));
        }
        if (in) return true;
    }
    return false;
}

MorseSmaleBlock proveSink(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius) {
    MorseSmaleBlock b;
    b.kind = "sink";
    b.center = g.x;
    b.winding = g.winding;
    b.frame = g.frame;
    // Frames tried: the eigenframe (real Jordan frame for a focus), the Schur frame (weak eigenvector and its normal), the
    // identity; each with its second column scaled by 1, 0.1 and 10 (a weighted sup norm).
    const Mat2 eig = g.frame;
    const double n0 = std::hypot(eig[0], eig[2]);
    const Mat2 schur{eig[0] / n0, -eig[2] / n0, eig[2] / n0, eig[0] / n0};
    const std::array<Mat2, 3> frames{eig, schur, Mat2{1, 0, 0, 1}};
    for (double r = radius; r >= 1e-4 && !b.proved; r *= 0.5) {
        for (std::size_t f = 0; f < frames.size() && !b.proved; ++f) {
            for (const double scale : {1.0, 0.1, 10.0}) {
                b.frame = {frames[f][0], frames[f][1] * scale, frames[f][2], frames[f][3] * scale};
                b.radius = {r, r};
                const auto fi = frameImage(osc, b, true, r > 0.01 ? std::min(6, int(std::ceil(r / 0.01))) : 1);
                if (!fi.ok) continue;
                // P(D) inside the open block, and the frame Jacobian a contraction in the sup norm (row sums of magnitudes).
                const bool inside = fi.image[0].lo > -r && fi.image[0].hi < r && fi.image[1].lo > -r && fi.image[1].hi < r;
                const double q = std::max(fi.jac[0].mag() + fi.jac[1].mag(), fi.jac[2].mag() + fi.jac[3].mag());
                if (std::getenv("MS_DEBUG"))
                    std::fprintf(stderr, "sink r %g frame %zu scale %g inside %d [%g,%g]x[%g,%g] q %g jac [%g,%g] [%g,%g] [%g,%g] [%g,%g]\n", r, f, scale,
                                 int(inside), fi.image[0].lo, fi.image[0].hi, fi.image[1].lo, fi.image[1].hi, q, fi.jac[0].lo, fi.jac[0].hi, fi.jac[1].lo, fi.jac[1].hi, fi.jac[2].lo, fi.jac[2].hi,
                                 fi.jac[3].lo, fi.jac[3].hi);
                if (inside && q < 1) { b.proved = true; b.contraction = q; break; }
            }
        }
    }
    if (!b.proved) { b.frame = g.frame; b.note = "no trapping contraction block"; }
    return b;
}


MorseSmaleBlock proveSaddle(const DrivenSineOscillator& osc, const FixedPointGuess& g, double radius) {
    MorseSmaleBlock b;
    b.kind = "saddle";
    b.center = g.x;
    b.winding = g.winding;
    b.frame = g.frame;
    for (double r = radius; r >= 1e-5 && !b.proved; r *= 0.5) {
        b.radius = {r, r};
        const auto fi = frameImage(osc, b, true, r > 0.004 ? std::min(8, int(std::ceil(r / 0.004))) : 1);
        if (!fi.ok) continue;
        double aspect = 0;
        if (std::getenv("MS_DEBUG"))
            std::fprintf(stderr, "saddle r %g jac [%g,%g] [%g,%g] [%g,%g] [%g,%g]\n", r, fi.jac[0].lo, fi.jac[0].hi, fi.jac[1].lo,
                         fi.jac[1].hi, fi.jac[2].lo, fi.jac[2].hi, fi.jac[3].lo, fi.jac[3].hi);
        for (const double k : {1.0, 3.0, 10.0, 30.0, 100.0, 0.3, 0.1}) {
            const auto c = cones(fi.jac, k);
            if (c.unstableInvariant && c.stableBackward && c.expansion > 1) { aspect = k; break; }
        }
        if (aspect == 0) continue;
        // Existence: the block covers itself, B =P=> B (Zgliczynski & Gidea 2004), which gives a fixed point in B.
        HSet h;
        h.center = b.center;
        h.frame = {b.frame[0] * r, b.frame[1] * r, b.frame[2] * r, b.frame[3] * r};
        // Edge pieces are mapped in the family form (the amplitude as a Lohner coordinate), from their hull boxes.
        const ValidatedSetMap family = [osc](const LohnerSet& piece) {
            return detail::periodImage(osc, piece);
        };
        const auto cov = checkCoverings(family, h, {h}, {Interval(2.0 * b.winding) * numerics::piInterval()});
        if (cov.outcomes.empty() || !cov.outcomes[0].proved) continue;
        b.proved = true;
        b.contraction = aspect;
        const auto c = cones(fi.jac, aspect);
        b.unstable = Interval(c.expansion, std::max(c.expansion, fi.jac[0].mag() + aspect * fi.jac[1].mag()));
        b.stable = Interval(-c.theta, c.theta);
    }
    if (!b.proved) b.note = "cone or covering test failed";
    return b;
}

}  // namespace detail

std::vector<FixedPointGuess> periodOneCensus(const MorseSmaleSettings& s, double beta, double amplitude) {
    const Flow f{s.a, s.kappa, s.omega, s.phase, beta, amplitude, s.halfPeriod};
    const auto band = detail::absorbingBand(s, Interval(beta), Interval(amplitude));
    std::vector<FixedPointGuess> found;
    const int nt = 36, nw = 8;
    for (int k = -s.windings; k <= s.windings; ++k) {
        for (int i = 0; i < nt; ++i) {
            for (int j = 0; j < nw; ++j) {
                double x[2] = {-kPi + (i + 0.5) * 2 * kPi / nt, band[0] + (j + 0.5) * (band[1] - band[0]) / nw};
                bool ok = false;
                Mat2 J{};
                for (int it = 0; it < 40; ++it) {
                    double y[2];
                    periodMap(f, x, y, J);
                    const double r0 = y[0] - x[0] - 2 * kPi * k, r1 = y[1] - x[1];
                    if (!std::isfinite(r0) || !std::isfinite(r1)) break;
                    const double a = J[0] - 1, b = J[1], c = J[2], d = J[3] - 1, det = a * d - b * c;
                    if (std::abs(det) < 1e-14) break;
                    double dx = -(d * r0 - b * r1) / det, dv = -(-c * r0 + a * r1) / det;
                    const double n = std::hypot(dx, dv);
                    if (n > 0.5) { dx *= 0.5 / n; dv *= 0.5 / n; }
                    x[0] += dx;
                    x[1] += dv;
                    if (std::hypot(r0, r1) < 1e-11) { ok = true; break; }
                }
                if (!ok) continue;
                x[0] = wrap(x[0]);
                double y[2];
                periodMap(f, x, y, J);
                // The winding of the wrapped representative: P(x - 2 pi m) = P(x) - 2 pi m keeps k, but G(x - 2 pi m) = G(x) + 2 pi m
                // (S reverses the lift), so k changes by 2 m. Read it off the image.
                const int kw = int(std::lround((y[0] - x[0]) / (2 * kPi)));
                bool dup = false;
                for (const auto& g : found) dup = dup || (g.winding == kw && std::hypot(wrap(g.x[0] - x[0]), g.x[1] - x[1]) < 1e-6);
                if (dup) continue;
                FixedPointGuess g;
                g.x = {x[0], x[1]};
                g.winding = kw;
                g.beta = beta;
                g.amplitude = amplitude;
                frameOf(J, g);
                found.push_back(g);
            }
        }
    }
    return found;
}

}  // namespace dynsyslab::core
