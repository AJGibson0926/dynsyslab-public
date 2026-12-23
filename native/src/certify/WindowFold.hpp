#pragma once
// The fold inequality at the saddle-node that opens the period-3 window on W^u (PROOFS-2026-12-19.md, H1D; Hypothesis of
// the window's fold in research/theory-compendium/HYPOTHESES.md): with f_u = R F, F = K(u / delta) on the unstable manifold
// of the doubling operator, the saddle-node (u*, x*) of f^3 (f^3(x*) = x*, (f^3)'(x*) = 1) lies in a certified box
// U x X and (f^3)'' != 0 on the whole box. The argument (interval arithmetic: Moore 1966; the fold normal form:
// Guckenheimer & Holmes 1983, sec. 3.4; unimodal background: de Melo & van Strien 1993):
//   (a) (f^3)'' excludes 0 on U x X, so g = (f^3)' - 1 is strictly monotone in x;
//   (b) g has opposite signs at the two ends of X for every u in U, so x_c(u) (g = 0) is unique in X;
//   (c) m(u) = e(x_c(u), u), e = f^3(x) - x, the extremum of e on X, has opposite signs at the two ends of U.
// Then m vanishes at some u* in U: (u*, x_c(u*)) is a saddle-node in the box and (f^3)'' != 0 there.
// Internal to CertifiedManifold.cpp (anonymous namespace: no exported symbols).
#include "Certificates.hpp"

#include <dynsyslab/core/CertifiedJets.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>

namespace dynsyslab::core::certify {
namespace {

// Value, first and second derivative along x of a composition.
struct Jet2 { Interval v, d, dd; };

// The k-th derivative of a series ball at an interval w, error ball by the Cauchy bound (as derivativeAt).
Interval foldDerivative(const Disk& D, const Ball& f, int k, Interval w) {
    Interval r(0);
    for (std::size_t i = f.a.size(); i-- > std::size_t(k);) {
        double m = 1; for (int j = 0; j < k; ++j) m *= double(i - std::size_t(j));
        r = r * w + f.a[i] * Interval(m);
    }
    double fact = 1; for (int j = 2; j <= k; ++j) fact *= j;
    if (f.err == 0) return r;
    return r + Interval(DD(0), up(mulUp(mulUp(f.err, fact), binomialSup(k, w.mag() / D.rho)) / D.weightLow(std::size_t(k))));
}

// F(y) = psi(y^2), psi(z) = 1 + z phi(z - c), composed with the jet y.
Jet2 foldF(const Disk& D, const Ball& phi, double c, const Jet2& y) {
    const Interval z = y.v * y.v, w = z - Interval(c);
    const Interval p0 = foldDerivative(D, phi, 0, w), p1 = foldDerivative(D, phi, 1, w), p2 = foldDerivative(D, phi, 2, w);
    const Interval s1 = p0 + z * p1, s2 = Interval(2) * p1 + z * p2;
    const Interval F = Interval(1) + z * p0, F1 = Interval(2) * y.v * s1, F2 = Interval(2) * s1 + Interval(4) * z * s2;
    return {F, F1 * y.d, F2 * y.d * y.d + F1 * y.dd};
}

// f^3 at x: f(x) = F(F(s x)) / s, s = F(1).
Jet2 foldF3(const Disk& D, const Ball& phi, double c, Interval x) {
    const Interval s = foldF(D, phi, c, {Interval(1), Interval(0), Interval(0)}).v;
    Jet2 y{x, Interval(1), Interval(0)};
    for (int i = 0; i < 3; ++i) {
        const Jet2 a = foldF(D, phi, c, foldF(D, phi, c, {s * y.v, s * y.d, s * y.dd}));
        y = {a.v / s, a.d / s, a.dd / s};
    }
    return y;
}

struct FoldResult { bool holds{false}; std::vector<Enclosure> boxes; std::string note; };

Enclosure foldEnclosure(double lo, double hi) {
    std::ostringstream t; t.precision(12); t << "[" << lo << ", " << hi << "]";
    return {lo, hi, t.str()};
}

// u0: the superstable parameter of the window (f^3(0) = 0); phiAt(U): phi of F = K(U / delta), valid for every u in U.
// A template on the callable: no std::function instantiation, nothing exported from the numerics DLL (LNK1189 limit).
template <class PhiAt>
FoldResult windowFold(const Disk& D, double c, const PhiAt& phiAt, double u0) {
    FoldResult r;
    const auto at = [&](double u, double x) { return foldF3(D, phiAt(Interval(u)), c, Interval(x)); };
    // x_c(u) by Newton on g = (f^3)' - 1, warm started; m(u) = e(x_c)
    const auto newton = [&](double u, double& x) {
        for (int i = 0; i < 40; ++i) {
            const Jet2 j = at(u, x);
            const double step = (j.d.mid() - 1) / j.dd.mid();
            x -= step;
            if (!std::isfinite(x) || std::abs(x) > 1) return false;
            if (std::abs(step) < 1e-15) break;
        }
        return true;
    };
    const auto m = [&](double u, double x) { const Jet2 j = at(u, x); return j.v.mid() - x; };
    double x0 = 1 / at(u0, 0).dd.mid();   // f^3 ~ a x^2 at the superstable parameter: (f^3)' = 1 at 1/(2a)
    if (!newton(u0, x0)) { r.note = "window fold: Newton for (f^3)' = 1 failed at the superstable parameter"; return r; }
    const double m0 = m(u0, x0);
    double ua = NAN, ub = NAN, xa = x0;
    for (int dir : {1, -1}) {
        double x = x0, u = u0, mu = m0;
        for (int k = 1; k <= 400 && std::isnan(ua); ++k) {
            const double un = u0 + dir * k * 1e-4;
            if (!newton(un, x)) break;
            const double mn = m(un, x);
            if (mn * mu <= 0) { ua = u; ub = un; xa = x; }
            u = un; mu = mn;
        }
    }
    if (std::isnan(ua)) { r.note = "window fold: no sign change of m(u) within 0.04 of the superstable parameter"; return r; }
    double ma = m(ua, xa);
    for (int i = 0; i < 50; ++i) {   // bisect to the saddle-node in floating point
        const double uc = 0.5 * (ua + ub);
        double x = xa;
        if (!newton(uc, x)) break;
        const double mc = m(uc, x);
        if (mc * ma > 0) { ua = uc; ma = mc; xa = x; } else ub = uc;
    }
    const double us = 0.5 * (ua + ub);
    double xs = xa;
    newton(us, xs);
    for (double du : {1e-6, 1e-5, 1e-4}) {
        const double uL = us - du, uH = us + du, rx = std::max(1e-3, 1e3 * du);
        const Ball phiU = phiAt(Interval(uL, uH));
        // (a) (f^3)'' on U x X, X cut into 64 pieces
        const int pieces = 64;
        double ddLo = INFINITY, ddHi = -INFINITY;
        for (int i = 0; i < pieces; ++i) {
            const Interval x(xs - rx + 2 * rx * i / pieces, xs - rx + 2 * rx * (i + 1) / pieces);
            const Jet2 j = foldF3(D, phiU, c, x);
            ddLo = std::min(ddLo, j.dd.lower()); ddHi = std::max(ddHi, j.dd.upper());
        }
        const bool verbose = std::getenv("DSL_CERT_VERBOSE") != nullptr;
        if (verbose) std::fprintf(stderr, "fold du %g rx %g: (f^3)'' in [%g, %g]\n", du, rx, ddLo, ddHi);
        if (!(ddLo > 0 || ddHi < 0)) continue;
        const int sigma = ddLo > 0 ? 1 : -1;
        // (b) g at the ends of X, for all u in U
        const Interval gL = foldF3(D, phiU, c, Interval(xs - rx)).d - Interval(1), gH = foldF3(D, phiU, c, Interval(xs + rx)).d - Interval(1);
        if (verbose) std::fprintf(stderr, "  g ends [%g, %g] [%g, %g]\n", gL.lower(), gL.upper(), gH.lower(), gH.upper());
        if (!((gL.upper() < 0 && gH.lower() > 0) || (gL.lower() > 0 && gH.upper() < 0))) continue;
        // (c) at the end where sigma m > 0: sigma e > 0 on all of X; at the other end a point with sigma e < 0
        double xL = xs, xH = xs;
        newton(uL, xL); newton(uH, xH);
        const double mL = m(uL, xL), mH = m(uH, xH);
        if (verbose) std::fprintf(stderr, "  m(uL) %g m(uH) %g\n", mL, mH);
        if (!(mL * mH < 0)) continue;
        const double uPos = sigma * mL > 0 ? uL : uH, uNeg = sigma * mL > 0 ? uH : uL, xNeg = sigma * mL > 0 ? xH : xL;
        const Ball phiPos = phiAt(Interval(uPos));
        bool allPos = true;
        double eMin = INFINITY;
        for (int i = 0; i < 4 * pieces && allPos; ++i) {
            const Interval x(xs - rx + 2 * rx * i / (4 * pieces), xs - rx + 2 * rx * (i + 1) / (4 * pieces));
            // mean-value form: e(X) in e(m) + (g(X)) (X - m); the naive f^3(X) - X loses the cancellation of slope 1
            const Interval mid(x.m);
            const Interval e = (foldF3(D, phiPos, c, mid).v - mid) + (foldF3(D, phiPos, c, x).d - Interval(1)) * (x - mid);
            const double se = sigma > 0 ? e.lower() : -e.upper();
            eMin = std::min(eMin, se);
            allPos = se > 0;
        }
        const Interval eNeg = foldF3(D, phiAt(Interval(uNeg)), c, Interval(xNeg)).v - Interval(xNeg);
        const bool neg = sigma > 0 ? eNeg.upper() < 0 : eNeg.lower() > 0;
        if (verbose) std::fprintf(stderr, "  sigma e min %g, far e [%g, %g]\n", eMin, eNeg.lower(), eNeg.upper());
        if (!allPos || !neg) continue;
        r.holds = true;
        r.boxes.push_back(foldEnclosure(uL, uH)); r.boxes.push_back(foldEnclosure(xs - rx, xs + rx));
        r.boxes.push_back(foldEnclosure(ddLo, ddHi)); r.boxes.push_back(foldEnclosure(gL.lower(), gL.upper()));
        r.boxes.push_back(foldEnclosure(gH.lower(), gH.upper())); r.boxes.push_back(foldEnclosure(eNeg.lower(), eNeg.upper()));
        std::ostringstream t; t.precision(10);
        t << "window fold: saddle-node of f^3 in u " << r.boxes[0].text << " x " << r.boxes[1].text << ", (f^3)'' in " << r.boxes[2].text
          << " (excludes 0), g at the ends " << r.boxes[3].text << " / " << r.boxes[4].text << ", sigma e >= " << eMin << " on X at u = " << uPos
          << ", e(" << xNeg << ") " << r.boxes[5].text << " at u = " << uNeg;
        r.note = t.str();
        return r;
    }
    std::ostringstream t; t.precision(12);
    t << "window fold: located the saddle-node near u = " << us << ", x = " << xs << " but the interval checks failed";
    r.note = t.str();
    return r;
}

}  // namespace
}  // namespace dynsyslab::core::certify
