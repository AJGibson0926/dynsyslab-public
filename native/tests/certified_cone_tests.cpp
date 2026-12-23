// Tests and gate of hypothesis H1 (CertifiedCone.cpp, PLANAR_QUANTITATIVE.md section Q.6): the pair algebra, the
// non-symmetric renormalization R f = f(f(s x)) / s against its fixed point g (Lanford 1982, Bull. Amer. Math. Soc. 6:427),
// its first and second derivatives against difference quotients, the spectrum of the truncated DR(g) (delta, then 1/alpha),
// and the cone certificate itself (mean-value form, CertifiedConeSecond.cpp).
//   dynsyslab_certified_cone_tests [L [lambda=LAMBDA] r1 r1 ...]   prints the certificate for each r1 with the tail weight
//   LAMBDA (default 1), and the constant c2sharp of the coupling bound for rho_out = 2.2 (the gate behind Chapter Q).
// The first output line records the provenance of the rows (build commit, whether the tree was modified, and the SHA-256 of the
// manifest of the cone sources, native/CMakeLists.txt); tools/hr/emit_hr_constants.py checks it. The referee tests of
// 2026-12-21 (research/theory-compendium/REFEREE-CONE-LAYER-2026-12-21.md): an analytic map whose D^2R is known exactly, a
// negative control, and a sampling test of the Lipschitz rates A, B, C, D against DR(f) - DR(g) at points of the box.
#include "../src/certify/Certificates.hpp"
#include "../src/certify/PairSeries.hpp"

#include <dynsyslab/core/BuildInfo.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace dynsyslab::core::certify;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

// x * x = z in the pair algebra, and the pair norm is submultiplicative on an example.
void pairAlgebra() {
    const Setup s = defaultSetup(12);
    const PairDisk P(s.A.D, s.k.c);
    const Pair xx = P.mul(P.x(), P.x());
    require(std::abs(xx.e.a[0].mid() - s.k.c) < 1e-15 && std::abs(xx.e.a[1].mid() - 1) < 1e-15 && P.D.norm(xx.o) < 1e-200, "x^2 = z");
    require(P.R * P.R >= s.k.c + s.A.D.rho, "R^2 >= c + rho");
    Pair a(s.A.D.constant(Interval(0.3)), s.A.D.variable()), b(s.A.D.variable(), s.A.D.constant(Interval(-0.2)));
    require(P.norm(P.mul(a, b)) <= P.norm(a) * P.norm(b) * (1 + 1e-12), "pair norm submultiplicative");
}

double maxMid(const Ball& b) { double m = 0; for (const auto& x : b.a) m = std::max(m, std::abs(x.mid())); return m; }

void fixedPointAndDerivative(const Setup& s, const Ball& g) {
    const MapPair fg{g, Ball(s.L)};
    const MapPair Rg = renormalizePair(s, fg);
    double d = 0;
    for (std::size_t i = 0; i < s.L; ++i) d = std::max(d, std::abs(Rg.phi.a[i].mid() - g.a[i].mid()));
    require(d < 1e-12 && maxMid(Rg.beta) < 1e-25, "R g = g on pairs");
    // Direction with both parts; difference quotient of R in double-double midpoints.
    std::vector<double> hp(s.L, 0.0), hb(s.L, 0.0);
    for (std::size_t i = 0; i < s.L; ++i) { hp[i] = 0.3 / double(i + 1) / std::pow(1.5, double(i)); hb[i] = (i % 2 ? -0.2 : 0.25) / std::pow(1.5, double(i)); }
    const MapPair dR = renormalizePairDerivative(s, fg, hp, hb);
    const double t = 1e-7;
    MapPair plus = fg, minus = fg;
    plus.beta = Ball(s.L); minus.beta = Ball(s.L);
    for (std::size_t i = 0; i < s.L; ++i) {
        plus.phi.a[i] += Interval(t * hp[i]); minus.phi.a[i] -= Interval(t * hp[i]);
        plus.beta.a[i] = Interval(t * hb[i]); minus.beta.a[i] = Interval(-t * hb[i]);
    }
    const MapPair Rp = renormalizePair(s, plus), Rm = renormalizePair(s, minus);
    double err = 0, size = 0;
    for (std::size_t i = 0; i < s.L; ++i) {
        const double fdP = (Rp.phi.a[i].mid() - Rm.phi.a[i].mid()) / (2 * t), fdB = (Rp.beta.a[i].mid() - Rm.beta.a[i].mid()) / (2 * t);
        err = std::max({err, std::abs(fdP - dR.phi.a[i].mid()), std::abs(fdB - dR.beta.a[i].mid())});
        size = std::max({size, std::abs(fdP), std::abs(fdB)});
    }
    std::cout << "derivative vs difference quotient: " << err << " (scale " << size << ")\n";
    require(err < 1e-8 * std::max(1.0, size), "DR(g) h matches the difference quotient");
    // D^2R(g)[k, h] against the difference quotient of DR(g +- t k) h, k with both parts.
    MapPair k{Ball(s.L), Ball(s.L)};
    for (std::size_t i = 0; i < s.L; ++i) {
        k.phi.a[i] = Interval((i % 3 ? 0.2 : -0.3) / std::pow(1.6, double(i)));
        k.beta.a[i] = Interval(0.15 / double(i + 1) / std::pow(1.5, double(i)));
    }
    const MapPair d2 = renormalizePairSecond(s, fg, k, hp, hb);
    MapPair kp = fg, km = fg;
    kp.beta = Ball(s.L); km.beta = Ball(s.L);
    for (std::size_t i = 0; i < s.L; ++i) {
        kp.phi.a[i] += Interval(t * k.phi.a[i].mid()); km.phi.a[i] -= Interval(t * k.phi.a[i].mid());
        kp.beta.a[i] = Interval(t * k.beta.a[i].mid()); km.beta.a[i] = Interval(-t * k.beta.a[i].mid());
    }
    const MapPair Dp = renormalizePairDerivative(s, kp, hp, hb), Dm = renormalizePairDerivative(s, km, hp, hb);
    double err2 = 0, size2 = 0;
    for (std::size_t i = 0; i < s.L; ++i) {
        const double fdP = (Dp.phi.a[i].mid() - Dm.phi.a[i].mid()) / (2 * t), fdB = (Dp.beta.a[i].mid() - Dm.beta.a[i].mid()) / (2 * t);
        err2 = std::max({err2, std::abs(fdP - d2.phi.a[i].mid()), std::abs(fdB - d2.beta.a[i].mid())});
        size2 = std::max({size2, std::abs(fdP), std::abs(fdB)});
    }
    std::cout << "second derivative vs difference quotient: " << err2 << " (scale " << size2 << ")\n";
    require(err2 < 1e-8 * std::max(1.0, size2), "D^2R(g)[k, h] matches the difference quotient");
    // The enclosure of D^2R over a small ball contains D^2R(g).
    MapPair ball = fg;
    ball.phi.err = 1e-6; ball.beta.err = 1e-6;
    const MapPair d2b = renormalizePairSecond(s, ball, k, hp, hb);
    for (std::size_t i = 0; i < s.L; ++i)
        require(d2b.phi.a[i].contains(d2.phi.a[i].mid()) && d2b.beta.a[i].contains(d2.beta.a[i].mid()), "D^2R over a ball encloses D^2R(g)");
}

// A map with exactly known second derivatives: f_a(x) = 1 + a x^2 (phi = a, beta = 0), s = 1 + a, y = f_a(s x) = 1 + a s^2 z,
// R f_a = (1 + a y^2) / s, so D^2R(f_a)[k, k] for k = (phi = 1) is d^2/da^2 of (1 + a y^2) / s, computed in exact rational jets
// (Python Fractions; hi + lo are the double-double halves of the exact value) at a = -29/20. The enclosure must contain it.
Interval atMode(const Ball& b, std::size_t i) { return i < b.a.size() ? b.a[i] : Interval(0); }
struct ExactPoint { double z, hi, lo; };
void syntheticSecondDerivative(const Setup& s) {
    const ExactPoint exact[] = {{0.3, -2.518108125, -8.057554623519536e-17}, {0.9, 1.457026875, 5.641709321935195e-17},
                                {1.0, 3.2876875, -9.592326932761352e-17}};
    const std::size_t L = s.L;
    MapPair f{Ball(L), Ball(L)}, k{Ball(L), Ball(L)};
    // -1.45 is not a binary64 number; the reference is for a = -29/20, so f gets a radius of 1e-15 that contains it.
    f.phi.a[0] = Interval(-1.45); f.phi.a[0].r = 1e-15;
    k.phi.a[0] = Interval(1);
    std::vector<double> hp(L, 0.0), hb(L, 0.0);
    hp[0] = 1;
    const MapPair d2 = renormalizePairSecond(s, f, k, hp, hb);
    require(d2.phi.err < 1e-9 && d2.beta.err < 1e-9, "synthetic map: the enclosure of D^2R is not vacuous");
    double worst = 0;
    for (const auto& e : exact) {
        const Interval v = s.A.D.eval(d2.phi, Interval(e.z - s.k.c)) * Interval(e.z);   // z * phi_out(z)
        const DD ref(e.hi, e.lo);
        const double gap = std::abs((v.m - ref).hi);
        // the radius of f (1e-15) widens the enclosure by ~|D^3R| 1e-15: the exact value must lie inside, and not by a large margin
        require(gap <= v.r * (1 - 1e-15), "synthetic map: the exact D^2R value lies in the enclosure");
        require(v.r < 1e-6, "synthetic map: the enclosure is narrow");
        require(gap < 1e-12, "synthetic map: the midpoint matches the exact D^2R value");
        worst = std::max(worst, v.r);
        // negative control: a reference moved by 1e-6 (or by the radius times 1e3) must be rejected
        const DD wrong(e.hi + 1e-6, e.lo);
        require(std::abs((v.m - wrong).hi) > v.r, "negative control: a wrong reference is rejected");
        // the beta part of D^2R(f_a)[k, k] is exactly zero (an even map stays even)
        require(d2.beta.a.empty() || atMode(d2.beta, 0).mag() < 1e-12, "synthetic map: the odd part of D^2R stays zero");
    }
    std::printf("synthetic map f = 1 + a x^2, a = -1.45: D^2R[k, k] enclosed at 3 points, widest radius %.3g\n", worst);
}

// D^2R(f)[k, h] at a non-even map f away from the fixed point (beta != 0, phi != g): the terms of the second derivative that
// vanish at f = g (the odd parts of f', f'(sx), y) are exercised, against the difference quotient of DR(f +- t k) h.
void secondDerivativeOffTheFixedPoint(const Setup& s, const Ball& g) {
    const std::size_t L = s.L;
    MapPair f{g, Ball(L)}, k{Ball(L), Ball(L)};
    std::vector<double> hp(L, 0.0), hb(L, 0.0);
    for (std::size_t i = 0; i < L; ++i) {
        f.phi.a[i] += Interval(0.02 * ((i % 2) ? -1.0 : 1.0) / std::pow(1.5, double(i)));
        f.beta.a[i] = Interval(0.03 / double(i + 1) / std::pow(1.5, double(i)));
        k.phi.a[i] = Interval((i % 3 ? 0.2 : -0.3) / std::pow(1.6, double(i)));
        k.beta.a[i] = Interval((i % 2 ? -0.25 : 0.15) / std::pow(1.5, double(i)));
        hp[i] = 0.3 / double(i + 1) / std::pow(1.5, double(i)); hb[i] = (i % 2 ? -0.2 : 0.25) / std::pow(1.5, double(i));
    }
    const MapPair d2 = renormalizePairSecond(s, f, k, hp, hb);
    const double t = 1e-6;
    MapPair kp = f, km = f;
    for (std::size_t i = 0; i < L; ++i) {
        kp.phi.a[i] += Interval(t * k.phi.a[i].mid()); km.phi.a[i] -= Interval(t * k.phi.a[i].mid());
        kp.beta.a[i] += Interval(t * k.beta.a[i].mid()); km.beta.a[i] -= Interval(t * k.beta.a[i].mid());
    }
    const MapPair Dp = renormalizePairDerivative(s, kp, hp, hb), Dm = renormalizePairDerivative(s, km, hp, hb);
    double err = 0, size = 0, oddSize = 0;
    for (std::size_t i = 0; i < L; ++i) {
        const double fdP = (Dp.phi.a[i].mid() - Dm.phi.a[i].mid()) / (2 * t), fdB = (Dp.beta.a[i].mid() - Dm.beta.a[i].mid()) / (2 * t);
        err = std::max({err, std::abs(fdP - d2.phi.a[i].mid()), std::abs(fdB - d2.beta.a[i].mid())});
        size = std::max({size, std::abs(fdP), std::abs(fdB)});
        oddSize = std::max(oddSize, std::abs(fdB));
    }
    std::printf("second derivative at a non-even map off g vs difference quotient: %.3g (scale %.3g, odd part %.3g)\n", err, size, oddSize);
    require(oddSize > 1e-3, "off-fixed-point test: the odd part of D^2R is exercised");
    require(err < 1e-7 * std::max(1.0, size), "D^2R(f)[k, h] at a non-even map matches the difference quotient");
}

// Negative control of the finite-difference test: D^2R(g)[k, h] must NOT match the difference quotient taken along another
// direction k' (the test has power: its tolerance of 1e-8 would catch a swapped or scaled tangent).
void negativeControl(const Setup& s, const Ball& g) {
    const std::size_t L = s.L;
    const MapPair fg{g, Ball(L)};
    MapPair k{Ball(L), Ball(L)}, k2{Ball(L), Ball(L)};
    std::vector<double> hp(L, 0.0), hb(L, 0.0);
    for (std::size_t i = 0; i < L; ++i) {
        k.phi.a[i] = Interval((i % 3 ? 0.2 : -0.3) / std::pow(1.6, double(i)));
        k.beta.a[i] = Interval(0.15 / double(i + 1) / std::pow(1.5, double(i)));
        k2.phi.a[i] = k.phi.a[i] * Interval(1.01);   // a 1 percent scaling of the direction
        k2.beta.a[i] = k.beta.a[i];
        hp[i] = 0.3 / double(i + 1) / std::pow(1.5, double(i)); hb[i] = (i % 2 ? -0.2 : 0.25) / std::pow(1.5, double(i));
    }
    const MapPair d2 = renormalizePairSecond(s, fg, k, hp, hb);
    const double t = 1e-7;
    MapPair kp = fg, km = fg;
    kp.beta = Ball(L); km.beta = Ball(L);
    for (std::size_t i = 0; i < L; ++i) {
        kp.phi.a[i] += Interval(t * k2.phi.a[i].mid()); km.phi.a[i] -= Interval(t * k2.phi.a[i].mid());
        kp.beta.a[i] = Interval(t * k2.beta.a[i].mid()); km.beta.a[i] = Interval(-t * k2.beta.a[i].mid());
    }
    const MapPair Dp = renormalizePairDerivative(s, kp, hp, hb), Dm = renormalizePairDerivative(s, km, hp, hb);
    double err = 0;
    for (std::size_t i = 0; i < L; ++i)
        err = std::max({err, std::abs((Dp.phi.a[i].mid() - Dm.phi.a[i].mid()) / (2 * t) - d2.phi.a[i].mid()),
                        std::abs((Dp.beta.a[i].mid() - Dm.beta.a[i].mid()) / (2 * t) - d2.beta.a[i].mid())});
    std::printf("negative control: D^2R along k against the difference quotient along 1.01 k: mismatch %.3g (must exceed 1e-4)\n", err);
    require(err > 1e-4, "negative control: a mismatched tangent is detected");
}

// Samples the Lipschitz rates A, B, C, D of a certificate (c.rateA ... in the output rows): at points f = g + u v + w of the box
// ({|u| <= r1, N(w) <= r1}, w in the head modes) the columns h = T e_j satisfy, in the adapted coordinates y = M h, 
//   |u(DR(f)h - DR(g)h)| <= rate_u omega_j r1,   N_E(DR(f)h - DR(g)h) <= rate_E omega_j r1,
// rate_u = A (j = 0) or B (j >= 1), rate_E = C (j = 0) or D (j >= 1), u = omega_0 y_0 and N_E = sum_{i>=1} omega_i |y_i|. These
// are the rows A, B, C, D that HR_UPPER_BOUND takes as L2. The sampled ratio (observed / rate) must not exceed 1; and the
// rates must not be vacuous in the other direction (ratio above 1e-4 for the worst sample, with D^2R about r1-independent).
void sampleRates(const Setup& s, const Ball& g, const ConeCertificate& c, int samples, const char* label) {
    const std::size_t L = s.L, n = 2 * L;
    const Matrix& M = c.adaptedM;
    const Matrix Minv = inverseOf(M);
    const auto head = [&](const MapPair& m) { std::vector<double> x(n); for (std::size_t i = 0; i < L; ++i) { x[i] = atMode(m.phi, i).mid(); x[L + i] = atMode(m.beta, i).mid(); } return x; };
    const auto adapted = [&](const std::vector<double>& x) { std::vector<double> y(n, 0.0); for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) y[i] += M[i][j] * x[j]; return y; };
    const double r = c.r1;
    std::mt19937 rng(20261221);
    std::uniform_real_distribution<double> unit(-1, 1);
    double worstRatio[4] = {0, 0, 0, 0};   // A, B, C, D
    const std::size_t columns[] = {0, 1, 2, 3, 5, 8, n / 2, n / 2 + 1, n - 1};
    // the base derivative at g, for every sampled column
    std::vector<std::vector<double>> hcol(n), base(n);
    const MapPair fg{g, Ball(L)};
    for (const std::size_t j : columns) {
        std::vector<double> hp(L), hb(L);
        for (std::size_t i = 0; i < L; ++i) { hp[i] = Minv[i][j]; hb[i] = Minv[L + i][j]; }
        hcol[j] = hp; hcol[j].insert(hcol[j].end(), hb.begin(), hb.end());
        base[j] = head(renormalizePairDerivative(s, fg, hp, hb));
    }
    for (int sample = 0; sample < samples; ++sample) {
        // u = +-r (extremal) or random; w in E: y_0 = 0, random head coordinates scaled to N(w) = sum_{i >= 1} omega_i |y_i| = r,
        // for half the samples concentrated on a few modes.
        std::vector<double> y(n, 0.0);
        double nrm = 0;
        for (std::size_t i = 1; i < n; ++i) { if (sample % 2 == 1 && i > 6) continue; y[i] = unit(rng); nrm += c.omega[i] * std::abs(y[i]); }
        for (auto& v : y) v *= r / nrm;
        const double u = (sample % 4 < 2 ? 1 : -1) * r * (sample % 3 == 0 ? 1.0 : 0.5);
        // f - g = u M^-1 e_0 / omega_0 + M^-1 y
        MapPair f = fg;
        f.beta = Ball(L);
        for (std::size_t i = 0; i < n; ++i) {
            double d = u * Minv[i][0] / c.omega[0];
            for (std::size_t j = 1; j < n; ++j) d += Minv[i][j] * y[j];
            (i < L ? f.phi.a[i] : f.beta.a[i - L]) += Interval(d);
        }
        const double box = std::max(std::abs(u), r);   // max(|u|, N(w)); N(w) = r
        for (const std::size_t j : columns) {
            const std::vector<double> hp(hcol[j].begin(), hcol[j].begin() + L), hb(hcol[j].begin() + L, hcol[j].end());
            std::vector<double> col = head(renormalizePairDerivative(s, f, hp, hb));
            for (std::size_t i = 0; i < n; ++i) col[i] -= base[j][i];
            const std::vector<double> yc = adapted(col);
            const double du = c.omega[0] * std::abs(yc[0]);
            double dE = 0; for (std::size_t i = 1; i < n; ++i) dE += c.omega[i] * std::abs(yc[i]);
            const double scale = c.omega[j] * box;
            const double ru = du / (scale * (j == 0 ? c.rateA : c.rateB)), rE = dE / (scale * (j == 0 ? c.rateC : c.rateD));
            double* w = worstRatio + (j == 0 ? 0 : 1);
            w[0] = std::max(w[0], ru); worstRatio[(j == 0 ? 2 : 3)] = std::max(worstRatio[(j == 0 ? 2 : 3)], rE);
        }
    }
    std::printf("%s: rates A %.4g B %.4g C %.4g D %.4g; sampled worst ratio observed/rate: A %.3g B %.3g C %.3g D %.3g (%d samples)\n",
                label, c.rateA, c.rateB, c.rateC, c.rateD, worstRatio[0], worstRatio[1], worstRatio[2], worstRatio[3], samples);
    for (int i = 0; i < 4; ++i) require(worstRatio[i] <= 1, "sampled Lipschitz rate exceeds the certified rate");
}

void print(const ConeCertificate& c) {
    std::printf("L %zu r1 %.6g: mu %.9g beta %.4g gamma %.4g theta %.6g Omega %.6g P %g | c1 %.17g cM %.9g eps %.3g tail %.3g "
                "||DR||_N0 %.4g spread %.4g rY %.6g kappa %.6g %.6g lambda %g slope %.4g\n",
                c.L, c.r1, c.mu, c.beta, c.gamma, c.theta, c.Omega, c.P, c.c1, c.cM, c.epsilonT, c.tail, c.operatorBound, c.spread,
                c.rY, c.kappaPhi, c.kappaBeta, c.tailWeight, c.slope);
    std::printf("  r1 %.6g: mu %.17g beta %.17g gamma %.17g theta %.17g Omega %.17g | rates A %.17g B %.17g C %.17g D %.17g\n",
                c.r1, c.mu, c.beta, c.gamma, c.theta, c.Omega, c.rateA, c.rateB, c.rateC, c.rateD);
    std::printf("  graph transform: M - G >= %.17g (%s 1)\n", c.graphGap, c.graphContraction ? ">" : "NOT >");
}
}  // namespace

int main(int argc, char** argv) {
    try {
#ifndef DYNSYSLAB_CONE_SOURCE_SHA256
#define DYNSYSLAB_CONE_SOURCE_SHA256 "unknown"
#define DYNSYSLAB_CONE_SOURCE_FILES ""
#endif
        {   // the provenance of every row printed below (checked by tools/hr/emit_hr_constants.py)
            const auto& id = dynsyslab::core::buildIdentity();
            std::printf("provenance: source_commit %s source_modified %d cone_source_sha256 %s cone_source_files %s\n", id.sourceCommit.c_str(),
                        id.sourceModified ? 1 : 0, DYNSYSLAB_CONE_SOURCE_SHA256, DYNSYSLAB_CONE_SOURCE_FILES);
        }
        pairAlgebra();
        std::cout << "pair algebra: x^2 = z, submultiplicative norm\n";
        const std::size_t L = argc > 1 ? std::size_t(std::atoi(argv[1])) : 20;
        const Setup s = defaultSetup(L);
        const FixedPoint g = certifyFixedPoint(s);
        std::printf("fixed point: L %zu, radius %.3g\n", L, g.radius);
        fixedPointAndDerivative(s, g.phi);
        syntheticSecondDerivative(defaultSetup(12));
        secondDerivativeOffTheFixedPoint(s, g.phi);
        negativeControl(s, g.phi);
        if (argc > 2) {
            double lambda = 1;
            bool first = true;
            for (int i = 2; i < argc; ++i) {
                const std::string a = argv[i];
                if (a.rfind("lambda=", 0) == 0) { lambda = std::atof(a.c_str() + 7); continue; }
                const ConeCertificate c = certifyCone(s, g.phi, std::atof(argv[i]), lambda);
                if (first) { std::printf("c2sharp %.9g rho_out 2.2 lambda %g\n", adaptedOuterConstant(c, s, 2.2), lambda); first = false; }
                print(c);
                std::fflush(stdout);
            }
            return 0;
        }
        const ConeCertificate c0 = certifyCone(s, g.phi, 0);
        print(c0);
        std::printf("leading eigenvalues %.12g %.12g %.12g\n", c0.eigenvalues[0], c0.eigenvalues[1], c0.eigenvalues[2]);
        require(std::abs(c0.eigenvalues[0] - 4.669201609102990) < 1e-9, "delta");
        require(std::abs(c0.eigenvalues[1] + 0.3995352805231) < 1e-9, "1/alpha (odd block)");
        require(c0.mu > 4.6 && c0.theta < 0.45 && c0.Omega > 0.5, "cone at g");
        const ConeCertificate c1 = certifyCone(s, g.phi, 1e-6);
        print(c1);
        require(c1.Omega > 0.4 && c1.c1 < 1.001, "cone on a ball of radius 1e-6");
        // The graph transform's contraction rate 1/(M - G) < 1 (input of the Lean graph-transform proof).
        for (const auto* c : {&c0, &c1})
            require(c->graphContraction && c->graphGap > 4.6 && c->graphGap <= c->mu - c->gamma, "M - G > 1");
        // Mean-value form: the bounds widen at the rate of D^2R (about 25 per unit r1), not of the ball overestimate (about 5000).
        require(c1.slope < 100, "second-derivative rate of the column bounds");
        // Row/column split of the Lipschitz rate of DR, tail column included (HR_UPPER_BOUND L_2): finite, and the head
        // columns never exceed the documented slope.
        require(c1.rateA > 0 && c1.rateA <= c1.slope && c1.rateC <= c1.slope && c1.rateB < 1e3 && c1.rateD < 1e3, "Lipschitz rates of DR");
        require(adaptedOuterConstant(c1, s, 2.2) < 40, "coupling constant c2sharp in the adapted norm");
        sampleRates(s, g.phi, c1, 40, "rates at r1 = 1e-6");
        {   // a larger box, where the rates differ from D^2R(g) and the enclosure over the box matters
            const ConeCertificate cb = certifyCone(s, g.phi, 5e-4);
            sampleRates(s, g.phi, cb, 40, "rates at r1 = 5e-4");
        }
        // circle means: m2 = 1 / (R^2 - c^2) exactly; the beta part is at most the former (R - c)^(-3/2)
        const double p2 = outerParseval(1, 0, 2.2, 0.7), exact2 = 1 / std::sqrt(2.2 * 2.2 - 0.7 * 0.7);
        require(p2 >= exact2 * (1 - 1e-14) && p2 < exact2 * (1 + 1e-12), "outerParseval: m2 = 1 / (R^2 - c^2)");
        require(outerParseval(0, 1, 2.2, 0.7) <= 1 / std::pow(1.5, 1.5), "outerParseval: m3 below (R - c)^(-3)");
        std::cout << "certified cone tests passed\n";
        return 0;
    } catch (const std::exception& error) { std::cerr << error.what() << '\n'; return 1; }
}
