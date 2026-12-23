// Tests of the family certificate (core/FamilyCertificate.hpp): exact coordinates of head polynomials in the adapted norm,
// the family normalization against the point normalization, and the critical point as a model in the amplitude parameter on
// a short pendulum piece (P^1, F2 = pi o P^2), checked against Newton's method on the piece's own F2 model.
#include <dynsyslab/core/FamilyCertificate.hpp>
#include <dynsyslab/core/FamilyItems.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>

namespace {
using namespace dynsyslab;
using core::CTM;
using numerics::CInterval;
using numerics::Interval;
using Complex = std::complex<double>;
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }

void coordinates() {
    // N on a 2-dimensional head (L = 1): y = M h, u = omega_0 y_0, N(w) = omega_1 |y_1|
    core::AdaptedNorm n;
    n.L = 1; n.M = {{2, 0}, {1, 1}}; n.omega = {1, 3};
    const auto r = core::h1Coordinates(n, {Interval(0.5), Interval(-1)});
    require(r.u.lo <= 1 && 1 <= r.u.hi && std::abs(r.w - 1.5) < 1e-14, "adapted coordinates");
    // P = (a0 + a1 p) x^2 + (b0 + b1 p) x^3 over p in [0.2, 0.4]: u in 2 a(p) range, N(w) = 3 |a(p) + b(p)|
    core::HeadPolynomial P;
    P.L = 1; P.c = 0.7; P.coefficient = {{0.1, 0.2}, {0.5, -0.25}};
    const auto c = core::headCoordinates(n, P, 0.2, 0.4);
    require(c.u.lo <= 2 * (0.1 + 0.5 * 0.2) + 1e-14 && c.u.hi >= 2 * (0.1 + 0.5 * 0.4) - 1e-14, "u over a parameter interval");
    const auto d = core::headDerivativeCoordinates(n, P, 0.2, 0.4);
    require(std::abs(d.u.mid() - 1.0) < 1e-14 && std::abs(d.w - 0.75) < 1e-14, "p-derivative coordinates");
    // the polynomial as a model, with the parameter band p = p0 + rp q, against the formula
    core::HeadPolynomial Q;
    Q.L = 2; Q.c = 0.7; Q.coefficient = {{0.3, -0.2, 0.15, 0.05}, {0.1, 0.4, -0.3, 0.2}};
    const Complex x0(0.4, 0.3), q(0.5, -0.2);
    const CTM x = CTM::constant(4, 1, x0);
    const CInterval val = core::headPolynomialOf(Q, x, 0.2, 0.5).evaluate(0, 0, q);
    const Complex p = 0.2 + 0.5 * q, z = x0 * x0 - 0.7;
    const Complex a0 = 0.3 + 0.1 * p, a1 = -0.2 + 0.4 * p, b0 = 0.15 - 0.3 * p, b1 = 0.05 + 0.2 * p;
    const Complex exact = x0 * x0 * (a0 + a1 * z) + x0 * x0 * x0 * (b0 + b1 * z);
    require(std::abs(val.mid() - exact) <= numerics::radius(val) + 1e-14, "head polynomial of a model");
}

void anisotropicItems() {
    // The box |u| <= ru, N(w) <= r1 (Chapter Q, section Q.12) on a 2-dimensional head with N = |y_0| + |y_1|, y = h: the
    // family u_P = -0.01 p, N(w_P) = 0.006 crosses the stable graph only if |h(s)| <= ||s|| / kappa, kappa = r1 / ru > 1.
    core::AdaptedNorm n;
    n.L = 1; n.M = {{1, 0}, {0, 1}}; n.omega = {1, 1};
    n.r1 = 0.0125; n.c2sharp = 32.65; n.c2sharpU = 4.378; n.c2sharpW = 29.43;
    core::HeadPolynomial P;
    P.L = 1; P.coefficient = {{0, 0.006}, {-0.01, 0}};
    core::FamilyItemsInput in;
    in.a = 0.5; in.R = 1e-6; in.delta1 = in.deltaJ = 1e-5; in.eF = 0; in.b0 = 1e-9; in.pieces = 8;
    n.ru = 0;   // isotropic: |h(s)| <= ||s|| >= 0.006 > |u_P(+-a)| = 0.005, item 2 fails
    const auto iso = core::familyItems(n, P, in);
    require(iso.item1 && !iso.item2, "isotropic box: item 1 holds, item 2 fails");
    n.ru = n.r1 / 2;   // kappa = 2: |h(s)| <= 0.0032 < 0.005, and |u| <= 0.00505 <= ru
    const auto half = core::familyItems(n, P, in);
    require(half.holds, "anisotropic box ru = r1 / 2: items 1-3 hold");
    n.ru = n.r1 / 4;   // |u_P| = 0.005 > ru = 0.003125: outside the box
    const auto quarter = core::familyItems(n, P, in);
    require(!quarter.item1, "anisotropic box ru = r1 / 4: item 1 fails (|u| > ru)");
}

void normalization() {
    // c(p) = 0.01 + 0.002 p, v(p) = 1.02 + 0.01 p; at p = 0.4 the family chart is the point chart with those c and v
    core::FamilyNormalization f;
    f.c = CTM::variable(6, 2, 2, 0.01, 0.002);
    f.v = CTM::variable(6, 2, 2, 1.02, 0.01);
    f.h = {-8.8e-4, 1e-7};
    core::ChartNormalization n;
    n.c = Interval(0.01 + 0.002 * 0.4); n.v = Interval(1.02 + 0.01 * 0.4); n.p = f.h;
    for (const Complex x0 : {Complex(0.3), Complex(-0.8, 0.5), Complex(1.2, -0.1)}) {
        const CInterval a = core::familyChartCoordinate(f, CTM::constant(6, 2, x0)).evaluate(0, 0, 0.4);
        const CTM b = core::chartCoordinate(n, CTM::constant(6, 0, x0));
        require(std::abs(a.mid() - b.coefficients()[0]) <= numerics::radius(a) + b.error + 1e-13, "family chart = point chart");
        const double h = 1e-6;
        const auto at = [&](Complex x) { return core::familyChartCoordinate(f, CTM::constant(6, 2, x)).evaluate(0, 0, 0.4).mid(); };
        const Complex dq = (at(x0 + h) - at(x0 - h)) / (2 * h);
        require(std::abs(core::familyChartDerivative(f, CTM::constant(6, 2, x0)).evaluate(0, 0, 0.4).mid() - dq) < 1e-7, "H_p'");
    }
}

void criticalPoint() {
    // P^1 of the pendulum on the level-5 frame's line; F2 = pi o P^2 has a critical point near s = -260.0016 (found by a floating-point scan)
    core::DrivenSineOscillator osc;
    osc.beta = Interval(0.75); osc.a = 2.25; osc.kappa = 2.25; osc.omega = 1;
    const double R = 1e-4;
    core::ComplexParameterDisc amp{1.08284027060011373, R};
    core::ForwardChartFrame f;
    f.critical = {-0.1045255796658004, 2.848929315903471}; f.origin = {-0.16968536708678056, 2.915822971410446};
    f.u = {-0.776249850236994, 0.6304253881364904}; f.e = {0.9426796807200664, -0.33369899543977327};
    f.lambda = -0.002371870391769254; f.piC = -0.12323599613409622;
    core::ComplexPeriodMapOptions o;
    o.degree = 10; o.paramDegree = 2; o.periods = 1;
    const double centre = -260, radius = 2;
    const auto piece = core::encloseLinePiece(osc, amp, f, Complex(centre), radius, 0.0, 0.0, o);
    require(piece.hasF2, "F2 of the test piece");
    const auto r = core::familyCriticalPoint(osc, amp, f, piece, 0.3, 0.5, 2e-3, 2e-4, o);
    std::printf("family critical point (P^1): epsilon %.3g, contraction %.3g, c error %.3g, v error %.3g, %.2f s\n", r.epsilon,
                r.contraction, r.c.error, r.v.error, r.seconds);
    require(r.contraction < 0.5 && r.epsilon < 0.01, "contraction");
    // at real and complex parameters, Newton on the piece's F2 model gives a critical point inside the enclosure
    const CTM d1 = core::derivativeZ2(piece.f2), d2 = core::derivativeZ2(d1);
    for (const Complex p : {Complex(0), Complex(0.5), Complex(-0.3, 0.6)}) {
        Complex z = (r.z0 + r.workRadius * r.zeta.evaluate(0, 0, p).mid());
        for (int it = 0; it < 40; ++it) z -= d1.evaluate(0, z, p).mid() / d2.evaluate(0, z, p).mid();
        const Complex cDirect = piece.x.evaluate(0, z, p).mid(), vDirect = piece.f2.evaluate(0, z, p).mid();
        const CInterval c = r.c.evaluate(0, 0, p), v = r.v.evaluate(0, 0, p);
        // the direct values carry the model errors amplified by the Newton step (a few times f2.error here)
        const double slack = 50 * (piece.f2.error + piece.x.error);
        std::printf("  p %+.1f%+.1fi: c %.12g (direct %.12g), v %.12g (direct %.12g)\n", p.real(), p.imag(), c.mid().real(), cDirect.real(),
                    v.mid().real(), vDirect.real());
        require(std::abs(c.mid() - cDirect) <= numerics::radius(c) + slack, "critical point against Newton");
        require(std::abs(v.mid() - vDirect) <= numerics::radius(v) + slack, "critical value against Newton");
    }
}
}  // namespace

int main() {
    try {
        coordinates();
        std::cout << "coordinates passed\n";
        anisotropicItems();
        std::cout << "anisotropic items passed\n";
        normalization();
        std::cout << "normalization passed\n";
        criticalPoint();
        std::cout << "family certificate tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
