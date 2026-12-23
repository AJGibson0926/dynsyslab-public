// Tests of the forward-chart pieces (core/ForwardChart.hpp): the certified g and its extension by the functional equation,
// restriction of models, the chart normalization, segment images with their winding, and a short line piece of the
// pendulum with its critical point.
#include <dynsyslab/core/ForwardChart.hpp>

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
double gap(const CTM& a, const CTM& b) { return std::abs(a.coefficients()[0] - b.coefficients()[0]); }

void feigenbaum() {
    const auto g = core::certifiedFeigenbaumG();
    require(std::abs(g.alpha.mid() + 2.502907875095892) < 1e-12, "alpha");
    for (const Complex x : {Complex(0), Complex(0.5), Complex(1.0), Complex(0.3, 0.6), Complex(-1.2, 0.2)}) {
        const CTM X = CTM::constant(6, 0, Complex(x));
        const CTM direct = core::psiOf(g, X * X), extended = core::gOf(g, X);
        std::printf("g(%g%+gi): direct %.15g%+.15gi (err %.2g), functional equation diff %.2g (err %.2g)\n", x.real(), x.imag(),
                    direct.coefficients()[0].real(), direct.coefficients()[0].imag(), direct.error, gap(direct, extended), extended.error);
        require(gap(direct, extended) <= direct.error + extended.error + 1e-13, "g = alpha g o g o (1/alpha)");
    }
    require(std::abs(core::psiOf(g, CTM::constant(6, 0, Complex(1))).coefficients()[0] * g.alpha.mid() - 1.0) < 1e-13, "g(1) = 1/alpha");
    // a model argument: g on the disc |x - 1.3| <= 0.2 against point values
    const CTM X = CTM::variable(10, 0, 1, 1.3, 0.2);
    const CTM G = core::gOf(g, X);
    for (const Complex w : {Complex(0.7, 0.1), Complex(-0.2, -0.9)}) {
        const CTM pt = core::gOf(g, CTM::constant(10, 0, 1.3 + 0.2 * w));
        const CInterval box = G.evaluate(0, w, 0);
        require(std::abs(box.mid() - pt.coefficients()[0]) <= numerics::radius(box) + pt.error + 1e-14, "g of a model");
    }
    std::printf("g model on a disc: error %.2g\n", G.error);
}

void algebra() {
    const CTM z2 = CTM::variable(8, 1, 1);
    const CTM m = z2 * z2 * z2 + CInterval(Complex(0, 2)) * z2 + CInterval(0.5);
    const CTM r = core::restrictModel(m, 0, 0, Complex(0.2, 0.1), 0.3);
    const Complex w(0.4, -0.5), z = Complex(0.2, 0.1) + 0.3 * w;
    require(std::abs(r.evaluate(0, w, 0).mid() - (z * z * z + Complex(0, 2) * z + 0.5)) < 1e-14, "restriction");
    // parameter band and dropped parameter: m(z1, z2, p) = z2 + p^3 z2 + p^2
    const CTM pz = CTM::variable(6, 3, 1) + CTM::variable(6, 3, 2) * CTM::variable(6, 3, 2) * CTM::variable(6, 3, 2) * CTM::variable(6, 3, 1)
                   + CTM::variable(6, 3, 2) * CTM::variable(6, 3, 2);
    const Complex q(0.3, -0.4), pq = 0.2 + 0.5 * q;
    const CInterval band = core::restrictParameter(pz, 0.2, 0.5).evaluate(0, w, q);
    require((band - CInterval(w + pq * pq * pq * w + pq * pq)).magUpper() < 1e-13, "parameter band");
    const CTM dropped = core::dropParameter(pz);
    require(dropped.paramDegree() == 3 && dropped.error >= 2 && std::abs(dropped.evaluate(0, w, 0).mid() - w) < 1e-14, "drop parameter");
    core::ChartNormalization n;
    n.c = Interval(0.03); n.v = Interval(0.99); n.p = {1e-3, -2e-4};
    const CTM hc = core::chartCoordinate(n, CTM::constant(4, 0, Complex(0.03))), hv = core::chartCoordinate(n, CTM::constant(4, 0, Complex(0.99)));
    require(std::abs(hc.coefficients()[0]) <= hc.error + 1e-15 && std::abs(hv.coefficients()[0] - 1.0) <= hv.error + 1e-15, "H(c) = 0, H(v) = 1");
    // H' against a difference quotient
    const double x0 = 0.6, h = 1e-6;
    const auto at = [&](double x) { return core::chartCoordinate(n, CTM::constant(4, 0, Complex(x))).coefficients()[0].real(); };
    const double dq = (at(x0 + h) - at(x0 - h)) / (2 * h);
    require(std::abs(core::chartDerivative(n, CTM::constant(4, 0, Complex(x0))).coefficients()[0].real() - dq) < 1e-8, "H'");
    // winding of the identity around 0 along a square of half-side 2 (outside D_out of radius 2.2 about 0.7 in x^2): 2 pi
    core::ChartNormalization id;
    const Complex corners[] = {{2, -2}, {2, 2}, {-2, 2}, {-2, -2}};
    double total = 0, err = 0, margin = 1e9;
    for (int i = 0; i < 4; ++i) {
        const Complex a = corners[i], b = corners[(i + 1) % 4], mid = 0.5 * (a + b);
        const double rad = std::abs(b - a) / 2 * 1.01;
        const auto s = core::segmentImage(id, CTM::variable(4, 0, 1, mid, rad), (a - mid) / rad, (b - mid) / rad, 32, 2.2);
        total += s.argChange; err += s.argError; margin = std::min(margin, s.outsideMargin);
    }
    std::printf("square: arg change %.12g (2 pi %.12g), error %.2g, margin %.3g\n", total, 2 * 3.14159265358979323846, err, margin);
    require(std::abs(total - 2 * 3.14159265358979323846) < err + 1e-9 && margin > 0, "winding of a square");
    // a segment whose ends lie at radius 0.99 of the piece: the sub-segments near the ends are halved until they fit
    const Complex w0 = std::polar(0.99, 0.3), w1 = std::polar(0.99, 1.2);
    const auto near = core::segmentImage(id, CTM::variable(6, 0, 1, Complex(0, 3), 1.0), w0, w1, 4, 2.2);
    require(near.outsideMargin > 0 && near.argError < 1e-6, "segment near the unit circle");
}

void linePiece() {
    // P^2 of the pendulum on a small line piece through its period-2 critical region (a smoke test of the pipeline and of the
    // critical-point isolation; the level-5 frame is used with N = 2, where X and F2 are simply smooth functions)
    core::DrivenSineOscillator osc;
    osc.beta = Interval(0.75); osc.a = 2.25; osc.kappa = 2.25; osc.omega = 1;
    core::ComplexParameterDisc amp{1.08284027060011373, 0};
    core::ForwardChartFrame f;
    f.critical = {-0.1045255796658004, 2.848929315903471}; f.origin = {-0.16968536708678056, 2.915822971410446};
    f.u = {-0.776249850236994, 0.6304253881364904}; f.e = {0.9426796807200664, -0.33369899543977327};
    f.lambda = -0.002371870391769254; f.piC = -0.12323599613409622;
    core::ComplexPeriodMapOptions o;
    o.degree = 8; o.paramDegree = 1; o.periods = 1;
    const auto piece = core::encloseLinePiece(osc, amp, f, Complex(0), 2.0, 0.0, 1e-3, o);
    require(piece.hasF2, "F2 of the smoke piece");
    std::printf("line piece P^1: X error %.2g, F2 error %.2g, %.2f s\n", piece.x.error, piece.f2.error, piece.seconds);
    // a straight slab piece: its image coordinate yq is X (the same quantity, pi(F p), in two charts)
    core::SlabChart chart;
    chart.yc = 0.1; chart.xc = 0.0; chart.ry = 0.5; chart.rx = 1.0; chart.S = {{0.0}, {1.0}};
    const auto slab = core::encloseSlabPiece(osc, amp, f, chart, o);
    core::ChartNormalization n;
    n.c = Interval(0); n.v = Interval(1);
    const auto b = core::slabCellBounds(slab, n, 0.6, 0.6, 2, INFINITY, INFINITY);
    const auto xc = slab.x.evaluate(0, 0, 0), yq = slab.yq.evaluate(0, 0, 0);
    require(b.relevant == b.total && b.slopeInf > 0 && b.slopeInf <= b.slopeSup && b.hYInf > 0.99 && b.hXSup < 1.01, "slab cell bounds");
    require(std::abs(xc.mid() - yq.mid()) < 1e-6 + numerics::radius(xc) + numerics::radius(yq), "X equals yq");
    std::printf("slab piece P^1: X error %.2g, slope in [%.4g, %.4g]\n", slab.x.error, b.slopeInf, b.slopeSup);
}
}  // namespace

int main() {
    try {
        feigenbaum();
        algebra();
        linePiece();
        std::cout << "forward chart tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
