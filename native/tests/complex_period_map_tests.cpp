// Tests of the complex Taylor models and the complex period-map integrator (ComplexTaylorModel.hpp, ComplexPeriodMap.hpp):
// model arithmetic against direct evaluation, a linear oscillator against its exact period map, the pendulum against the real
// interval integrator ValidatedOscillator (value and amplitude derivative), and P^2 enclosed directly and as P o P.
#include <dynsyslab/core/ComplexPeriodMap.hpp>
#include <dynsyslab/core/ValidatedOscillator.hpp>

#include <cmath>
#include <complex>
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
// The enclosure contains z up to a slack for the reference's own rounding.
bool contains(const CInterval& box, Complex z, double slack) {
    return box.re.lo - slack <= z.real() && z.real() <= box.re.hi + slack && box.im.lo - slack <= z.imag() && z.imag() <= box.im.hi + slack;
}
bool meets(const CInterval& a, const Interval& re, const Interval& im) {
    return a.re.lo <= re.hi && re.lo <= a.re.hi && a.im.lo <= im.hi && im.lo <= a.im.hi;
}
const Complex samples[][3] = {{{0, 0}, {0, 0}, {0, 0}}, {{0.7, 0.2}, {-0.3, 0.5}, {0.4, -0.6}}, {{-0.5, -0.5}, {0.9, 0}, {-1, 0}},
                              {{0, 1}, {0.2, -0.7}, {0, 0.9}}};

void algebra() {
    const int d = 8, dp = 1;
    const CTM z1 = CTM::variable(d, dp, 0), z2 = CTM::variable(d, dp, 1), p = CTM::variable(d, dp, 2);
    const CTM x = CInterval(Complex(0.3, 0.1)) * z1 + CInterval(Complex(0.0, 0.2)) * z2 + CInterval(1e-4) * p + CInterval(0.4);
    CTM s, c;
    core::sinCos(x, s, c);
    const CTM q = x * x * z2;
    // outer(w1, w2, p) with w = (0.5 z1, 0.3 z2 + 0.2 p)
    const CTM outer = z1 * z1 + CInterval(Complex(0, 1)) * z2 * p + CInterval(0.25) * z1 * z2;
    const CTM w1 = CInterval(0.5) * z1, w2 = CInterval(0.3) * z2 + CInterval(0.2) * p;
    const CTM comp = core::compose(outer, w1, w2);
    for (const auto& pt : samples) {
        const Complex X = 0.4 + Complex(0.3, 0.1) * pt[0] + Complex(0, 0.2) * pt[1] + 1e-4 * pt[2];
        require(contains(s.evaluate(pt[0], pt[1], pt[2]), std::sin(X), 1e-14), "sin of a model encloses sin");
        require(contains(c.evaluate(pt[0], pt[1], pt[2]), std::cos(X), 1e-14), "cos of a model encloses cos");
        require(contains(q.evaluate(pt[0], pt[1], pt[2]), X * X * pt[1], 1e-14), "product of models");
        const Complex W1 = 0.5 * pt[0], W2 = 0.3 * pt[1] + 0.2 * pt[2];
        require(contains(comp.evaluate(pt[0], pt[1], pt[2]), W1 * W1 + Complex(0, 1) * W2 * pt[2] + 0.25 * W1 * W2, 1e-14),
                "composition of models");
    }
    // |x - 0.4| <= 0.52 on the polydisc and degree 8: the terms of degree 9 and above, about 0.52^9 / 9! ~ 1e-8, go into the
    // remainder, and so do the p^2 terms (param degree 1), about (1e-4)^2.
    std::printf("sin, cos of a model: remainders %.3e %.3e\n", s.error, c.error);
    require(s.error < 1e-7 && c.error < 1e-7, "sin and cos remainders are the truncation tail");
    bool threw = false;
    try { (void)core::compose(outer, CInterval(1.5) * z1, w2); } catch (const std::domain_error&) { threw = true; }
    require(threw, "composition refuses an argument that leaves the polydisc");
}

// x'' + beta x' + k x = kappa A cos(omega t + phase): P(y) = E (y - y_p(0)) + y_p(0), E = exp(L T), y_p periodic.
void linearOscillator() {
    const double beta = 0.3, k = 2.0, kappa = 1.0, omega = 1.0, phase = 0.4, pi = std::acos(-1.0), T = 2 * pi / omega;
    core::DrivenSineOscillator osc;
    osc.beta = Interval(beta); osc.a = 0; osc.linear = k; osc.kappa = kappa; osc.omega = omega; osc.phase = phase;
    const core::ComplexParameterDisc amp{{0.7, 0.1}, 0.05};
    core::PolydiscChart chart;
    chart.center = {Complex(0.2, 0.1), Complex(-0.1, 0)};
    chart.matrix = {0.3, Complex(0, 0.1), 0, 0.2};
    core::ComplexPeriodMapOptions opt;
    opt.degree = 6; opt.paramDegree = 1; opt.stepsPerPeriod = 32; opt.order = 16; opt.periods = 2;
    const auto start = core::chartModels(chart, opt.degree, opt.paramDegree);
    const auto r = core::encloseComplexPeriodMap(osc, amp, start[0], start[1], opt);
    std::printf("linear oscillator, P^2: errors %.3e %.3e\n", r.x.error, r.v.error);
    require(r.x.error < 1e-11 && r.v.error < 1e-11, "linear oscillator: enclosure at rounding level");
    // exact map
    const Complex disc = std::sqrt(Complex(beta * beta - 4 * k)), l1 = (-beta + disc) / 2.0, l2 = (-beta - disc) / 2.0;
    const Complex e1 = std::exp(l1 * T), e2 = std::exp(l2 * T);
    // E = (e1 (L - l2 I) - e2 (L - l1 I)) / (l1 - l2), L = [[0, 1], [-k, -beta]]
    auto entry = [&](Complex Lij, bool diag) { return (e1 * (Lij - (diag ? l2 : 0.0)) - e2 * (Lij - (diag ? l1 : 0.0))) / (l1 - l2); };
    const Complex E[4] = {entry(0, true), entry(1, false), entry(-k, false), entry(-beta, true)};
    const Complex E2[4] = {E[0] * E[0] + E[1] * E[2], E[0] * E[1] + E[1] * E[3], E[2] * E[0] + E[3] * E[2], E[2] * E[1] + E[3] * E[3]};
    const Complex denom(k - omega * omega, beta * omega), w = kappa * std::exp(Complex(0, phase)) / denom;
    const double qx = w.real(), qv = (Complex(0, omega) * w).real();   // y_p(0) = A (qx, qv)
    for (const auto& pt : samples) {
        const Complex A = amp.center + amp.radius * pt[2];
        const Complex x0 = chart.center[0] + chart.matrix[0] * pt[0] + chart.matrix[1] * pt[1];
        const Complex v0 = chart.center[1] + chart.matrix[2] * pt[0] + chart.matrix[3] * pt[1];
        const Complex dx = x0 - A * qx, dv = v0 - A * qv;
        const Complex x2 = E2[0] * dx + E2[1] * dv + A * qx, v2 = E2[2] * dx + E2[3] * dv + A * qv;
        require(contains(r.x.evaluate(pt[0], pt[1], pt[2]), x2, 1e-12), "linear oscillator: x of P^2 enclosed");
        require(contains(r.v.evaluate(pt[0], pt[1], pt[2]), v2, 1e-12), "linear oscillator: v of P^2 enclosed");
    }
    double nonlinear = 0;
    for (int t = 2; t <= opt.degree; ++t) nonlinear += r.x.gradedNorm(t, 0) + r.x.gradedNorm(t, 1);
    require(nonlinear < 1e-12, "linear oscillator: no nonlinear terms");
}

core::DrivenSineOscillator pendulum() {
    core::DrivenSineOscillator osc;
    osc.beta = Interval(0.75); osc.a = 2.25; osc.kappa = 2.25; osc.omega = 1;
    return osc;
}

// The real interval integrator and the complex one at real points; the amplitude derivative from the p-linear coefficient.
void againstValidatedOscillator() {
    const double gamma = 1.08, x0 = -0.1, v0 = 2.85, h = 1e-3, rA = 1e-6;
    core::PolydiscChart chart;
    chart.center = {x0, v0};
    chart.matrix = {h, 0, 0, h};
    core::ComplexPeriodMapOptions opt;
    // param degree 2 and a small amplitude disc: every product drops its terms of p-degree 3, O(rA^3), into the remainder,
    // and their absolute sum over all products and steps is far larger than the true third derivative suggests.
    opt.degree = 8; opt.paramDegree = 2; opt.stepsPerPeriod = 64; opt.order = 18; opt.periods = 1;
    const auto start = core::chartModels(chart, opt.degree, opt.paramDegree);
    const auto r = core::encloseComplexPeriodMap(pendulum(), {gamma, rA}, start[0], start[1], opt);
    std::printf("pendulum P on a polydisc of radius %.0e: errors %.3e %.3e\n", h, r.x.error, r.v.error);
    require(r.x.error < 1e-9 && r.v.error < 1e-9, "pendulum: small enclosure on a small polydisc");
    core::DrivenSineOscillator real = pendulum();
    real.amplitude = Interval(gamma);
    for (const double z1 : {0.0, 0.6, -1.0})
        for (const double z2 : {0.0, -0.4, 1.0}) {
            const double x = x0 + h * z1, v = v0 + h * z2;
            const auto e = core::enclosePeriod(real, numerics::IVec2{Interval(x), Interval(v)});
            const auto hull = e.image.hull();
            require(meets(r.x.evaluate(z1, z2, 0), hull[0], Interval(0)) && meets(r.v.evaluate(z1, z2, 0), hull[1], Interval(0)),
                    "pendulum: complex and real enclosures of P at a real point meet");
            require(hull[0].width() < 1e-10 && numerics::radius(r.x.evaluate(z1, z2, 0)) < 1e-10, "pendulum: both enclosures are tight");
        }
    // dP/dA at the centre: coefficient of p over rA, with Cauchy's bound error / rA on the remainder's p-coefficient.
    core::DrivenSineOscillator withA = real;
    const auto e = core::enclosePeriod(withA, core::LohnerSet::box({Interval(x0), Interval(v0)}), true, true);
    const Complex dx = r.x.coefficient(0, 0, 1) / rA, dv = r.v.coefficient(0, 0, 1) / rA;
    const double tol = std::max(r.x.error, r.v.error) / rA + 1e-12;
    require(e.amplitudeDerivative[0].lo - tol <= dx.real() && dx.real() <= e.amplitudeDerivative[0].hi + tol && std::abs(dx.imag()) <= tol,
            "pendulum: dP/dA from the p coefficient matches the variational equation (x)");
    require(e.amplitudeDerivative[1].lo - tol <= dv.real() && dv.real() <= e.amplitudeDerivative[1].hi + tol && std::abs(dv.imag()) <= tol,
            "pendulum: dP/dA from the p coefficient matches the variational equation (v)");
}

// P^2 on a complex polydisc, directly and as P o P through a second chart covering P's image.
void squareTwoWays() {
    const double gamma = 1.08;
    core::PolydiscChart a;
    a.center = {-0.1, 2.85};
    a.matrix = {0.005, 0, 0, 0.005};   // P stretches it about 10x; much wider images need more steps per period
    core::ComplexPeriodMapOptions opt;
    opt.degree = 16; opt.paramDegree = 0; opt.stepsPerPeriod = 64; opt.order = 18;
    const auto start = core::chartModels(a, opt.degree, opt.paramDegree);
    opt.periods = 2;
    const auto direct = core::encloseComplexPeriodMap(pendulum(), {gamma, 0}, start[0], start[1], opt);
    opt.periods = 1;
    const auto first = core::encloseComplexPeriodMap(pendulum(), {gamma, 0}, start[0], start[1], opt);
    core::PolydiscChart b;
    b.center = {first.x.coefficient(0, 0), first.v.coefficient(0, 0)};
    const double s = 1.25 * std::max(first.x.nonConstantNorm() + first.x.error, first.v.nonConstantNorm() + first.v.error);
    b.matrix = {s, 0, 0, s};
    const auto mid = core::chartModels(b, opt.degree, opt.paramDegree);
    const auto second = core::encloseComplexPeriodMap(pendulum(), {gamma, 0}, mid[0], mid[1], opt);
    const auto w = core::toChart(b, first.x, first.v);
    const CTM cx = core::compose(second.x, w[0], w[1]), cv = core::compose(second.v, w[0], w[1]);
    std::printf("P^2 direct: errors %.3e %.3e; as P o P: %.3e %.3e\n", direct.x.error, direct.v.error, cx.error, cv.error);
    // The second chart must cover P's image, about ten times wider than a, so P on it is resolved less well: the composed
    // enclosure is looser than the direct one (the price of the doubling step), but must still be small.
    require(direct.x.error < 1e-9 && cx.error < 1e-5, "P^2: both enclosures are tight");
    // Two enclosures of one function: every coefficient differs by at most the sum of the errors (Cauchy).
    double worst = 0;
    for (int t = 0; t <= opt.degree; ++t)
        for (int j = 0; j <= t; ++j) {
            worst = std::max(worst, std::abs(direct.x.coefficient(t - j, j) - cx.coefficient(t - j, j)) / (direct.x.error + cx.error));
            worst = std::max(worst, std::abs(direct.v.coefficient(t - j, j) - cv.coefficient(t - j, j)) / (direct.v.error + cv.error));
        }
    std::printf("P^2: largest coefficient difference / sum of errors = %.3f\n", worst);
    require(worst <= 1, "P^2: the two enclosures agree within their errors");
    for (const auto& pt : samples) {
        const auto d = direct.x.evaluate(pt[0], pt[1]), c = cx.evaluate(pt[0], pt[1]);
        require(meets(d, c.re, c.im), "P^2: the enclosures meet at sample points");
    }
}
}  // namespace

int main() {
    try {
        algebra();
        linearOscillator();
        againstValidatedOscillator();
        squareTwoWays();
        std::cout << "complex period map tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
