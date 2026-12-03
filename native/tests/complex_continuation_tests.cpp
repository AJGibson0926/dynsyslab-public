// A principal eigenfunction at complex states (ComplexContinuation.hpp): the complexified expressions, an exact case with
// a pole, RPE's principal eigenfunction against the real flow on the real axis, the Cauchy-Riemann equations, and a state
// outside the complexified basin.
#include <dynsyslab/core/ComplexContinuation.hpp>
#include <dynsyslab/core/EquilibriumSeries.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;
using E = c::AnalyticExpression;
using C = std::complex<double>;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

void expressions() {
    const std::vector<std::string> names{"x", "y"};
    const auto f = E::complexified({E::parse("x^2*y - 3/x + exp(y)", names), E::parse("x^(-4) + sin(x)*cos(y)", names)});
    const C z[]{{0.7, 0.3}, {-0.2, 0.5}};
    C out[2];
    f(z, out);
    require(std::abs(out[0] - (z[0] * z[0] * z[1] - 3.0 / z[0] + std::exp(z[1]))) < 1e-14, "a complex expression");
    require(std::abs(out[1] - (1.0 / (z[0] * z[0] * z[0] * z[0]) + std::sin(z[0]) * std::cos(z[1]))) < 1e-13, "an integer power is exact");
    bool refused = false;
    try { (void)E::complexified({E::parse("atan2(x, y)", names)}); } catch (const std::invalid_argument&) { refused = true; }
    require(refused, "an operation without a complex extension is refused");
}

// x' = -x + x^2: psi = x / (1 - x) (lambda = -1), a pole at x = 1. The series converges for |x| < 1; the flow carries the
// other states of the basin into it, and runs states with Re x > 1 on the real axis off to infinity.
void pole() {
    const std::vector<std::string> names{"x"};
    const std::vector<E> f{E::parse("-x + x^2", names)};
    const auto modes = c::linearModes(f, {0});
    const auto series = c::principalSeries(f, {0}, modes, 30);
    const std::vector<C> z{{0.2, 0.1}, {-3.0, 2.0}, {0.9, 0.4}, {-0.5, -4.0}, {1.5, 0.0}};
    const auto r = c::continueComplexified(f, series, 0, modes.eigenvalues[0], z);
    for (std::size_t k = 0; k < 4; ++k) {
        require(r.ends[k] == c::ComplexPathEnd::series || r.ends[k] == c::ComplexPathEnd::flowed, "a state the flow carries to 0");
        const auto exact = z[k] / (1.0 - z[k]);
        require(std::abs(r.values[k] - exact) < 1e-7 * std::abs(exact), "psi = x / (1 - x) at complex x");
    }
    require(r.ends[0] == c::ComplexPathEnd::series && r.ends[1] == c::ComplexPathEnd::flowed, "the series near 0, the flow beyond");
    require(r.ends[4] == c::ComplexPathEnd::singular && std::isnan(r.values[4].real()), "x = 1.5 runs off to infinity: undefined");
}

void bubble() {
    c::SystemConfiguration configuration;
    configuration.identifier = "rpe";
    configuration.preset = "air_water_20c";
    const auto rpe = c::createSystem(configuration);
    const auto s = c::libraryPrincipalSeries(*rpe, "principal", 40);
    // On the real axis: the real flow (an independent integrator) carries x for T = 40 to where the series is
    // certainly converged, and psi(x) = exp(-lambda T) psi(phi_T(x)). r = 0.6 is where a series solved in unbalanced
    // coordinates was wrong (EquilibriumSeries.cpp).
    std::vector<C> z;
    for (const double r : {0.6, 1.3, 1.8, 2.5}) { z.push_back(r); z.push_back(0.0); }
    const auto real = c::continueComplexified(s.field, s.series, 0, s.rate, z);
    for (std::size_t k = 0; k < 4; ++k) {
        c::IntegrationOptions io;
        io.finalTime = 40; io.outputStep = 40; io.relativeTolerance = 1e-12; io.absoluteTolerance = 1e-14;
        io.method = c::IntegrationMethod::dormandPrince853;
        const auto run = c::integrate(*rpe, {z[2 * k].real(), 0.0}, 1, io);
        const C end[]{run.state(0, run.sampleCount - 1)[0], run.state(0, run.sampleCount - 1)[1]};
        const auto expected = std::exp(-s.rate * 40.0) * c::evaluateSeries(s.series, 0, end);
        require(std::abs(real.values[k] - expected) < 1e-7 * std::abs(expected), "on the real axis it is the real flow's principal eigenfunction");
    }
    require(real.ends[3] == c::ComplexPathEnd::flowed, "r = 2.5 lies beyond the series: the flow carries it");
    // Holomorphic in the complexified radius: d psi / d(Im r) = i d psi / d(Re r).
    const C at(1.2, 0.15);   // inside the complexified basin (from 1.2 + 0.35i the real-time flow does not reach x*)
    const double h = 1e-3;   // central differences: O(h^2) = 1e-6 against the runs' 1e-10 tolerance
    const std::vector<C> around{at + h, 0.0, at - h, 0.0, at + C(0, h), 0.0, at - C(0, h), 0.0};
    const auto v = c::continueComplexified(s.field, s.series, 0, s.rate, around);
    const auto dRe = (v.values[0] - v.values[1]) / (2 * h), dIm = (v.values[2] - v.values[3]) / (2 * h);
    require(std::abs(dIm - C(0, 1) * dRe) < 1e-4 * std::abs(dRe), "the Cauchy-Riemann equations hold");
    const std::vector<C> outside{C(1.2, 0.35), 0.0};
    require(c::continueComplexified(s.field, s.series, 0, s.rate, outside).ends[0] == c::ComplexPathEnd::unattracted,
            "a state outside the complexified basin is left undefined");
}

}  // namespace

int main() {
    try {
        expressions();
        pole();
        bubble();
        std::cout << "complex continuation tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "complex continuation tests failed: " << error.what() << "\n";
        return 1;
    }
}
