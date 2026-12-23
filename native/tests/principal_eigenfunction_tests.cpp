// Principal eigenfunctions: the power series at an equilibrium (EquilibriumSeries.hpp), the catalogue's series
// entries, the expansion over a basin (PrincipalEigenfunctions.hpp), and the exact gradients they rely on.
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/PrincipalEigenfunctions.hpp>

#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;
using E = c::AnalyticExpression;
using Complex = std::complex<double>;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::unique_ptr<c::ODESystem> make(const std::string& id, std::map<std::string, double> parameters, std::map<std::string, double> groups = {}) {
    c::SystemConfiguration config;
    config.identifier = id;
    config.parameters = std::move(parameters);
    config.dimensionlessGroups = std::move(groups);
    return c::createSystem(config);
}

std::vector<double> carried(c::ODESystem& system, std::vector<double> x, double time) {
    c::IntegrationOptions io;
    io.finalTime = time;
    io.outputStep = time;
    io.relativeTolerance = 1e-12;
    io.absoluteTolerance = 1e-14;
    io.method = c::IntegrationMethod::dormandPrince853;
    const auto s = c::integrate(system, x, 1, io);
    return {s.state(0, s.sampleCount - 1), s.state(0, s.sampleCount - 1) + x.size()};
}

c::FreeRecord decay(c::ODESystem& system, const std::vector<double>& start, double time, double step) {
    c::IntegrationOptions io;
    io.finalTime = time;
    io.outputStep = step;
    io.relativeTolerance = 1e-12;
    io.absoluteTolerance = 1e-14;
    io.method = c::IntegrationMethod::dormandPrince853;
    const auto s = c::integrate(system, start, 1, io);
    return {s.time, s.values};
}

std::vector<Complex> valueAt(const c::FunctionExpansion& f, const double* x) {
    const auto q = f.coordinates().stateMap->evaluate(x);
    std::vector<double> real;
    for (const auto& v : q) real.push_back(v.real());
    return f.evaluate(real.data());
}

void series() {
    // x' = -x, y' = -5/2 y + x^2: psi = y - 2 x^2 (lambda = -5/2), and psi = x.
    const std::vector<std::string> names{"x", "y"};
    const std::vector<E> f{E::parse("-x", names), E::parse("-2.5*y + x^2", names)};
    const auto modes = c::linearModes(f, {0, 0});
    require(std::abs(modes.eigenvalues[0] + 1.0) < 1e-12 && std::abs(modes.eigenvalues[1] + 2.5) < 1e-12, "eigenvalues in order");
    const auto psi = c::principalSeries(f, {0, 0}, modes, 8);
    const double at[]{0.7, -0.4};
    require(std::abs(psi.evaluate(0, at) - 0.7) < 1e-12, "the linear mode is x");
    require(std::abs(psi.evaluate(1, at) - (-0.4 - 2 * 0.49)) < 1e-11, "the quadratic eigenfunction is exact");
    const auto gradient = psi.gradient(1, at);
    require(std::abs(gradient[0] + 2.8) < 1e-11 && std::abs(gradient[1] - 1.0) < 1e-12, "its gradient is exact");
    require(c::seriesTail(psi, 1, at) < 1e-13, "no tail");
    bool refused = false;  // -2 = 2 (-1): y has no eigenfunction with a power series
    try {
        const std::vector<E> r{E::parse("-x", names), E::parse("-2*y + x^2", names)};
        (void)c::principalSeries(r, {0, 0}, c::linearModes(r, {0, 0}), 4);
    } catch (const std::invalid_argument& error) { refused = std::string(error.what()).find("resonant") != std::string::npos; }
    require(refused, "a resonance is refused");
    // A shared subexpression (a node table) has the same series as its expansion.
    const std::vector<E> shared{E::parse("s = x + y; -x + s*s", names), E::parse("-2.7*y", names)};
    const std::vector<E> plain{E::parse("-x + x^2 + 2*x*y + y^2", names), E::parse("-2.7*y", names)};
    const auto a = c::principalSeries(shared, {0, 0}, c::linearModes(shared, {0, 0}), 6);
    const auto b = c::principalSeries(plain, {0, 0}, c::linearModes(plain, {0, 0}), 6);
    for (std::size_t k = 0; k < a.coefficients().size(); ++k) require(std::abs(a.coefficients()[k] - b.coefficients()[k]) < 1e-10, "shared nodes");
}

void gradients() {
    for (const std::string kind : {"chebyshev", "laguerre", "hermite", "fourier_hermite", "monomial"})
        for (std::size_t n = 0; n < 6; ++n) {
            c::DictionaryTerm t;
            t.kind = kind;
            t.orders = {n, 5 - n};
            t.center = {0.1, -0.2};
            t.scale = {1.3, 0.8};
            c::DictionaryTerm e;
            e.kind = "expression";
            e.expression = std::make_shared<const E>(E::parse("exp(-x^2)*sin(y)", {"x", "y"}));
            const c::ExpansionDictionary d(2, {t, e});
            require(d.exactGradient(), kind + " has an exact gradient");
            const double q[]{0.37, 0.21};
            const auto g = d.gradient(q);
            for (std::size_t i = 0; i < 2; ++i) {
                double high[]{q[0], q[1]}, low[]{q[0], q[1]};
                high[i] += 1e-5;
                low[i] -= 1e-5;
                for (std::size_t k = 0; k < 2; ++k)
                    require(std::abs(g[k * 2 + i] - (d.evaluate(high)[k] - d.evaluate(low)[k]) / 2e-5) < 1e-6, kind + " gradient");
            }
        }
}

// The library's series near the equilibrium, and the expansion over the basin, of one damped planar oscillator.
void oscillator(c::ODESystem& system, const std::vector<std::string>& ids, const std::vector<double>& x0,
                const std::vector<double>& nearby, const std::vector<std::vector<double>>& starts, double time,
                std::size_t degree, double tolerance, std::size_t entry) {
    const auto name = system.descriptor().identifier;
    require(c::eigenfunctionGeneratorResidual(system, c::libraryEigenfunctions(system, ids), nearby)[0] < 1e-9, name + ": series residual");
    const auto known = c::libraryEquilibria(system);
    require(known.size() > entry && std::abs(known[entry].point[0] - x0[0]) < 1e-9 && known[entry].coordinates.size() == 2, name + ": equilibrium");
    std::vector<c::FreeRecord> records;
    for (const auto& start : starts) records.push_back(decay(system, start, time, 0.01));
    c::PrincipalFitOptions options;
    options.degree = degree;
    options.seriesOrder = 18;
    const auto fit = c::fitPrincipalEigenfunctions(system, x0, records, known[entry].coordinates, options);
    require(fit.twist && fit.heldOutError[0] < tolerance, name + ": held-out error " + std::to_string(fit.heldOutError[0] * 1e6) + "e-6");
    // Off the records: psi(phi_t(x)) = exp(lambda t) psi(x), on the gradient too (the generator equation).
    const double inside[]{x0[0] + 0.6 * (starts.back()[0] - x0[0]), 0.3 * (starts.back()[0] - x0[0])};
    const auto before = valueAt(fit.functions, inside);
    const auto after = valueAt(fit.functions, carried(system, {inside[0], inside[1]}, 2.0).data());
    const auto factor = std::exp(2.0 * fit.modes.eigenvalues[0]);
    require(std::abs(after[0] - factor * before[0]) < 100 * tolerance * std::abs(before[0]), name + ": along the flow");
    require(std::abs(before[1] - std::conj(before[0])) < 1e-12 * std::abs(before[0]), name + ": the conjugate mode");
    const auto J = c::Observable::fromRepresentation({"psi", "psi", "", "", {}, true}, std::make_shared<const c::FunctionExpansion>(fit.functions)).jacobian(inside);
    double f[2];
    system.rhs(0, inside, f);
    require(std::abs(J[0] * f[0] + J[1] * f[1] - fit.modes.eigenvalues[0] * before[0]) < 1e3 * tolerance * std::abs(before[0]), name + ": gradient");
    // The library's continued form holds far from the equilibrium, where the Taylor series fails, from the equations alone.
    const auto library = c::libraryEigenfunctions(system, ids);
    const std::vector<double> far{starts.back()[0], 0.0};
    const auto here = library.front().evaluate(far.data()).front(), there = library.front().evaluate(carried(system, far, 0.8).data()).front();
    require(std::abs(there - std::exp(0.8 * fit.modes.eigenvalues[0]) * here) < 1e-3 * std::abs(here), name + ": the continued form far out "
            + std::to_string(1e6 * std::abs(there - std::exp(0.8 * fit.modes.eigenvalues[0]) * here) / std::abs(here)) + "e-6");
    require(std::abs(valueAt(fit.functions, far.data())[0] - here) < 1e-3 * std::abs(here), name + ": the continued form agrees with the fit");
    const auto taylor = c::principalSeries(system.driftExpressions(), x0, fit.modes, 18);
    require(std::abs(taylor.evaluate(0, far.data()) - here) > 10 * std::abs(valueAt(fit.functions, far.data())[0] - here), name + ": further than the Taylor series");
    require(c::eigenfunctionGeneratorResidual(system, library, {inside[0], inside[1]})[0] < 1e-4, name + ": its exact gradient");
    // The same normalization as the library's linear part, whose left eigenvector also ends in 1.
    const auto local = c::libraryEigenfunctions(system, ids).front().evaluate(nearby.data()).front();
    require(std::abs(valueAt(fit.functions, nearby.data())[0] - local) < 100 * tolerance * std::abs(local), name + ": agrees with the series");
}

}  // namespace

int main() {
    try {
        series();
        gradients();
        const auto pendulum = make("nonlinear_pendulum", {{"damping_n_m_s", 0.3}, {"gravity_m_s2", 9.80665}});
        oscillator(*pendulum, {"principal", "principal_conjugate"}, {0, 0}, {0.05, -0.1}, {{0.8, 0.0}, {1.6, 0.0}}, 12, 12, 1e-5, 0);
        const auto duffing = make("duffing", {{"alpha", 1.0}, {"beta", 1.0}, {"delta", 0.15}});
        oscillator(*duffing, {"principal_right", "principal_right_conjugate"}, {1, 0}, {1.02, 0.03}, {{1.1, 0.0}, {1.2, 0.0}, {1.3, 0.0}}, 40, 14, 1e-4, 0);
        const auto undamped = make("nonlinear_pendulum", {{"damping_n_m_s", 0.0}, {"gravity_m_s2", 9.80665}});
        require(c::libraryEquilibria(*undamped).empty() && !c::libraryEigenfunctions(*undamped, {"principal"}).empty(),
                "without damping the pendulum's mode is its linearization only");
        bool refused = false;  // a record in the other well
        try { (void)c::fitPrincipalEigenfunctions(*duffing, {1, 0}, {decay(*duffing, {-1.2, 0.0}, 10, 0.05)}); }
        catch (const std::invalid_argument&) { refused = true; }
        require(refused, "a record of another basin is refused");
        // The bubble: an attracting focus with a strong amplitude dependence of its frequency.
        c::SystemConfiguration bubble;
        bubble.identifier = "rpe";
        bubble.preset = "air_water_20c";
        bubble.parameters = {{"ambient_pressure_pa", 1e5}, {"equilibrium_radius_m", 1e-5}, {"kappa", 4.0 / 3}, {"mu_pa_s", 1e-3},
                             {"pressure_input_sign", -1}, {"rho_kg_m3", 998}, {"sigma_n_m", 0.0725}, {"vapor_pressure_pa", 2330}};
        const auto rpe = c::createSystem(bubble);
        oscillator(*rpe, {"principal", "principal_conjugate"}, {1, 0}, {1.01, 0.02}, {{1.15, 0.0}, {1.3, 0.0}, {1.5, 0.0}}, 12, 16, 1e-6, 0);
        std::cout << "principal eigenfunction tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "principal eigenfunction tests failed: " << error.what() << "\n";
        return 1;
    }
}
