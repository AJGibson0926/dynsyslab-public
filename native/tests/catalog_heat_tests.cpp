// The heat equation's catalogue entry (native/catalog/systems/heat_equation_1d.json) against the native stencil.
//
// heat_equation_1d is not an ODESystem (createSystem does not build it; PDE.cpp integrates it), and no
// code path calls detail::builtInDynamicalKnowledge for its descriptor, so libraryEigenfunctions and the
// make(...)/check(...) helpers cannot reach this file today. Until a PDE path loads the catalogue, the
// test reads the JSON itself and checks each entry against the native stencil:
// grad(psi).A u = lambda psi for random fields u. Every entry is EXACT and linear in u; tolerance 1e-10
// relative to |grad(psi)| |A u| + |lambda psi|.
// It assumes the build defines DYNSYSLAB_CATALOG_DIR (native/catalog/systems) for the test target.
//
// Expected eigenvalues at points = 64, length = 1, diffusivity = 0.01 (decay_rate 0; add -decay_rate otherwise),
// check/check_heat.m (closed form = eig of the stencil matrix):
//   periodic (s = 40.96):  mean 0; cosine_1, sine_1 -0.394467191013631; cosine_2, sine_2 -1.57406982936736;
//                          checkerboard -163.84   (continuum: -0.394784176043574, -1.5791367041743)
//   zero flux (s = 39.69): neumann_mean 0; neumann_cosine_1 -0.0956166864334155; neumann_cosine_2 -0.382236396761011
//   zero value (s = 39.69): boundary_left, boundary_right 0; dirichlet_sine_1 -0.0986755936419423;
//                          dirichlet_sine_2 -0.394457051494436   (continuum: -0.0986960440108936, -0.394784176043574)
//   decay_rate 0.1 shifts every mode by -0.1 except boundary_left/right (0).
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/PDE.hpp>

#include <cmath>
#include <fstream>
#include <iostream>
#include <random>
#include <sstream>

namespace c = dynsyslab::core;

int main() {
    std::ifstream file(DYNSYSLAB_CATALOG_DIR "/heat_equation_1d.json");
    std::stringstream text;
    text << file.rdbuf();
    const auto catalog = c::json::parse(text.str());
    const auto definitions = [](const c::json::Value& list) {
        std::string out;
        if (!list.isNull()) for (const auto& pair : list.array()) out += pair.array()[0].string() + " = " + pair.array()[1].string() + "; ";
        return out;
    };
    std::mt19937 random(7);
    std::uniform_real_distribution<double> uniform(-1, 1);
    int failures = 0, checked = 0;
    for (double decay : {0.0, 0.1})
        for (int code : {0, 1, 2}) {
            c::SystemConfiguration config;
            config.identifier = "heat_equation_1d";
            config.parameters = {{"boundary_code", double(code)}, {"decay_rate", decay}};
            const auto resolved = c::resolveHeatEquation(config);
            const auto mesh = c::heatEquationMesh(resolved);
            const auto rhs = c::heatEquationRightHandSide(resolved);
            const auto names = c::heatEquationDescriptor(64).stateNames;
            auto constants = resolved.parameters;
            constants["driver_amplitude"] = 0;
            std::vector<double> u(64), f(64), zero(64, 0.0);
            for (const auto& e : catalog.at("eigenfunctions").array()) {
                const auto local = definitions(e.at("definitions"));
                bool applies = true;   // the entry's "zero" checks pick the boundary rule and the grid
                for (const auto& z : e.at("requires").at("zero").array())
                    applies = applies && c::AnalyticExpression::parse(z.string(), names, constants).evaluate(zero.data()) == 0;
                if (!applies) continue;
                const auto psi = c::AnalyticExpression::parse(local + e.at("psi").string(), names, constants);
                const double lambda = c::AnalyticExpression::parse(local + e.at("eigenvalue").string(), names, constants).evaluate(zero.data());
                for (int trial = 0; trial < 3; ++trial) {
                    for (auto& v : u) v = uniform(random);
                    rhs(0.0, mesh, u.data(), u.size(), f.data());
                    double lie = 0, size = 0;
                    for (std::size_t i = 0; i < 64; ++i) {
                        const double g = psi.derivative(i).evaluate(u.data());
                        lie += g * f[i];
                        size += std::abs(g * f[i]);
                    }
                    const double value = psi.evaluate(u.data());
                    ++checked;
                    if (!(std::abs(lie - lambda * value) <= 1e-10 * (size + std::abs(lambda * value)))) {
                        std::cerr << "heat_equation_1d/" << e.at("id").string() << " (boundary " << code << ", decay " << decay << ")\n";
                        ++failures;
                    }
                }
            }
        }
    if (failures || checked != 2 * 3 * 13) { std::cerr << failures << " failures, " << checked << " checks\n"; return 1; }
    std::cout << "heat equation catalogue tests passed\n";
    return 0;
}
