// The Liu model (stationary coated bubble, shape modes 2-4; LiuShapeModes.hpp): the exact at-rest eigenvalues against
// the full vorticity-equation values of Liu & Wang (2016) Table II (as re-computed in research/bubble-shape-derivation),
// the closure model's own spectrum (a shape pair and a fast tangential pair per mode), the equilibrium, the input matrix and the catalogue entry.
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KnownEigenfunctions.hpp>
#include <dynsyslab/core/System.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
namespace c = dynsyslab::core;
constexpr double kTwoPi = 6.283185307179586;

void require(bool condition, const std::string& message) {
    if (!condition) throw std::runtime_error(message);
}

std::unique_ptr<c::ODESystem> liu(std::map<std::string, double> parameters = {}) {
    c::SystemConfiguration configuration;
    configuration.identifier = "liu";
    configuration.parameters = std::move(parameters);
    return c::createSystem(configuration);
}

double megahertz(const c::ODESystem& s, const std::string& group) {
    const auto& g = s.configuration().dimensionlessGroups;
    return g.at(group) / g.at("characteristic_time_s") / kTwoPi / 1e6;
}
double perMicrosecond(const c::ODESystem& s, const std::string& group) {
    const auto& g = s.configuration().dimensionlessGroups;
    return g.at(group) / g.at("characteristic_time_s") / 1e6;
}

void exactModes() {
    // Case (a): exact roots 0.2395 / 0.3162 / 0.3903 MHz, decay 0.282 / 0.369 / 0.477 per us (Table II: 0.24 0.32 0.39).
    const auto a = liu();
    const double f[3] = {0.2395, 0.3162, 0.3903}, d[3] = {0.282, 0.369, 0.477};
    for (int k = 2; k <= 4; ++k) {
        const auto n = "shape_" + std::to_string(k);
        require(std::abs(megahertz(*a, n + "_exact_frequency") - f[k - 2]) < 6e-4, "exact frequency of mode " + n);
        require(std::abs(perMicrosecond(*a, n + "_exact_decay") - d[k - 2]) < 2e-3, "exact decay of mode " + n);
        // The closure model is within 3 % of the exact frequency and 10 % of its decay at rest.
        require(std::abs(megahertz(*a, n + "_frequency") / f[k - 2] - 1) < 0.03, "model frequency of mode " + n);
        require(std::abs(perMicrosecond(*a, n + "_decay") / d[k - 2] - 1) < 0.10, "model decay of mode " + n);
        // The tangential pair is fast and strongly damped (k = 2: 2.56 MHz, 2.18 per us).
        require(perMicrosecond(*a, n + "_tangential_decay") > 1.0 && megahertz(*a, n + "_tangential_frequency") > 2.0,
                "the tangential pair is fast and damped");
    }
    // An uncoated gas bubble (Table II case g): 0.1421 / 0.2599 / 0.3891 MHz.
    const auto g = liu({{"shell_shear_modulus_n_m", 0.0}, {"shell_bending_modulus_n_m", 0.0},
                        {"shell_viscosity_kg_s", 0.0}, {"sigma_n_m", 0.0729}});
    const double fg[3] = {0.1421, 0.2599, 0.3891};
    for (int k = 2; k <= 4; ++k)
        require(std::abs(megahertz(*g, "shape_" + std::to_string(k) + "_exact_frequency") - fg[k - 2]) < 6e-4,
                "gas-bubble exact frequency");
}

void equilibriumAndInput() {
    const auto s = liu();
    std::vector<double> x(14, 0.0), f(14);
    x[0] = 1.0;
    s->rhsWithInput(0.0, x.data(), 0.0, f.data());
    for (double v : f) require(std::abs(v) < 1e-12, "r = 1 with no shape is an equilibrium");
    // The control pressure enters only through the radial acceleration and, multiplied by a_k, the shapes.
    const auto b0 = s->inputMatrix(x.data());
    require(b0[1] < 0, "a pressure rise decelerates the wall");
    for (int i = 2; i < 14; ++i) require(std::abs(b0[i]) < 1e-12, "no direct shape input at zero shape");
    x[2] = 0.01;
    const auto b1 = s->inputMatrix(x.data());
    require(std::abs(b1[3]) > 0, "the input reaches a shape through Rdd");
}

void principalLinearParts() {
    // Each catalogue shape entry is a left eigenvector of Df at the equilibrium: grad(psi) . Df = lambda grad(psi).
    const auto s = liu();
    std::vector<double> x(14, 0.0);
    x[0] = 1.0;
    const auto A = s->jacobian(0.0, x.data());
    const auto& g = s->configuration().dimensionlessGroups;
    for (int k = 2; k <= 4; ++k) {
        const auto n = "shape_" + std::to_string(k);
        const int i = 2 + 4 * (k - 2);
        const char* parts[4] = {"a", "ad", "b", "bd"};
        std::complex<double> w[4];
        for (int j = 0; j < 4; ++j) w[j] = {g.at(n + "_left_" + parts[j] + "_re"), g.at(n + "_left_" + parts[j] + "_im")};
        const std::complex<double> lambda(-g.at(n + "_decay"), g.at(n + "_frequency"));
        double residual = 0, scale = 0;
        for (int col = 0; col < 4; ++col) {
            std::complex<double> sum = 0;
            for (int row = 0; row < 4; ++row) sum += w[row] * A[(i + row) * 14 + (i + col)];
            residual = std::max(residual, std::abs(sum - lambda * w[col]));
            scale = std::max(scale, std::abs(lambda * w[col]));
        }
        require(residual < 1e-5 * scale, "left eigenvector of mode " + n);
    }
    const auto psi = c::libraryEigenfunctions(*s, {"radial", "shape_2", "shape_3_tangential"});
    require(psi.size() == 3, "the catalogue entries load");
}


void parametricGrowth() {
    // Free radial oscillation from R = 1.2 R0 drives mode 2 parametrically (radial frequency ~ 2x shape frequency).
    // Reference: the independent MATLAB integration of the same equations (research/bubble-shape-derivation,
    // ode_model.m, closure C), a2/R0 = -0.0146983, -0.0494200, -0.549973, 1.815913 at t = 2, 5, 10, 15 us and
    // R/R0 = 1.1833476 at 2 us, from a2 = 0.01 R0, b2 = 0.
    const auto s = liu();
    const double ts = s->configuration().dimensionlessGroups.at("characteristic_time_s");
    std::vector<double> x0(14, 0.0);
    x0[0] = 1.2; x0[2] = 0.01;
    c::IntegrationOptions io;
    io.outputTimes = {0.0, 2e-6 / ts, 5e-6 / ts, 10e-6 / ts, 15e-6 / ts};
    io.finalTime = io.outputTimes.back(); io.relativeTolerance = 1e-11; io.absoluteTolerance = 1e-13;
    io.method = c::IntegrationMethod::dormandPrince853;
    const auto run = c::integrate(*s, x0, 1, io);
    const double expected[4] = {-0.0146983398961389, -0.0494200436832794, -0.549973093249342, 1.81591293535943};
    for (int j = 0; j < 4; ++j) {
        const double a2 = run.state(0, j + 1)[2];
        require(std::abs(a2 - expected[j]) < 2e-4 * std::max(1.0, std::abs(expected[j]) / 0.01),
                "a2 at sample " + std::to_string(j + 1) + ": " + std::to_string(a2));
    }
    require(std::abs(run.state(0, 1)[0] - 1.18334763727007) < 1e-5, "R/R0 at 2 us");  // MATLAB ode15s, RelTol 1e-9
}

}  // namespace

int main() {
    try {
        exactModes();
        equilibriumAndInput();
        principalLinearParts();
        parametricGrowth();
    } catch (const std::exception& error) {
        std::cerr << "liu_tests: " << error.what() << '\n';
        return 1;
    }
    std::cout << "liu_tests passed\n";
    return 0;
}
