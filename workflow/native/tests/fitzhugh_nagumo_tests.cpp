// FitzHugh-Nagumo as one library system (two or three variables, standard input): Jacobians, and the standard
// flip_cascade query on the periodically forced oscillator reproduces the flips of the study script
// research/theory-compendium/ndim/scripts/fhn_flips.py (A_1 = 0.609040615546, A_2 = 0.697972822509, RK4 400 steps/period).
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace c = dynsyslab::core;
namespace json = dynsyslab::workflow::json;
static void require(bool ok, const std::string& m) { if (!ok) throw std::runtime_error(m); }

int main() {
    try {
        for (const char* preset : {"forced_period_doubling", "three_variable_g005_gam2"}) {
            const auto system = c::createSystem({"fitzhugh_nagumo", preset, {}});
            const std::size_t n = system->descriptor().stateDimension;
            require(n == (std::string(preset).rfind("three", 0) == 0 ? 3u : 2u), "dimension of the preset");
            require(system->descriptor().stateNames.size() == n, "state names follow the dimension");
            std::vector<double> x(n, 0.4), J, f0(n), f1(n);
            x[1] = -0.2;
            J = system->jacobian(0.0, x.data());
            for (std::size_t j = 0; j < n; ++j) {
                auto y = x; y[j] += 1e-6; system->rhs(0.0, y.data(), f1.data()); y[j] -= 2e-6; system->rhs(0.0, y.data(), f0.data());
                for (std::size_t i = 0; i < n; ++i) require(std::abs((f1[i] - f0[i]) / 2e-6 - J[i * n + j]) < 1e-6, "Jacobian");
            }
            const auto B = system->inputMatrix(x.data());
            require(B.size() == n && B[0] == 1.0, "forcing enters the first equation");
        }
        const auto start = std::chrono::steady_clock::now();
        const auto r = dynsyslab::workflow::evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
            "system":{"name":"fitzhugh_nagumo","preset":"forced_period_doubling","parameters":{"a":0.7,"b":0.8,"c":0.1},
                      "driver":{"amplitude":0.6,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "initial_state":[-0.98,-0.52],"steps_per_period":400,"amplitude_range":[0.6,0.72],"initial_step":0.004,
            "levels":3,"settle_periods":600})"));
        const auto& flips = r.at("flips").array();
        require(flips.size() == 3, "three flips, stop: " + r.at("stop").at("reason").string());
        require(std::abs(flips[0].at("amplitude").number() - 0.609040615546) < 2e-6, "first flip A = 0.6090406");
        require(std::abs(flips[1].at("amplitude").number() - 0.697972822509) < 2e-5, "second flip A = 0.6979728");
        std::cout << "fitzhugh_nagumo tests passed (" << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() << " s)\n";
    } catch (const std::exception& e) {
        std::cerr << "fitzhugh_nagumo tests failed: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
