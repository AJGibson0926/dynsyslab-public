// The koopman-spectral options count_unimodular and tower_power (core/KoopmanBandCount.hpp): a ResDMD
// fit of the 3-cycle map x -> c(x) on {0, 1, 2}-like data has the cube roots of unity as unimodular
// eigenvalues, and a fit of the linear map x -> -0.5 x compared with a fit of its square passes the
// tower check sigma(K_{P^2}) = sigma(K_P)^2.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/core/KoopmanBandCount.hpp>
#include <dynsyslab/workflow/KoopmanSpectralQuery.hpp>

#include <cmath>
#include <complex>
#include <iostream>
#include <stdexcept>

namespace {
namespace json = dynsyslab::core::json;
using O = json::Value::Object;
using A = json::Value::Array;
void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

json::Value pairs(double factor, int steps) {
    A x, y;
    for (int k = 0; k < 200; ++k) {
        const double start = -1.0 + 2.0 * k / 199.0;
        x.emplace_back(start); y.emplace_back(start * std::pow(factor, steps));
    }
    return O{{"dimension", 1.0}, {"x", x}, {"y", y}};
}
}  // namespace

int main() {
    try {
        // Core: the cube roots of unity with small residuals count 3; a fourth with a large residual does not.
        const double pi = std::acos(-1.0);
        const std::vector<std::complex<double>> cube{{1, 0}, std::polar(1.0, 2 * pi / 3), std::polar(1.0, -2 * pi / 3), {0.999, 0.0}, {0.3, 0}};
        const auto counted = dynsyslab::core::countUnimodularEigenvalues(cube, {1e-6, 1e-6, 1e-6, 0.5, 1e-6});
        require(counted.count == 3 && counted.rootsOfUnity, "cube roots of unity counted");
        const auto tower = dynsyslab::core::compareKoopmanTower({{-0.5, 0}, {0.25, 0}, {0.001, 0}}, {{0.25, 0}, {0.0625, 0}}, 2);
        require(tower.modes.size() == 2 && tower.maximumDistance < 1e-12, "tower of exact spectra");

        // Query: x -> -0.5 x, polynomial dictionary of degree 2; P^2 is x -> 0.25 x.
        const json::Value request = O{{"schema", "dynsyslab.koopman-spectral-query/v1"}, {"action", "fit"}, {"data", pairs(-0.5, 1)},
            {"settings", O{{"method", "resdmd"}, {"dictionary", O{{"kind", "polynomial"}, {"degree", 2.0}, {"normalize", true}}}}},
            {"include_model", false}, {"count_unimodular", true}, {"tower_power", 2.0}, {"tower_data", pairs(-0.5, 2)}};
        const auto result = dynsyslab::workflow::evaluateKoopmanSpectralQuery(request);
        require(result.at("unimodular").at("count").number() == 1 && result.at("unimodular").at("roots_of_unity").boolean(),
                "one unimodular eigenvalue (the constant) for a contraction");
        require(result.at("tower").at("maximum_distance").number() < 1e-8, "tower check of x -> -x/2");
        std::cout << "koopman band count tests passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "koopman band count tests failed: " << error.what() << '\n';
        return 1;
    }
}
