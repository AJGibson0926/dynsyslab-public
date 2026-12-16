// Tests of the one-dimensional map queries (IntervalMapQueries.cpp, InvariantDensityQuery.cpp) through the analytic query
// entry point the CLI uses: the orbit and its cobweb, the orbit diagram with Lyapunov exponents and entropies, the
// invariant density against the exact one, the transfer spectrum, correlations and Kac's lemma.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace json = dynsyslab::workflow::json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
json::Value run(const std::string& text) { return dynsyslab::workflow::evaluateAnalyticQuery(json::parse(text)); }
const double kLn2 = std::log(2.0);
}  // namespace

int main() {
    try {
        const auto orbit = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_orbit",
            "map":{"name":"logistic","parameters":{"r":3.2}},"start":0.3,"transient":500,"count":400,"cobweb_steps":20})");
        require(orbit.at("schema").string() == "dynsyslab.interval-map-orbit/v1", "orbit schema");
        require(orbit.at("cobweb").at("x").array().size() == 41, "cobweb of 20 steps");
        require(orbit.at("lyapunov").at("mean").number() < 0, "period 2 is stable");
        require(std::abs(orbit.at("recurrence").at("recurrence_rate").number() - 0.5) < 0.02, "period 2 recurrence rate");
        require(orbit.at("map").at("label").string() == "Logistic map", "map description");

        const auto circle = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_orbit","map":{"name":"circle_map","parameters":{"omega":0.25,"k":0}},
            "count":1000})");
        require(std::abs(circle.at("rotation_number").number() - 0.25) < 1e-9, "rotation number");

        const auto diagram = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_diagram","map":{"name":"logistic_map"},"parameter":"r",
            "first":3.4,"last":4,"points":61,"transient":500,"samples":64,"lyapunov_iterates":4000})");
        require(diagram.at("orbits").array().size() == 61 && diagram.at("orbits").array()[0].array().size() == 64, "diagram columns");
        const auto& lyapunov = diagram.at("lyapunov").array();
        require(lyapunov.front().number() < 0 && std::abs(lyapunov.back().number() - kLn2) < 0.05, "Lyapunov from period 2 to ln 2");
        const auto& entropy = diagram.at("topological_entropy").array();
        require(diagram.at("entropy_method").string() == "kneading" && entropy.front().number() < 1e-9
                && std::abs(entropy.back().number() - kLn2) < 1e-6, "kneading entropy from 0 to ln 2");
        require(std::abs(diagram.at("exact_entropy").array().back().number() - kLn2) < 1e-12, "exact entropy at r = 4");

        const auto cubic = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_diagram","map":{"name":"cubic_map"},"first":3,"last":4,"points":5,
            "samples":8,"lap_iterates":16})");
        require(cubic.at("entropy_method").string() == "laps"
                && std::abs(cubic.at("topological_entropy").array().back().number() - std::log(3.0)) < 1e-6, "cubic laps entropy");

        const auto density = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"invariant_density","map":{"name":"chebyshev_map","parameters":{"n":2}},
            "bins":200,"orbit_iterates":400000,"spectrum_bins":120,"eigenvalues":6})");
        require(density.at("schema").string() == "dynsyslab.invariant-density/v1", "density schema");
        require(density.at("histogram_l1_error").number() < 0.05, "histogram near the arcsine density");
        require(std::abs(density.at("lyapunov").at("orbit").at("mean").number() - kLn2) < 0.01, "Chebyshev T_2 Lyapunov");
        require(density.at("lyapunov").at("pesin_consistent").boolean(), "Pesin check");
        require(std::abs(density.at("spectrum").at("real").array()[0].number() - 1) < 1e-9, "leading eigenvalue 1");
        const auto& returns = density.at("returns");
        require(std::abs(returns.at("mean_return").number() / returns.at("kac_prediction").number() - 1) < 0.03, "Kac's lemma");

        const auto intermittent = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"invariant_density","map":{"name":"manneville_pomeau"},"bins":100,
            "orbit_iterates":200000,"spectrum_bins":60,"correlation_lags":60})");
        require(intermittent.at("returns").at("measure_source").string() == "Ulam density", "measure from Ulam without an exact density");
        require(intermittent.at("exact_density").isNull(), "no exact density for Manneville-Pomeau");

        bool refused = false;
        try { run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"interval_map_orbit","map":{"name":"logistic","parameters":{"r":5}}})"); }
        catch (const std::invalid_argument&) { refused = true; }
        require(refused, "a parameter outside its range is refused");
    } catch (const std::exception& error) {
        std::cerr << "interval map query tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "interval map query tests passed\n";
    return 0;
}
