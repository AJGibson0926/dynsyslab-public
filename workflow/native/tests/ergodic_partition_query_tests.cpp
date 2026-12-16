// The analytic query "ergodic_partition" (workflow/ErgodicPartitionQuery.cpp): standard-map tori and chaos, oscillating
// and rotating orbits of the conservative pendulum, and coexisting attractors of the driven damped pendulum, whose
// components must agree with attractor identity found independently from the stroboscopic samples.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace json = dynsyslab::workflow::json;
namespace c = dynsyslab::core;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

static long component(const json::Value& report, std::size_t i) {
    return long(report.at("orbits").array().at(i).at("component").number(-2));
}

int main() {
    try {
        constexpr double pi = 3.141592653589793238462643383279502884;
        // Standard map, k = 0.5: (0.3, 1.9) and its 3rd image lie on one torus; (0.3, 2.6) on another; a short chaotic run at
        // k = 6 is flagged.
        auto query = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"ergodic_partition",
            "map":{"name":"standard","k":0.5},"transient":0,"samples":20000,
            "starts":[[0.3,1.9],[2.6869446,2.6271373],[0.3,2.6],[3.0,0.2]],"diffusion":{"neighbours":2}})");
        // The 3rd image of (0.3, 1.9) under p' = p + k sin(theta), theta' = theta + p' (computed here, mod 2 pi).
        double theta = 0.3, p = 1.9;
        for (int n = 0; n < 3; ++n) { p = std::fmod(p + 0.5 * std::sin(theta) + 2 * pi, 2 * pi); theta = std::fmod(theta + p, 2 * pi); }
        query.at("starts").array()[1] = json::Value(json::Value::Array{json::Value(theta), json::Value(p)});
        auto report = dynsyslab::workflow::evaluateAnalyticQuery(query);
        require(report.at("schema").string() == "dynsyslab.ergodic-partition/v1", "schema");
        require(report.at("converged").number() == 4, "standard-map orbits at k = 0.5 converge");
        require(component(report, 0) == component(report, 1), "an orbit and its image share a component");
        require(component(report, 0) != component(report, 2), "different tori are different components");
        require(report.at("orbits").array()[0].at("diffusion").array().size() == 3, "three diffusion coordinates for four orbits");

        query.at("map").at("k") = json::Value(6.0);
        query.at("samples") = json::Value(40.0);
        report = dynsyslab::workflow::evaluateAnalyticQuery(query);
        require(report.at("not_converged").number() == 4, "40 chaotic samples are not converged");
        require(component(report, 0) == -1, "unconverged orbits get no component");

        // Conservative pendulum (no drive: the driver frequency is the sampling clock, T = 0.7).
        auto pendulum = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"ergodic_partition",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":1,"damping_n_m_s":0},
                      "driver":{"amplitude":0,"frequency_hz":1.4285714285714286,"phase_radians":0}},
            "starts":[[1,0],[0,0.9588510772084060],[2,0],[0,2.6],[0,-2.6]],"angle_components":[0],
            "box":{"lower":[-3.141592653589793,-4],"upper":[3.141592653589793,4]},
            "transient":0,"samples":4000,"steps_per_period":64})");
        report = dynsyslab::workflow::evaluateAnalyticQuery(pendulum);
        require(report.at("converged").number() == 5, "pendulum orbits converge");
        require(component(report, 0) == component(report, 1), "one energy level of the libration is one component");
        require(report.at("components").array().size() == 4, "two librations and two rotations");
        require(component(report, 3) != component(report, 4), "rotations of opposite sense differ");

        // Driven damped pendulum at a parameter with mirror-twin attractors (the flip cascade of band_merge_query_tests).
        auto driven = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"ergodic_partition",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
                      "driver":{"amplitude":2.385,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "starts":[[-1.5707963267948966,0],[1.5707963267948966,0],[-1.2,0.5],[1.2,-0.5],[0.3,0.2],[-0.3,-0.2]],
            "angle_components":[0],"transient":400,"samples":256,"steps_per_period":256})");
        report = dynsyslab::workflow::evaluateAnalyticQuery(driven);
        // Attractor identity, independently: the end state of i lies on the sampled orbit of j.
        c::SystemConfiguration config;
        config.identifier = "nonlinear_pendulum";
        for (const auto& [name, value] : driven.at("system").at("parameters").object()) config.parameters[name] = value.number();
        config.driver = {2.385, 0.15915494309189535, 0};
        const auto system = c::createSystem(config);
        c::StroboscopicSettings settings;
        settings.stepsPerPeriod = 256;
        settings.angles = {0};
        std::vector<std::vector<std::vector<double>>> orbits;
        for (const auto& start : driven.at("starts").array()) {
            std::vector<double> x{start.array()[0].number(), start.array()[1].number()};
            for (int n = 0; n < 400; ++n) x = c::stroboscopicMap(*system, config.driver, settings, x);
            std::vector<std::vector<double>> samples;
            for (int n = 0; n < 64; ++n) { samples.push_back(x); x = c::stroboscopicMap(*system, config.driver, settings, x); }
            orbits.push_back(samples);
        }
        const auto same = [&](std::size_t i, std::size_t j) {
            for (const auto& y : orbits[j]) {
                const double dtheta = std::remainder(orbits[i].back()[0] - y[0], 2 * pi);
                if (std::hypot(dtheta, orbits[i].back()[1] - y[1]) < 1e-5) return true;
            }
            return false;
        };
        std::size_t attractors = 0;
        for (std::size_t i = 0; i < orbits.size(); ++i) {
            require(component(report, i) >= 0, "driven pendulum orbits converge after the transient");
            bool first = true;
            for (std::size_t j = 0; j < i; ++j) if (same(i, j)) first = false;
            if (first) ++attractors;
            for (std::size_t j = 0; j < orbits.size(); ++j)
                require((component(report, i) == component(report, j)) == same(i, j), "components agree with attractor identity");
        }
        require(report.at("components").array().size() == attractors, "one component per attractor");
        std::cout << "ergodic_partition query: " << attractors << " driven-pendulum attractors\n";
    } catch (const std::exception& error) {
        std::cerr << "ergodic_partition query test failed: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
