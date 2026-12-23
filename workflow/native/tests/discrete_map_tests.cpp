// The planar and 3-D maps of the system library (core/DiscreteMaps.hpp): solves through the job runner, presets and
// the map_cascade query by system id giving the same cascade as the explicit family.
#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/DiscreteMaps.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include <dynsyslab/workflow/Run.hpp>
#include <dynsyslab/workflow/SystemResolution.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>

namespace c = dynsyslab::core;
namespace w = dynsyslab::workflow;
namespace json = w::json;
namespace fs = std::filesystem;
static void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }

static std::vector<double> solve(const std::string& system, const std::string& steps, const fs::path& root, std::size_t dim) {
    const auto job = json::parse(R"({"schema":"dynsyslab.compute-job/v1","kind":"solve","label":"m",
        "system":)" + system + R"(,"time":{"start":0,"stop":)" + steps + R"(,"output_step":1},
        "initial_conditions":{"mode":"default","count":1,"clusters":1},"archive":{"enabled":true}})");
    const auto run = w::executeJob(job, root);
    const auto record = c::readNpz(run.archives.front());
    const auto values = record.arrays.at("values").doubles();
    require(values.size() == (std::stoul(steps) + 1) * dim, "orbit has " + std::to_string(dim) + " columns");
    return values;
}

int main() {
    try {
        const auto root = fs::temp_directory_path() / ("dynsyslab-discrete-map-" + std::to_string(std::rand()));
        std::size_t planar = 0;
        for (const auto& s : c::availableSystems()) planar += s.family == "map" && s.stateDimension > 1;
        require(planar == 3, "three maps of dimension > 1, found " + std::to_string(planar));
        // Classical Henon attractor: bounded, and equal to direct iteration.
        auto v = solve(R"({"name":"henon_map","family":"map","preset":"classical"})", "2000", root, 2);
        c::DiscreteMap henon("henon_map", {{"a", 1.4}, {"b", 0.3}});
        double z[2] = {0, 0}, n[2];
        for (int i = 0; i < 2000; ++i) { henon.apply(z, n); z[0] = n[0]; z[1] = n[1]; }
        require(z[0] == v[2 * 2000] && z[1] == v[2 * 2000 + 1], "solve equals direct iteration");
        require(std::abs(z[0]) < 1.5 && std::abs(z[1]) < 0.5, "attractor bounded");
        // Presets and parameters are one entry: area-preserving by preset, or by parameter on the default.
        const auto byPreset = w::resolveSystemDefinition({"henon_map", "area_preserving", {}}).configuration;
        const auto byParameter = w::resolveSystemDefinition({"henon_map", "", {{"a", 0.6}, {"b", -1.0}}}).configuration;
        require(byPreset.parameters == byParameter.parameters, "preset equals its parameters");
        v = solve(R"({"name":"henon_map","family":"map","preset":"area_preserving"})", "5000", root, 2);
        require(*std::max_element(v.begin(), v.end(), [](double a, double b) { return std::abs(a) < std::abs(b); }) < 3, "area-preserving orbit bounded");
        // Jacobian against differences, all maps.
        for (const auto& d : c::discreteMapCatalogue()) {
            c::DiscreteMap map(d.identifier, {});
            const std::size_t k = map.dimension();
            std::vector<double> x(k, 0.3), J(k * k), f0(k), f1(k);
            for (std::size_t i = 0; i < k; ++i) x[i] += 0.1 * double(i);
            map.jacobian(x.data(), J.data());
            for (std::size_t j = 0; j < k; ++j) {
                auto y = x; y[j] += 1e-6; map.apply(y.data(), f1.data()); y[j] -= 2e-6; map.apply(y.data(), f0.data());
                for (std::size_t i = 0; i < k; ++i) require(std::abs((f1[i] - f0[i]) / 2e-6 - J[i * k + j]) < 1e-6, d.identifier + ": Jacobian");
            }
        }
        v = solve(R"({"name":"henon_like_3d_map","family":"map","preset":"coupled"})", "500", root, 3);
        bool refused = false;
        try { (void)c::resolveDiscreteMapSystem({"henon_map", "", {{"a", 9.0}}}); } catch (const std::invalid_argument&) { refused = true; }
        require(refused, "a = 9 is refused");
        // map_cascade by system id equals the explicit family.
        const auto bySystem = w::evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
            "system":{"name":"henon_map","parameters":{"b":0.3}},"parameter_start":0.2,"parameter_step":0.01,"levels":6})"));
        const auto byFamily = w::evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
            "family":{"name":"henon","b":0.3},"parameter_start":0.2,"parameter_step":0.01,"levels":6})"));
        const auto& a = bySystem.at("flips").array(); const auto& b = byFamily.at("flips").array();
        require(a.size() == 6 && a.size() == b.size(), "six flips");
        for (std::size_t i = 0; i < a.size(); ++i) require(a[i].at("parameter").number() == b[i].at("parameter").number(), "same flips");
        require(std::abs(a[0].at("parameter").number() - 0.3675) < 1e-3, "first Henon flip a = 0.3675 (b = 0.3)");
        std::error_code ignored;
        fs::remove_all(root, ignored);
    } catch (const std::exception& error) {
        std::cerr << "discrete map tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "discrete map tests passed\n";
    return 0;
}
