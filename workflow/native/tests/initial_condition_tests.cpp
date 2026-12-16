#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/CurveCluster.hpp>
#include <dynsyslab/workflow/Solve.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}
}

int main() {
    try {
        const auto job = dynsyslab::core::json::parse(R"({
          "kind":"solve","system":{"name":"duffing","preset":"double_well_reference","parameters":{}},
          "initial_conditions":{"mode":"default","count":4,"clusters":2,"seed":0,
            "values":[],"ranges":[],"cluster_specs":[
              {"mode":"sphere","seed":17,"values":[],"ranges":[],
               "distribution":{"center":[-1,0],"radius":0.2,"inner_radius":1,"outer_radius":1}},
              {"mode":"uniform","seed":23,"values":[],"ranges":[[0.5,1],[2,3]],
               "distribution":null}]},
          "controller":{"kind":"none"}})");
        const auto first = dynsyslab::workflow::resolveOdeInitialConditions(job);
        const auto second = dynsyslab::workflow::resolveOdeInitialConditions(job);
        require(first.trajectoryCount == 4 && first.stateDimension == 2,
                "initial-condition shape");
        require(first.values == second.values, "seeded generation is not deterministic");
        for (std::size_t row = 0; row < 2; ++row) {
            const double x = first.values[row * 2] + 1.0;
            const double y = first.values[row * 2 + 1];
            require(std::abs(std::sqrt(x * x + y * y) - 0.2) < 1.0e-12,
                    "spherical cluster radius");
        }
        for (std::size_t row = 2; row < 4; ++row)
            require(first.values[row * 2] >= 0.5 && first.values[row * 2] <= 1.0
                && first.values[row * 2 + 1] >= 2.0 && first.values[row * 2 + 1] <= 3.0,
                "uniform cluster bounds");
        const auto encoded = dynsyslab::workflow::odeInitialConditionSetJson(first);
        require(encoded.at("schema").string() == "dynsyslab.initial-conditions/v1"
            && encoded.at("values").array().size() == 4,
            "machine-readable IC response");
        require(dynsyslab::workflow::supportedOdeInitialConditionModes().size() == 14,
                "IC capability list");
        auto partial = job;
        partial.at("initial_conditions").at("cluster_specs") =
            dynsyslab::core::json::parse(R"([null,{"mode":"uniform","seed":5,
              "values":[],"ranges":[[0.5,1],[2,3]],"distribution":null}])");
        const auto inherited = dynsyslab::workflow::resolveOdeInitialConditions(partial);
        auto baselineJob = partial;
        baselineJob.at("initial_conditions").at("cluster_specs") =
            dynsyslab::core::json::parse("[]");
        const auto baseline = dynsyslab::workflow::resolveOdeInitialConditions(baselineJob);
        require(inherited.values[0] == baseline.values[0]
            && inherited.values[1] == baseline.values[1]
            && inherited.values[2] == baseline.values[2]
            && inherited.values[3] == baseline.values[3],
            "null cluster spec did not inherit global defaults");
        // Clusters of their own sizes, one of them drawn: points on a curve by a law along it.
        auto drawn = partial;
        auto& initial = drawn.at("initial_conditions");
        initial.at("count") = 7.0;
        initial.at("cluster_sizes") = dynsyslab::core::json::parse("[2,5]");
        initial.at("cluster_specs") = dynsyslab::core::json::parse(R"([null,{"mode":"curve","shape":"circle","states":[0,1],
            "center":[1,2],"size":0.5,"unit":[1,2],"distribution":"gaussian","mean":0.25,"spread":0.1,"seed":4}])");
        const auto curve = dynsyslab::workflow::resolveOdeInitialConditions(drawn);
        for (std::size_t row = 2; row < 7; ++row) {
            const double x = curve.values[row * 2] - 1, y = (curve.values[row * 2 + 1] - 2) / 2;
            require(std::abs(std::hypot(x, y) - 0.5) < 1e-12 && y > 0.3, "a drawn cluster lies on its curve, near its mean");
        }
        const auto again = dynsyslab::workflow::curveClusterJson(dynsyslab::workflow::curveCluster(initial.at("cluster_specs").array()[1], 2));
        require(dynsyslab::core::json::dump(dynsyslab::workflow::curveClusterJson(dynsyslab::workflow::curveCluster(again, 2))) == dynsyslab::core::json::dump(again),
                "a curve specification reads back as written");
        const std::vector<std::size_t> sizes{2, 5};
        require(dynsyslab::workflow::clusterOf(sizes, 1) == 0 && dynsyslab::workflow::clusterOf(sizes, 2) == 1
                && dynsyslab::workflow::equalClusterSizes(7, 2) == std::vector<std::size_t>({4, 3}), "cluster sizes");
        for (const char* wrong : {"[2,4]", "[7]", "[0,7]", "[2.5,4.5]"}) {
            initial.at("cluster_sizes") = dynsyslab::core::json::parse(wrong);
            bool refused = false;
            try { (void)dynsyslab::workflow::resolveOdeInitialConditions(drawn); } catch (const std::invalid_argument&) { refused = true; }
            require(refused, "cluster sizes that do not add up are refused");
        }
        std::cout << "dynsyslab_initial_condition_tests: PASS\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "dynsyslab_initial_condition_tests: FAIL: " << error.what() << '\n';
        return 1;
    }
}
