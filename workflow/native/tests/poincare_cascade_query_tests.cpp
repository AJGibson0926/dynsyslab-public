// Tests of the "poincare_cascade" analytic query (PoincareCascadeQuery.cpp) through the entry point the CLI uses: the
// Rossler cascade (flips, crossover table, return-time drift), its crossover table read by crossover_curve, the first
// Rossler band merge as a homoclinic tangency of the return map, and the Chua cascade in alpha at beta = 28 with its
// kinks as switching planes.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
namespace json = dynsyslab::workflow::json;
void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
json::Value run(const std::string& text) { return dynsyslab::workflow::evaluateAnalyticQuery(json::parse(text)); }
}  // namespace

int main() {
    try {
        const auto r = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"poincare_cascade",
            "system":{"name":"rossler","parameters":{"a":0.2,"b":0.2,"c":2.5}}, "parameter":"c", "parameter_range":[2.5,4.3],
            "section":{"component":1,"value":0,"direction":-1}, "initial_state":[1,1,0], "step":0.02, "initial_step":0.05,
            "levels":3, "return_time_drift":{"level":1,"offsets":[0.005,0.0025]},
            "merges":{"levels":1,"starts":[4.5069],"samples":200,"max_images":16}})");
        require(r.at("schema").string() == "dynsyslab.poincare-cascade/v1", "schema");
        const auto& flips = r.at("flips").array();
        require(flips.size() == 3, "three flips");
        std::printf("Rossler query: c_1 %.10f, c_2 %.10f, c_3 %.10f, s_1 %.6f\n", flips[0].at("parameter_value").number(),
                    flips[1].at("parameter_value").number(), flips[2].at("parameter_value").number(), flips[1].at("shrink_s").number());
        require(std::abs(flips[0].at("parameter_value").number() - 2.8324450278629) < 1e-9, "c_1 (Taylor-series driver)");
        require(std::abs(flips[2].at("parameter_value").number() - 4.1242146657) < 1e-6, "c_3 (survey)");
        const auto& x = r.at("crossover").array();
        require(x.size() == 1 && x[0].at("m").number() == 1 && std::abs(x[0].at("delta").number() - 3.5032) < 1e-3, "crossover row");
        const auto& drift = r.at("return_time_drift");
        std::printf("Rossler drift ratio limit %.5f\n", drift.at("ratio_limit").number());
        require(std::abs(drift.at("ratio_limit").number() - 0.1474) < 3e-3, "drift ratio");
        const auto& merge = r.at("band_merges").at("merges").array()[0];
        if (!merge.at("error").isNull()) std::printf("merge error: %s\n", merge.at("error").string().c_str());
        std::printf("Rossler 2->1 merge (homoclinic tangency) c = %.9f, refinement %.1e (survey gap scan 4.5069934)\n",
                    merge.at("parameter").number(-1), merge.at("refinement").number(-1));
        require(std::abs(merge.at("parameter").number(-1) - 4.50699) < 2e-4, "first Rossler merge");

        // Chua's piecewise-linear field: the kinks x = +-1 are switching planes, so no step straddles a jump of Df. The
        // flips are step-independent to 1e-12 and agree with the survey (13.1355625917, 13.5752807971) to 2e-6.
        const auto ch = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"poincare_cascade",
            "system":{"name":"chua","parameters":{"alpha":13.0,"beta":28,"m0":-1.143,"m1":-0.714}}, "parameter":"alpha",
            "parameter_range":[13.0,13.7], "section":{"component":1,"value":0,"direction":-1}, "initial_state":[0.7,0,0],
            "switching_planes":[{"component":0,"value":1},{"component":0,"value":-1}], "step":0.02, "initial_step":0.02,
            "levels":2})");
        const auto& cf = ch.at("flips").array();
        require(cf.size() == 2, "two Chua flips");
        std::printf("Chua query: alpha_1 %.10f, alpha_2 %.10f, log_det - divergence %.1e\n", cf[0].at("parameter_value").number(),
                    cf[1].at("parameter_value").number(), cf[1].at("log_det").number() - cf[1].at("log_det_flow").number());
        require(std::abs(cf[0].at("parameter_value").number() - 13.1355633064) < 1e-8, "Chua alpha_1");
        require(std::abs(cf[1].at("parameter_value").number() - 13.5752825319) < 1e-8, "Chua alpha_2");
        require(std::abs(cf[0].at("parameter_value").number() - 13.1355625917) < 2e-6, "Chua alpha_1 (survey)");

        // The crossover table is crossover_curve's input as it stands.
        json::Value::Object cc{{"schema", "dynsyslab.analytic-query/v1"}, {"operation", "crossover_curve"},
                               {"curve", json::Value::Object{{"log2_s", json::Value::Array{-2.0, 0.0, 2.0, 4.0}},
                                                             {"D", json::Value::Array{8.7, 8.4, 6.5, 4.7}}}},
                               {"runs", json::Value::Array{r}}};
        const auto curve = dynsyslab::workflow::evaluateAnalyticQuery(json::Value(cc));
        require(curve.at("schema").string() == "dynsyslab.crossover-curve/v1", "crossover_curve reads the table");

        std::cout << "poincare_cascade query tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "FAILED: " << e.what() << "\n";
        return 1;
    }
}
