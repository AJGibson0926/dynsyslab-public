// The chain map_cascade / flip_cascade -> crossover_curve -> cascade_corrections, with no value copied by hand
// (docs/architecture/CASCADE_ANALYSIS.md).
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

int main() {
    try {
        using dynsyslab::workflow::evaluateAnalyticQuery;
        // A Henon run with b = -e^(-c), c = 0.1: its "crossover" table carries (m, s, delta), s = 2^m c.
        const auto henon = evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
            "family":{"name":"henon","b":-0.9048374180359595},"parameter_start":0,"parameter_step":0.01,"levels":8})"));
        const auto& table = henon.at("crossover").array();
        require(table.size() == 6, "map_cascade: six crossover rows");
        require(std::abs(table[2].at("s").number() - 0.8) < 1e-9 && table[2].at("m").number() == 3, "map_cascade: s_3 = 8 c");
        require(henon.at("flips").array()[0].at("shrink_s").number() > 0, "map_cascade: shrink_s per flip");

        // A forced flow: the pendulum at beta = 0.4, its flip_cascade report as a run.
        const auto pendulum = evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.4},
                      "driver":{"amplitude":1.5,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "initial_state":[-1.5707963267948966,0],"angle_components":[0],"steps_per_period":64,
            "amplitude_range":[1.5,1.6],"initial_step":0.002,"levels":5,"settle_periods":2000})"));
        require(pendulum.at("flips").array().size() == 5, "flip_cascade: five pendulum flips, stop: " +
                                                              pendulum.at("stop").at("reason").string());
        require(pendulum.at("bracket").string() == "determinant", "flip_cascade: determinant bracket by default");

        // D(s) from a Henon grid, the two runs measured against it with the Henon reference at equal (s, m).
        auto request = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"crossover_curve",
            "henon_grid":{"c_min":0.01,"c_max":0.64,"per_octave":1},"levels":9,"min_level":3,"max_level":7,"bin_width":0.25,
            "henon_reference_levels":4})");
        request.at("runs") = json::Value::Array{henon, pendulum};
        const auto curve = evaluateAnalyticQuery(request);
        require(curve.at("schema").string() == "dynsyslab.crossover-curve/v1", "crossover_curve schema");
        require(curve.at("henon").array().size() == 6, "six Henon cascades on the grid (c = 2^-6 .. 2^-1)");
        require(std::abs(curve.at("midpoint").at("s").number() - 1.293) < 0.1, "midpoint near s = 1.293");
        const auto& runs = curve.at("runs").array();
        require(runs.size() == 2, "two runs");
        require(runs[0].at("max_residual_levels_3_9").number() < 1e-12, "the Henon run against itself");
        require(runs[1].at("max_residual_levels_3_9").number() < 0.03, "the pendulum on the Henon curve at m >= 3");

        // Corrections of the Henon run against that curve: e_m and A_m, Aitken limits.
        auto corrections = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"cascade_corrections"})");
        corrections.at("report") = henon;
        corrections.at("curve") = curve.at("curve");
        const auto c = evaluateAnalyticQuery(corrections);
        require(c.at("ratios").array().size() == 6 && !c.at("ratios").array()[0].at("s").isNull(), "cascade_corrections: ratios with s");
        require(c.at("aitken").array().size() == 6, "cascade_corrections: Aitken limits");
        std::cout << "cascade analysis query tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
