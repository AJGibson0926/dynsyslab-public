// family_certificate mode design with "level_frames" and "tilt":"auto" (docs/architecture/CERTIFICATE_COVER.md, "Level
// frames and the tilt"): the pendulum at damping 0.75 to level 2, against the December study (levels_wu.py). About 10 s.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

int main() {
    try {
        const auto query = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"family_certificate","mode":"design",
            "map":{"a":2.25,"kappa":2.25,"omega":1,"beta":0.75},"amplitude":{"center":1.0828402706001137,"radius":2e-8},
            "level_frames":{"flips":[1.0663728624552069,1.0793139059037156,1.0820843842942234,1.0826783527040158],
                            "max_level":2,"steps":256,"start":[-1.57,0]},
            "level_rule":{"b0":1e-6,"r1":3},
            "tilt":{"candidates":[-0.05,0,0.05],"y":[-0.5,0.5],"n_real":9,"n_imag":3,"s_real":2,"s_imag":1},
            "steps_per_period":32,"taylor_order":12,"steps":64,"L":8,"ps":[-1,0,1],"samples_per_cell":1,
            "layout":{"side":0.25,"rows":[[0,-2,2],[1,-2,2]]}})");
        const auto r = dynsyslab::workflow::evaluateAnalyticQuery(query);
        require(r.at("level").number(-1) == 2, "level 2 under the loosened rule");
        const auto& levels = r.at("levels").array();
        require(levels.size() == 3, "rows for levels 0 to 2");
        // the study (DOP853, 1024 steps): conjugacy distances 1.249e-4 and 5.680e-6
        require(std::abs(levels[1].at("d_conj").number() / 1.249e-4 - 1) < 0.02, "level-1 conjugacy distance");
        require(std::abs(levels[2].at("d_conj").number() / 5.680e-6 - 1) < 0.02, "level-2 conjugacy distance");
        require(levels[2].at("f_nodes_val").array().size() == 41, "the 1-D map at 41 nodes");
        // the frame origin is the period-1 saddle, as in family-design.json
        const auto& o = r.at("frame").at("origin").array();
        require(std::abs(o[0].number() + 0.16968536708678056) < 1e-6 && std::abs(o[1].number() - 2.915822971410446) < 1e-6, "frame origin");
        const double tilt = r.at("tilt").number();
        require(tilt == -0.05 || tilt == 0 || tilt == 0.05, "the tilt is a candidate");
        require(r.at("tilt_scores").array().size() == 3 && r.at("heads").array().size() == 3, "tilt scores and heads");
        std::cout << "family design level frames tests passed (tilt " << tilt << ")\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
