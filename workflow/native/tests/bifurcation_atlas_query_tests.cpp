// The operations bifurcation_curve and parameter_atlas (BifurcationCurveQuery.cpp, ParameterAtlasQuery.cpp) on the driven
// pendulum theta'' + beta theta' + 2.25 sin theta = 2.25 gamma cos t at small sizes. Reference values: the first flip at
// beta = 0.75 (gamma = 1.0663729, FORCED_PERIODIC_ORBITS.md; Taylor 2005, section 12.5) and the second (1.0793139).
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

static json::Value query(const std::string& operation, const std::string& extra) {
    auto q = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","system":{"name":"nonlinear_pendulum",
        "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
        "driver":{"amplitude":2.4,"frequency_hz":0.15915494309189535}},
        "angle_components":[0],"taylor_order":14,"steps_per_period":32,
        "parameters":{"p0":{"name":"damping_n_m_s","label":"beta"},"p1":{"name":"amplitude","scale":2.25,"label":"gamma"}}})");
    q.at("operation") = operation;
    const auto fields = json::parse(extra);
    for (const auto& [key, value] : fields.object()) q.at(key) = value;
    return dynsyslab::workflow::evaluateAnalyticQuery(q);
}

int main() {
    try {
        {   // The period-1 flip curve through beta = 0.75: the scan finds the first flip, the continuation stays on 1 + tr + det = 0.
            const auto r = query("bifurcation_curve", R"({"curves":[{"label":"flip 1","test":"flip","map":"P","iterate":1,
                "scan":{"p0":0.75,"p1":[1.05,1.075,25],"state":[-1.5707963267948966,0],"settle":300},
                "p0_range":[0.72,0.78],"max_points":400,"initial_step":2e-3,"max_step":1e-2}]})");
            require(r.at("schema").string() == "dynsyslab.bifurcation-curves/v1", "schema");
            const auto& c = r.at("curves").array().at(0);
            require(c.at("error").isNull(), "curve error: " + c.at("error").string());
            require(std::abs(c.at("start").at("p1").number() - 1.0663729) < 2e-6, "first flip at beta 0.75");
            require(c.at("branches").array().size() == 2, "both directions");
            std::size_t points = 0;
            for (const auto& b : c.at("branches").array()) {
                require(b.at("stop").string() == "left_parameter_box", "branch stops at the box: " + b.at("stop").string());
                for (const auto& p : b.at("points").array()) {
                    ++points;
                    const double g = 1 + p.at("trace").number() + p.at("determinant").number();
                    require(std::abs(g) < 1e-7, "multiplier -1 along the curve");
                    require(std::abs(p.at("determinant").number() - std::exp(-2 * 3.141592653589793 * p.at("p0").number())) < 1e-9,
                            "Liouville determinant");
                }
            }
            require(points > 5, "points on the curve");
        }
        {   // The second flip (period 2) by a scan.
            const auto r = query("bifurcation_curve", R"({"curves":[{"label":"flip 2","test":"flip","map":"P","iterate":2,
                "scan":{"p0":0.75,"p1":[1.068,1.0805,25],"state":[-1.5707963267948966,0],"settle":400},
                "p0_range":[0.745,0.755],"max_points":50}]})");
            const auto& c = r.at("curves").array().at(0);
            require(c.at("error").isNull(), "flip 2 error: " + c.at("error").string());
            require(std::abs(c.at("start").at("p1").number() - 1.0793139) < 2e-6, "second flip at beta 0.75");
        }
        {   // A small atlas: the mirror pair of period-1 sinks below the first flip, of period-2 sinks between the flips, with the flip curve overlaid.
            const auto r = query("parameter_atlas", R"({"box":{"p0":[0.74,0.76],"p1":[1.05,1.075]},"base":[2,5],"max_depth":1,
                "max_settle":800,"lyapunov_periods":200,"starts":[[-1.5707963267948966,0],[1.0,0.5]],
                "overlay":{"curves":[{"label":"flip 1","test":"flip","iterate":1,"scan":{"p0":0.75,"p1":[1.05,1.075,25],
                "state":[-1.5707963267948966,0],"settle":300},"p0_range":[0.74,0.76],"max_points":50}]}})");
            require(r.at("schema").string() == "dynsyslab.parameter-atlas/v1", "atlas schema");
            const auto n0 = std::size_t(r.at("grid").array()[0].number()), n1 = std::size_t(r.at("grid").array()[1].number());
            require(n0 == 4 && n1 == 10, "final grid");
            const auto& labels = r.at("labels").array();
            std::string low, high;
            for (const auto& c : r.at("classes").array()) {
                if (c.at("index").number() == labels[0].number()) low = c.at("name").string();
                if (c.at("index").number() == labels[(n1 - 1) * n0].number()) high = c.at("name").string();
            }
            require(low == "P1+P1", "a mirror pair of period-1 sinks at gamma 1.05: " + low);
            require(high == "P2+P2", "a mirror pair of period-2 sinks at gamma 1.074: " + high);
            require(r.at("viewer_payload").at("schema").string() == "dynsyslab.viewer.payload/v1", "viewer payload");
            require(r.at("overlay").at("curves").array().at(0).at("error").isNull(), "overlay curve");
            // Restyle without recomputing: one class keeps its band, the rest share "other".
            auto q = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"parameter_atlas","legend":{"max_classes":1}})");
            q.at("atlas") = r;
            const auto s = dynsyslab::workflow::evaluateAnalyticQuery(q);
            const auto& fig = s.at("viewer_payload").at("figures").array().at(0);
            require(fig.at("traces").array().at(0).at("category_labels").array().size() == (r.at("classes").array().size() > 1 ? 2u : 1u), "restyled legend");
            require(s.at("labels").array().size() == r.at("labels").array().size(), "restyle keeps the labels");
            require(!s.at("overlay").isNull(), "restyle keeps the overlay");
            q.at("atlas") = json::Value::Object{{"schema", "dynsyslab.analytic-result/v1"}, {"result", r}};   // a result record
            require(dynsyslab::workflow::evaluateAnalyticQuery(q).at("labels").array().size() == r.at("labels").array().size(), "restyle a record");
        }
        std::cout << "bifurcation_atlas_query_tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "bifurcation_atlas_query_tests failed: " << e.what() << "\n";
        return 1;
    }
}
