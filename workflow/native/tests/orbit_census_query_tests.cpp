// The period-map statistics operations (OrbitCensusQuery.cpp, MergeStatisticsQuery.cpp) and the "integrator":"taylor" option of
// stroboscopic_map, on the driven pendulum theta'' + beta theta' + 2.25 sin theta = 2.25 gamma cos t at small sizes.
// Reference values: research/pendulum-atlas/runs/numerics-2026-12-19/FINDINGS.md (C4, C8, C11).
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

static json::Value query(const std::string& operation, double beta, double gamma, const std::string& extra) {
    auto q = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","system":{"name":"nonlinear_pendulum",
        "parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25},"driver":{"frequency_hz":0.15915494309189535}},
        "angle_components":[0]})");
    q.at("operation") = operation;
    q.at("system").at("parameters").at("damping_n_m_s") = beta;
    q.at("system").at("driver").at("amplitude") = 2.25 * gamma;
    const auto fields = json::parse(extra);
    for (const auto& [key, value] : fields.object()) q.at(key) = value;
    return dynsyslab::workflow::evaluateAnalyticQuery(q);
}

int main() {
    try {
        {   // The Taylor integrator option against DOP853, one period with the monodromy.
            const auto a = query("stroboscopic_map", 0.75, 1.07, R"({"points":[[-1.2,0.4]],"monodromy":true})");
            const auto b = query("stroboscopic_map", 0.75, 1.07, R"({"points":[[-1.2,0.4]],"monodromy":true,"integrator":"taylor"})");
            require(b.at("integrator").string() == "taylor" && b.at("steps_per_period").number() == 40, "taylor settings");
            for (int i = 0; i < 2; ++i)
                require(std::abs(a.at("images").array()[0].array()[i].number() - b.at("images").array()[0].array()[i].number()) < 1e-11,
                        "taylor image");
            for (int i = 0; i < 4; ++i)
                require(std::abs(a.at("monodromies").array()[0].array()[i].number() - b.at("monodromies").array()[0].array()[i].number()) < 1e-10,
                        "taylor monodromy");
        }
        {   // Lyapunov exponent along gamma on both sides of gamma_inf, two values on one parameter line.
            const auto r = query("period_map_lyapunov", 0.75, 1.0, R"({"starts":[[-1.5707963267948966,0],[-1.6,-0.05]],
                "parameter":{"name":"amplitude","values":[2.4361656088,2.4453906089]},"transient":2000,"blocks":4,"block_length":1000,
                "band_count":{"max_level":3,"per_class":256}})");
            require(r.at("schema").string() == "dynsyslab.period-map-lyapunov/v1", "lyapunov schema");
            const auto& rows = r.at("rows").array();
            require(rows[0].at("exponent").number() < 0, "negative below gamma_inf");
            require(rows[1].at("exponent").number() > 0.2, "positive past the first merge");
            require(std::abs(rows[1].at("log_determinant").number() + 0.75 * 2 * 3.141592653589793) < 1e-9, "log det per period");
            require(rows[1].at("kaplan_yorke_dimension").number() > 1, "Kaplan-Yorke dimension");
            require(rows[1].at("runs").array()[0].at("bands").number() == 1, "one band past the first merge");
        }
        {   // Census and basins at (1.8, 2.2): two period-1 attractors with multiplier 0.499, every grid state resolved (C4).
            const auto r = query("attractor_census", 1.8, 2.2, R"({"random_starts":{"count":12,"low":[-3.14159,-4],"high":[3.14159,4]},
                "census":{"settle":1000,"max_period":8,"chaotic_samples":128},"grid":{"low":[-3.14159,-4],"high":[3.14159,4],"counts":[12,12]}})");
            const auto& row = r.at("rows").array()[0];
            require(row.at("attractors").array().size() == 2, "two attractors");
            require(std::abs(row.at("attractors").array()[0].at("largest_multiplier").number() - 0.499) < 2e-3, "multiplier 0.499");
            require(row.at("unresolved_fraction").number() == 0, "all grid states resolved");
            const double f = row.at("basin_fractions").array()[0].number() + row.at("basin_fractions").array()[1].number();
            require(std::abs(f - 1) < 1e-12, "basin fractions sum to one");
        }
        {   // Periodic-orbit counts: N(P^2) = N_1 + 2 N_2 just past the first flip.
            const auto r = query("periodic_orbit_census", 0.75, 1.07, R"({"max_period":2,"low":[-3.14159,-5],"high":[3.14159,5],
                "grid":12,"transient_starts":24})");
            const auto& row = r.at("rows").array()[0];
            const double n1 = row.at("prime_orbits").array()[0].number(), n2 = row.at("prime_orbits").array()[1].number();
            require(n2 >= 1 && row.at("fixed_points").array()[1].number() == n1 + 2 * n2, "fixed-point identity");
        }
        {   // Window order: below gamma_1 period 1, just after it period 2; both in the U-sequence's order trivially.
            const auto r = query("window_order", 0.75, 1.0, R"({"start":[-1.5707963267948966,0],"settle":1500,"max_period":8,
                "parameter":{"name":"amplitude","values":[2.3,2.41]}})");
            require(r.at("rows").array()[0].at("period").number() == 1 && r.at("rows").array()[1].at("period").number() == 2,
                    "periods 1 then 2");
            require(r.at("logistic_u_sequence").array().size() == 10, "U-sequence to period 6");
        }
        {   // The main cycle up to its first flip and the period-3 pair of the range, with where each is born and ends.
            const auto r = query("stable_windows", 0.75, 1.0, R"({"parameter":{"range":[2.385,2.43]},"low":[-3.14159,-4],"high":[3.14159,4],
                "max_period":3,"census_values":3,"seeds":12,"threads":4})");
            bool main = false, three = false;
            for (const auto& w : r.at("windows").array()) {
                main = main || (w.at("period").number() == 1 && std::abs(w.at("end").number() - 2.25 * 1.0663728624552) < 1e-8);
                three = three || (w.at("period").number() == 3 && w.at("born_in_fold").boolean() && std::abs(w.at("birth").number() - 2.25 * 1.07651764839) < 1e-8
                                  && w.at("cycle").array().size() == 3);
            }
            require(main && three, "stable windows of the range");
        }
        {   // Slip rates past the first merge: calibrated below it, slips and the alternating resonance above it.
            const auto r = query("slip_rates", 0.75, 1.0, R"({"start":[-1.5707963267948966,0],"settle":2000,"keep":20000,
                "calibration":2.4425,"parameter":{"name":"amplitude","values":[2.4445]},"max_lag":200})");
            const auto& row = r.at("rows").array()[0];
            require(row.at("slips").number() > 0 && row.at("rate").number() < 0.2, "slips past the merge");
            require(row.at("alternating_modulus").number() > 0 && row.at("alternating_modulus").number() < 1, "alternating modulus");
        }
    } catch (const std::exception& e) {
        std::cerr << "orbit census query test failed: " << e.what() << "\n";
        return 1;
    }
    std::cout << "orbit census query tests passed\n";
    return 0;
}
