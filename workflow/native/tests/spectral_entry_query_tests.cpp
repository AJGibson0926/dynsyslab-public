// spectral_entry on a map cascade with known flips (the logistic map, mu_inf = 3.5699456718709) and on a Henon cascade whose
// Jacobian is the constant b, with a negative control (a lattice that is not geometric with ratio delta) and the multiplier slope
// of a driven flow's flip_cascade (docs/architecture/SPECTRAL_ENTRY.md).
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
        const auto logistic = evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
            "family":{"name":"logistic"},"parameter_start":2.9,"parameter_step":0.05,"levels":8})"));
        auto request = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"spectral_entry","window":{"first":2}})");
        request.at("cascade") = logistic;
        const auto out = evaluateAnalyticQuery(request);
        const auto& s = out.at("summary");
        // Feigenbaum's accumulation point of the logistic map and the constant a_flip = lim delta^k |r_k - r_inf| (k from 0).
        require(std::abs(s.at("mu_inf").number() - 3.5699456718709) < 2e-6, "logistic: mu_inf from the lattice");
        require(s.at("a_flip_spread").number() < 0.01 * s.at("a_flip").number(), "logistic: a_flip converges (spread under 1 percent)");
        require(std::abs(out.at("rows").array()[4].at("ratio").number() - 4.6682) < 1e-3, "logistic: ratio near delta");
        require(out.at("part_a").array().size() == 7, "seven Part A rows");
        require(out.at("part_a").array()[0].at("status").string() == "spectral (first-order)", "status of A3");
        require(out.at("part_a").array()[4].at("status").string() == "needs remainder bound", "status of the margin");

        // Calibration: a reference slope and level reproduce the same u_E at every level by construction.
        auto calibrated = request;
        calibrated.at("reference") = json::parse(R"({"slope":100.0,"mu":3.5,"mu_inf":3.5699456718709})");
        const auto c = evaluateAnalyticQuery(calibrated);
        require(std::abs(c.at("summary").at("u_E").number() - 100.0 * 0.0699456718709) < 1e-6, "calibration: u_E = L |mu - mu_inf|");

        // Henon cascade, constant Jacobian: the determinant per map is ln b.
        const auto henon = evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"map_cascade",
            "family":{"name":"henon","b":0.3},"parameter_start":0,"parameter_step":0.01,"levels":7})"));
        auto hr = request;
        hr.at("cascade") = henon;
        hr.at("window") = json::parse(R"({"first":1})");
        const auto h = evaluateAnalyticQuery(hr);
        require(std::abs(h.at("summary").at("jacobian_per_map").number() - std::log(0.3)) < 1e-6, "henon: ln|det| per map is ln b");

        // Negative control: a geometric lattice with ratio 2 gives a_flip that grows like (delta/2)^k.
        json::Value::Array flips;
        double mu = 1.0;
        for (int k = 0; k < 8; ++k) { flips.push_back(json::Value::Object{{"period", std::pow(2.0, k)}, {"parameter_value", mu}}); mu += std::pow(0.5, k + 1); }
        auto neg = request;
        neg.at("cascade") = json::Value::Object{{"flips", flips}, {"system", "synthetic"}};
        const auto n = evaluateAnalyticQuery(neg);
        require(n.at("summary").at("a_flip_spread").number() > 0.3 * n.at("summary").at("a_flip").number(), "negative control: a_flip does not converge");

        // A driven flow: slopes of the multiplier through -1 for the pendulum at damping 0.4 (the cascade of the cascade-analysis test).
        const auto pendulum = evaluateAnalyticQuery(json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"flip_cascade",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.4},
                      "driver":{"amplitude":1.5,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "initial_state":[-1.5707963267948966,0],"angle_components":[0],"steps_per_period":64,
            "amplitude_range":[1.5,1.6],"initial_step":0.002,"levels":4,"settle_periods":2000,"multiplier_slope":true})"));
        const auto& pf = pendulum.at("flips").array();
        require(pf.size() == 4 && !pf[0].at("multiplier_slope").isNull(), "flip_cascade: multiplier slopes");
        for (const auto& f : pf) require(std::abs(f.at("multiplier_slope").number()) > 0.1, "slope is nonzero (transversal crossing of -1)");
        require(std::abs(pf[2].at("multiplier_slope").number() / pf[1].at("multiplier_slope").number()) > 2.0, "slopes grow from flip to flip");
        auto reg = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"spectral_entry","window":{"first":0},
            "regularity":{"system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.4},
                      "driver":{"amplitude":1.5,"frequency_hz":0.15915494309189535,"phase_radians":0}},
                      "steps_per_period":64,"angle_components":[0],"epsilon":0.2,"max_L":50,"first_level":1}})");
        reg.at("cascade") = pendulum;
        const auto r = evaluateAnalyticQuery(reg);
        const auto& rr = r.at("regularity").at("rows").array();
        require(rr.size() == 3, "regularity rows for levels 1..3");
        require(rr[1].at("min_L_contraction").number() >= 1.0 && rr[1].at("angle_radians").number() > 0, "regularity: L >= 1, angle positive");
        std::cout << "spectral entry query tests passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
