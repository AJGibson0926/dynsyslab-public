// The batched stroboscopic map P^N with DP^N (StroboscopicMapQuery.cpp) on the damped driven pendulum
// theta'' + beta theta' + a sin theta = A cos t: the flow's divergence is -beta, so det DP^N = exp(-2 pi beta N) exactly
// (Liouville's formula; Guckenheimer & Holmes 1983, sec. 1.5). Also: P^3 equals three calls of P^1, DP^N matches central
// differences, and the result does not depend on the number of threads.
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace json = dynsyslab::workflow::json;

static void require(bool condition, const std::string& message) { if (!condition) throw std::runtime_error(message); }

static json::Value query(const std::string& points, int periods, bool monodromy, int threads) {
    auto q = json::parse(R"({"schema":"dynsyslab.analytic-query/v1","operation":"stroboscopic_map",
        "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
                  "driver":{"amplitude":2.4363906088502557,"frequency_hz":0.15915494309189535,"phase_radians":0}},
        "angle_components":[0],"steps_per_period":512})");
    q.at("points") = json::parse(points);
    q.at("periods") = double(periods);
    q.at("monodromy") = monodromy;
    q.at("threads") = double(threads);
    return dynsyslab::workflow::evaluateAnalyticQuery(q);
}

int main() {
    try {
        const double pi = 3.141592653589793, beta = 0.75;
        const auto three = query("[[-1.5707963267948966,0],[0.3,1.2],[2.9,-0.4]]", 3, true, 2);
        require(three.at("schema").string() == "dynsyslab.stroboscopic-map/v1", "schema");
        require(three.at("images").array().size() == 3 && three.at("monodromies").array().size() == 3, "one image per point");
        const double expected = std::exp(-2 * pi * beta * 3);
        for (const auto& m : three.at("monodromies").array()) {
            const auto& a = m.array();
            const double ad = a[0].number() * a[3].number(), bc = a[1].number() * a[2].number(), det = ad - bc;
            std::cout << "det DP^3 " << det << " exp(-6 pi beta) " << expected << '\n';
            // the entries are O(10-100) and det is 7e-7, so compare against the cancellation scale |ad| + |bc|
            require(std::abs(det - expected) < 1e-12 * (std::abs(ad) + std::abs(bc)) + 1e-10 * expected,
                    "det DP^N = exp(-2 pi beta N)");
        }

        // P^3 = P o P o P through single-period calls, angles on the branch nearest the start
        auto x = json::parse("[[0.3,1.2]]");
        for (int k = 0; k < 3; ++k) x = json::Value::Array{query(json::dump(x), 1, false, 1).at("images").array()[0]};
        const auto& direct = three.at("images").array()[1].array();
        const auto& stepped = x.array()[0].array();
        const double turns = (direct[0].number() - stepped[0].number()) / (2 * pi);
        require(std::abs(turns - std::round(turns)) < 1e-9 && std::abs(direct[1].number() - stepped[1].number()) < 1e-9,
                "P^3 agrees with three periods of P modulo 2 pi");
        require(std::abs(direct[0].number() - 0.3) <= pi + 1e-12, "the image angle is on the branch nearest the start");

        // DP^N against central differences, and thread independence
        const double h = 1e-6;
        const auto fd = query("[[0.300001,1.2],[0.299999,1.2],[0.3,1.200001],[0.3,1.199999]]", 3, false, 1).at("images").array();
        const auto& m = three.at("monodromies").array()[1].array();
        for (int r = 0; r < 2; ++r) {
            const double d0 = (fd[0].array()[r].number() - fd[1].array()[r].number()) / (2 * h);
            const double d1 = (fd[2].array()[r].number() - fd[3].array()[r].number()) / (2 * h);
            require(std::abs(d0 - m[r * 2].number()) < 1e-5 * (1 + std::abs(d0)), "DP^N column 0 by differences");
            require(std::abs(d1 - m[r * 2 + 1].number()) < 1e-5 * (1 + std::abs(d1)), "DP^N column 1 by differences");
        }
        const auto serial = query("[[-1.5707963267948966,0],[0.3,1.2],[2.9,-0.4]]", 3, true, 1);
        require(json::dump(serial.at("images")) == json::dump(three.at("images")) &&
                    json::dump(serial.at("monodromies")) == json::dump(three.at("monodromies")),
                "threads do not change the result");
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
