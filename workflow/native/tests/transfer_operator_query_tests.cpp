// Tests of the "transfer_operator" analytic query (TransferOperatorQuery.cpp) through the entry point the CLI uses: two
// spaces for one map (the Blaschke circle map on its analytic space and on L^2), the cycle-expansion cross-check, the
// ResDMD (L^2 Koopman) view, and 2-D Ulam on the forced pendulum's period map past the Feigenbaum point.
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
        const auto b = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"transfer_operator",
            "map":{"name":"blaschke_circle","parameters":{"r":0.5,"alpha":0.7}},
            "spaces":[{"kind":"analytic","radius":0.05},{"kind":"l2"}], "size":20, "eigenvalues":8, "vectors":2,
            "pseudospectrum":{"box":[-1.2,1.2,-1.2,1.2],"points":9}, "cycle_expansion":{"max_period":10},
            "resdmd":{"degree":16,"samples":1000}})");
        require(b.at("schema").string() == "dynsyslab.transfer-operator/v1", "schema");
        const auto& spectra = b.at("spectra").array();
        require(spectra.size() == 2, "two spaces");
        const auto& analytic = spectra[0];
        std::printf("Blaschke query: essential radius %g (%s), exact error %.2e\n", analytic.at("essential").at("radius").number(),
                    analytic.at("essential").at("status").string().c_str(), analytic.at("exact_error").number(-1));
        require(analytic.at("essential").at("radius").number() == 0 && analytic.at("exact_error").number() < 1e-8, "analytic space");
        require(analytic.at("eigenpairs").array()[1].at("stable").boolean(), "-mu stable");
        require(spectra[1].at("eigenpairs").array()[1].at("inside_essential").boolean(), "L2: inside the essential radius");
        require(analytic.at("pseudospectrum").at("minimum").array().size() == 81, "pseudospectrum grid");
        require(analytic.at("densities").array().size() == 2, "densities");
        const auto& checks = b.at("cycle_expansion").at("cross_check").array();
        require(checks.size() >= 3, "converged cycle-expansion resonances");
        double worst = 0;
        for (const auto& c : checks) worst = std::max(worst, c.at("distance_to_stable").array()[0].number(1));
        std::printf("Blaschke: %zu cycle-expansion resonances within %.2e of the stable Fourier eigenvalues\n", checks.size(), worst);
        require(worst < 1e-4, "cycle expansion against Galerkin");
        require(b.at("resdmd").at("residuals").array().size() > 0, "ResDMD view");

        const auto p = run(R"({"schema":"dynsyslab.analytic-query/v1","operation":"transfer_operator",
            "system":{"name":"nonlinear_pendulum","parameters":{"length_m":1,"mass_kg":1,"gravity_m_s2":2.25,"damping_n_m_s":0.75},
                      "driver":{"amplitude":2.4525,"frequency_hz":0.15915494309189535,"phase_radians":0}},
            "box":[-3.141592653589793,3.141592653589793,-4,4], "angle_x":true, "steps_per_period":96,
            "space":{"kind":"bv"}, "size":28, "samples":4, "refine":1, "noise":0, "eigenvalues":6, "vectors":1})");
        const auto& u = p.at("spectra").array()[0];
        const auto& pairs = u.at("eigenpairs").array();
        std::printf("pendulum period map, gamma = 1.09, Ulam 28 x 28: %g boxes kept, escape %.2e, lambda_1 = %.12f, |lambda_2| = %.4f\n",
                    u.at("ulam").at("active_boxes").number(), u.at("ulam").at("escape").number(),
                    pairs[0].at("real").number(), pairs[1].at("modulus").number());
        require(std::abs(pairs[0].at("real").number() - 1) < 1e-9, "pendulum: eigenvalue 1");
    } catch (const std::exception& error) {
        std::cerr << "transfer operator query tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "transfer operator query tests passed\n";
    return 0;
}
