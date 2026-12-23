// The analytic query "quotient_spectrum" (core/QuotientSpectrum.hpp): n = 3 against qc_n03.json of
// research/theory-compendium/conj/kappa-hp/qc, and the schema of the containment gate.
#include <dynsyslab/core/Json.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
namespace json = dynsyslab::core::json;
void require(bool ok, const char* m) { if (!ok) throw std::runtime_error(m); }
}  // namespace

int main() {
    try {
        const auto r = dynsyslab::workflow::evaluateAnalyticQuery(json::parse(
            R"({"schema":"dynsyslab.analytic-query/v1","operation":"quotient_spectrum","task":"eigenvalue","n":3})"));
        require(r.at("schema").string() == "dynsyslab.quotient-eigenvalue-certificate/v1", "schema");
        require(r.at("certified").boolean(false), "n = 3 not certified");
        const double kappa = std::stod(r.at("kappa_mid").string());
        require(std::abs(kappa + 0.02797986127105036) < 1e-15, "kappa_3");
        require(r.at("kappa_rad").number(1) < 3.79e-20, "radius of kappa_3 wider than qc_n03.json");
        const auto d = dynsyslab::workflow::evaluateAnalyticQuery(json::parse(
            R"({"schema":"dynsyslab.analytic-query/v1","operation":"quotient_spectrum","task":"disc"})"));
        require(d.at("certified").boolean(false) && d.at("max_k").number(1) < 0.86647, "disc gate");
        std::cout << "quotient spectrum query tests passed\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << "FAILED: " << e.what() << "\n"; return 1; }
}
