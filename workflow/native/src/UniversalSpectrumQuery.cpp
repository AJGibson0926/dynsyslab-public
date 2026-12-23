// Analytic query operation "universal_spectrum": the universal certificates UC1-UC3 for Lanford's operator
// (core/UniversalSpectrum.hpp; docs/architecture/UNIVERSAL_SPECTRUM.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"universal_spectrum",
//  "terms":24,"rho_count":0.015,"threshold":0.0152,"tau":0.005,"product_order":4,"rho_outer":1.6}
// -> "uc1": the eigenvalues of DR(g) outside D(0, rho_count) in disjoint discs (and that there are no others);
//    "uc2": lambda_2^2 against every linear and product rate above rho_count; "uc3": the lower bound of |G'| on Lanford's
//    disc at g.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/UniversalSpectrum.hpp>

namespace dynsyslab::workflow {

json::Value evaluateUniversalSpectrumQuery(const json::Value& request) {
    const int terms = int(request.at("terms").number(jobDefault("universal-spectrum.terms")));
    const auto r = core::certifyUniversalSpectrum(terms, request.at("rho_count").number(jobDefault("universal-spectrum.rho_count")), request.at("threshold").number(jobDefault("universal-spectrum.threshold")),
                                                  request.at("tau").number(jobDefault("universal-spectrum.tau")), int(request.at("product_order").number(jobDefault("universal-spectrum.product_order"))),
                                                  request.at("rho_outer").number(jobDefault("universal-spectrum.rho_outer")));
    json::Value::Array centres, radii, moduli;
    for (double x : r.centre) centres.push_back(x);
    for (double x : r.radius) radii.push_back(x);
    for (double x : r.floatSpectrum) moduli.push_back(x);
    return json::Value::Object{
        {"schema", "dynsyslab.universal-spectrum/v1"}, {"terms", double(terms)}, {"fixed_point_radius", r.fixedPointRadius},
        {"uc1", json::Value::Object{{"proved", r.countProved}, {"rho", r.rhoCount}, {"centres", centres}, {"radii", radii},
                                    {"stable_block_norm", r.stableBlockNorm}, {"float_moduli_below", moduli}, {"note", r.countNote}}},
        {"uc2", json::Value::Object{{"proved", r.nonresonanceProved}, {"lambda2_squared", r.lambda2Squared}, {"rates_checked", double(r.ratesChecked)},
                                    {"nearest_rate", r.nearestRate}, {"nearest_gap", r.nearestRateGap}}},
        {"uc3", json::Value::Object{{"proved", r.derivativeNonzero}, {"min_abs_G_prime", r.derivativeMin}, {"scope", "at g only"}}},
        {"seconds", r.seconds}};
}

}  // namespace dynsyslab::workflow
