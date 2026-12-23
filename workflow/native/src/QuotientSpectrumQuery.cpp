// Analytic query operation "quotient_spectrum": the certified transfer eigenvalues kappa_n (odd n) of the quotient operator of
// the Feigenbaum fixed point and the containment gate of the Koenigs form (core/QuotientSpectrum.hpp;
// docs/architecture/QUOTIENT_SPECTRUM.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"quotient_spectrum","task":"eigenvalue","n":21}
//   optional "N" (Galerkin size), "seed" (decimal seed of kappa_n), "terms" (terms of the fixed point, 34), "r" (1.2),
//   "wide" (true: the fixed point on 256-bit midpoints, "wide_terms" terms (56), cached in "fixed_point_file"; for n up to 61)
// {"task":"disc","r":1.5}   the injectivity and containment certificate of disc_cert.py
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/QuotientSpectrum.hpp>

#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace {
json::Value eigenvalue(const json::Value& request) {
    const int n = int(request.at("n").number(1));
    if (n < 1 || n % 2 == 0) throw std::invalid_argument("quotient_spectrum: n must be odd and positive");
    core::QuotientOptions o;
    o.N = int(request.at("N").number(0));
    o.r = request.at("r").number(o.r);
    o.fixedPointTerms = std::size_t(request.at("terms").number(double(o.fixedPointTerms)));
    o.wideFixedPoint = request.at("wide").boolean(false);
    o.wideTerms = std::size_t(request.at("wide_terms").number(double(o.wideTerms)));
    if (!request.at("fixed_point_file").isNull()) o.fixedPointFile = request.at("fixed_point_file").string();
    if (!request.at("seed").isNull()) o.seedKappa = request.at("seed").string();
    const auto c = core::certifyQuotientEigenvalue(n, o);
    return json::Value::Object{
        {"schema", "dynsyslab.quotient-eigenvalue-certificate/v1"}, {"certified", c.certified}, {"n", double(c.n)}, {"N", double(c.N)},
        {"r", o.r}, {"kappa_mid", c.kappaMid}, {"kappa_rad", c.kappaRad}, {"d_mid", c.dMid}, {"d_rad", c.dRad}, {"d1_mid", c.d1Mid},
        {"d1_rad", c.d1Rad}, {"factor_mid", c.factorMid}, {"factor_rad", c.factorRad}, {"W", c.W}, {"Y", c.Y}, {"Z0", c.Z0},
        {"normA", c.normA}, {"q", c.q}, {"tauK", c.tauK}, {"fixed_point_err", c.fixedPointErr}, {"seconds", c.seconds}};
}
json::Value disc(const json::Value& request) {
    const auto d = core::certifyKoenigsDisc(request.at("r").number(jobDefault("quotient-spectrum.r")), std::size_t(request.at("terms").number(jobDefault("quotient-spectrum.terms"))));
    return json::Value::Object{{"schema", "dynsyslab.koenigs-disc-certificate/v1"}, {"certified", d.certified}, {"x0", d.x0},
                               {"lambda", d.lambda}, {"disc_radius", d.discRadius}, {"min_real_part", d.minRealPart}, {"max_k", d.maxK}};
}
}  // namespace

json::Value evaluateQuotientSpectrumQuery(const json::Value& request) {
    const std::string task = request.at("task").string();
    if (task == "eigenvalue") return eigenvalue(request);
    if (task == "disc") return disc(request);
    throw std::invalid_argument("quotient_spectrum: task is eigenvalue or disc");
}

}  // namespace dynsyslab::workflow
