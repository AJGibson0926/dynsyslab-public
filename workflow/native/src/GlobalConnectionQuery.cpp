// Analytic query operation "global_connection": the certified pieces of conjecture C1, the global connection between the
// area-preserving fixed point F_c and the degenerate fixed point F* of planar renormalization
// (core/connection/GlobalConnection.hpp; docs/architecture/GLOBAL_CONNECTION.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"global_connection",
//  "degree":26,"norm_degree":30,"domain":[cx,cy,rx,ry],"henon_a":4.1361661,"rho":0.9,"tau":0.2,"rho_minus":0.34,
//  "isolation":false,"conservative":false}
// -> "fixed_point": the Newton-Kantorovich certificate of F_c (Y, Z, r, the scaling lambda); "spectrum": the certified
//    count of eigenvalues of DR outside D(0, rho) with their discs (hypothesis X2); "spectrum_minus": the same count at
//    rho_minus (input (S-)); "conservative": certificate CA (CA1 count, CA2 l_0(v_2) != 0, CA3 nondegenerate fixed point);
//    "isolation": the count outside D(0, 0.095) that isolates -0.1166 (degree 38); "parts": the status of the six parts
//    of the C1 certificate, with the remaining obstacle of each open part.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/connection/GlobalConnection.hpp>

namespace dynsyslab::workflow {
namespace cn = dynsyslab::core::connection;

namespace {
json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (double x : v) a.push_back(x);
    return a;
}
json::Value part(const char* name, const char* status, const char* detail) {
    return json::Value::Object{{"part", std::string(name)}, {"status", std::string(status)}, {"detail", std::string(detail)}};
}
}  // namespace

json::Value evaluateGlobalConnectionQuery(const json::Value& request) {
    cn::AreaPreservingSettings s;
    s.planar.degree = int(request.at("degree").number(jobDefault("global-connection.degree")));
    s.planar.normDegree = int(request.at("norm_degree").number(s.planar.normDegree));
    if (!request.at("domain").isNull()) {
        const auto& d = request.at("domain").array();
        s.planar.domain = {d.at(0).number(), d.at(1).number(), d.at(2).number(), d.at(3).number()};
    }
    s.henonA = request.at("henon_a").number(s.henonA);
    s.rho = request.at("rho").number(s.rho);
    s.tau = request.at("tau").number(s.tau);
    s.rhoMinus = request.at("rho_minus").number(s.rhoMinus);
    s.isolation = request.at("isolation").boolean(false);
    s.conservative = request.at("conservative").boolean(false);
    const auto r = cn::certifyAreaPreservingFixedPoint(s);
    json::Value::Array spectrum;
    for (const auto& z : r.floatSpectrum) spectrum.push_back(json::Value::Array{z.real(), z.imag()});
    const auto& c = r.fixedPoint;
    const auto& sp = r.spectrum;
    const json::Value fixedPoint = json::Value::Object{
        {"proved", c.proved}, {"Y", c.Y}, {"Z", c.Z}, {"Z_finite", c.ZFinite}, {"Z_tail", c.ZTail}, {"r", c.r},
        {"norm_A", c.normA}, {"theta", c.theta}, {"lambda", json::Value::Array{c.sigma.lo, c.sigma.hi}},
        {"seconds", c.seconds}, {"note", c.note}};
    const auto specJson = [](const cn::SpectrumCertificate& x) {
        return json::Value::Object{{"proved", x.proved}, {"rho", x.rho}, {"unstable_centres", numbers(x.centre)},
                                   {"unstable_radii", numbers(x.radius)}, {"stable_block_norm", x.worstColumn}, {"eta", x.eta},
                                   {"seconds", x.seconds}, {"note", x.note}};
    };
    const json::Value spec = specJson(sp);
    json::Value::Array parts{
        part("F_c", c.proved ? "certified" : "failed", "unique fixed point of R in the ball B(phi0, r) of the weighted l1 space"),
        part("X2", sp.proved ? "certified" : "failed",
             "exactly two eigenvalues of DR outside D(0, rho) for every map of the F_c ball, in the full Henon-like space"),
        part("S-", r.spectrumMinus.proved ? "certified" : "not run or failed", "the same two eigenvalues are the only ones outside D(0, rho_minus)"),
        part("isolation of -0.1166", r.isolation.proved ? "certified" : "not run or failed",
             "exactly six eigenvalues outside D(0, 0.095) (8.72, 2, -0.2489, -0.2455, -0.1326, -0.1166), each simple and real, "
             "in disjoint discs"),
        part("CA conservative branch", r.conservative.ca1 && r.conservative.ca2 && r.conservative.ca3 ? "certified" : "not run or failed",
             "CA1 exactly delta_c and 2 outside D(0, 0.34); CA2 d s_0(F_c)[v_2] != 0; CA3 1 - phi_x - phi_y != 0 at the fixed point"),
        part("1-2 local unstable manifold and flip curve", "open",
             "parametrization method on the certified F_c ball; needs the flip event function of a planar map"),
        part("3 orbit segment", "open",
             "float connection found (PlanarConnection, bidisc (0.4, 0.4; 1.55)): 12 levels from s = 0.01 to F*, "
             "Jacobian 1.4e-9 and bidisc distance 0.13 to F* at level 11; Newton-Kantorovich for the sequence not built"),
        part("4 transverse entry into Chapter Q's box", "open", "needs part 3 and the map from the bidisc norm to Chapter Q's norm N"),
        part("5-6 flip curve in the middle and |w| > 0", "open", "needs part 3")};
    return json::Value::Object{{"schema", "dynsyslab.global-connection/v1"}, {"degree", double(s.planar.degree)},
                               {"domain", json::Value::Array{s.planar.domain.cx, s.planar.domain.cy, s.planar.domain.rx, s.planar.domain.ry}},
                               {"float_residual", r.floatResidual}, {"float_lambda", r.floatSigma},
                               {"float_spectrum", spectrum}, {"fixed_point", fixedPoint}, {"spectrum", spec}, {"r_min", r.rMin},
                               {"spectrum_minus", specJson(r.spectrumMinus)}, {"isolation", specJson(r.isolation)},
                               {"conservative", json::Value::Object{
                                   {"ca1", r.conservative.ca1}, {"ca2", r.conservative.ca2}, {"ca3", r.conservative.ca3},
                                   {"count", specJson(r.conservative.count)},
                                   {"eigenvalue_2", json::Value::Object{{"proved", r.conservative.eigen2.proved}, {"mu", r.conservative.eigen2.mu},
                                                                        {"radius", r.conservative.eigen2.radius}, {"note", r.conservative.eigen2.note}}},
                                   {"fixed_point", json::Value::Array{r.conservative.p.lo, r.conservative.p.hi}},
                                   {"one_minus_phix_minus_phiy", json::Value::Array{r.conservative.flipDenominator.lo, r.conservative.flipDenominator.hi}},
                                   {"ell0_v2", json::Value::Array{r.conservative.ell0.lo, r.conservative.ell0.hi}},
                                   {"s0_fc", json::Value::Array{r.conservative.s0.lo, r.conservative.s0.hi}},
                                   {"note", r.conservative.note}}},
                               {"eigenvector_mu3", json::Value::Object{
                                   {"proved", r.mu3.pair.proved}, {"mu", r.mu3.pair.mu}, {"radius", r.mu3.pair.radius},
                                   {"ell0", json::Value::Array{r.mu3.at.ell0.lo, r.mu3.at.ell0.hi}},
                                   {"flip", json::Value::Array{r.mu3.at.flip.lo, r.mu3.at.flip.hi}}, {"note", r.mu3.note}}},
                               {"parts", parts}};
}

}  // namespace dynsyslab::workflow
