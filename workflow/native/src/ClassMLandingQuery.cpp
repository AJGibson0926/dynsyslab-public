// Analytic query operation "class_m_landing".
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"class_m_landing","event":"merge","delta1":[1e-2,1e-3],"lambda_star":[0.01,0.02],
//  "domain":1.1,"r_star":0.05,"r_deep":1e-3,"ratio":1.02,"min_scale":2e-9,"grid_step":0.002,"max_sweeps":200000,
//  "modes":1,"order":1,"terms_w":34,"terms_u":14}
// Solves the certified manifold of the period-doubling operator (core/CertifiedJets.hpp, stages 1-3, about a minute), takes the map f of the
// named event ("merge": critical orbit 0 -> 1 -> -p -> p, k0 = 3; "full_chaos": k0 = 2) and, for every pair (delta1, lambda_star) (numbers or
// lists), returns rigorous lower bounds of the landing constant a1 and of the bound-period constant c1, an upper bound of B, and the verdict on
// inequality (S) of HR-O2-O3-2026-12-21.md section 3.3 (core/ClassMLanding.hpp has the definitions and the proofs). "delta1" is the radius of C,
// "r_star" and "r_deep" the scales of the bound period. No iterate count m is needed: a1 comes from a Lyapunov weight on a partition (ratio,
// min_scale, grid_step set its cells). Also returns the enclosure of f(1.1) over the event box (the trapping interval [-1.1, 1.1] needs it
// above -1.1) and the range of psi' on z in [0, 1].
// Wang & Young, Ann. of Math. 167 (2008) 349, Definition 1.1; Misiurewicz 1981, Publ. Math. IHES 53:17. Returns dynsyslab.class-m-landing/v1; every
// "holds" is a computer-assisted statement in outward-rounded interval arithmetic; a missing ProgressSink budget never changes a number.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/CertifiedJets.hpp>

#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
std::vector<double> numbers(const json::Value& v, double fallback) {
    std::vector<double> out;
    if (v.isNull()) return out;
    if (std::holds_alternative<json::Value::Array>(v.storage())) { for (const auto& x : v.array()) out.push_back(x.number()); }
    else out.push_back(v.number(fallback));
    return out;
}
json::Value one(const c::ClassMResult& r) {
    return json::Value::Object{
        {"delta1", r.delta1}, {"lambda_star", r.lambdaStar}, {"computed", r.computed}, {"budget_exhausted", r.budgetExhausted},
        {"a1", r.a1}, {"a1_at", r.a1At}, {"cells", double(r.cells)}, {"sweeps", double(r.sweeps)}, {"weights_converged", r.weightsConverged},
        {"image_in_domain", r.imageInDomain}, {"bound_period_holds", r.boundPeriodHolds}, {"bound_period_note", r.boundPeriodNote},
        {"a_low", r.aLow}, {"a_high", r.aHigh}, {"h_low", r.hLow}, {"mu_deep", r.muDeep}, {"mu_star", r.muStar}, {"kappa_product", r.kappaProduct},
        {"K", r.K}, {"c1", r.c1}, {"B", r.B}, {"exponent", r.exponent}, {"s_holds", r.sHolds}, {"s_margin_log", r.sMarginLog},
        {"s_ratio", r.sRatio}, {"s_sharp_holds", r.sSharpHolds}, {"s_sharp_margin_log", r.sSharpMarginLog}};
}
}  // namespace

json::Value evaluateClassMLandingQuery(const json::Value& request) {
    c::ClassMOptions o;
    o.enabled = true;
    o.event = request.at("event").string("merge");
    o.landingSteps = o.event == "full_chaos" ? 2 : 3;
    if (o.event != "merge" && o.event != "full_chaos") throw std::invalid_argument("class_m_landing: event is merge or full_chaos");
    o.delta1List = numbers(request.at("delta1"), 1e-3);
    o.lambdaList = numbers(request.at("lambda_star"), 0.02);
    for (const double d : o.delta1List) if (!(d > 0 && d < 0.2)) throw std::invalid_argument("class_m_landing: delta1 must be in (0, 0.2)");
    for (const double l : o.lambdaList) if (!(l > 0 && l <= 0.25)) throw std::invalid_argument("class_m_landing: lambda_star must be in (0, 1/4]");
    o.domain = request.at("domain").number(jobDefault("class-mlanding.domain"));
    o.rStar = request.at("r_star").number(jobDefault("class-mlanding.r_star"));
    o.rDeep = request.at("r_deep").number(jobDefault("class-mlanding.r_deep"));
    o.ratio = request.at("ratio").number(jobDefault("class-mlanding.ratio"));
    o.minScale = request.at("min_scale").number(jobDefault("class-mlanding.min_scale"));
    o.gridStep = request.at("grid_step").number(jobDefault("class-mlanding.grid_step"));
    o.maxSweeps = std::size_t(request.at("max_sweeps").number(jobDefault("class-mlanding.max_sweeps")));
    if (!(o.ratio > 1.0005 && o.ratio < 1.5 && o.minScale >= 1e-12 && o.gridStep > 1e-4 && o.rStar > o.rDeep && o.rDeep > 0))
        throw std::invalid_argument("class_m_landing: ratio in (1.0005, 1.5), min_scale >= 1e-12, grid_step > 1e-4, r_star > r_deep > 0");
    const auto r = c::certifiedJets(int(request.at("modes").number(1)), int(request.at("order").number(1)), int(request.at("terms_w").number(jobDefault("class-mlanding.terms_w"))),
                                    int(request.at("terms_u").number(jobDefault("class-mlanding.terms_u"))), 3, o);
    json::Value::Array rows, log;
    for (const auto& x : r.classM) rows.push_back(one(x));
    for (const auto& line : r.log) log.push_back(line);
    json::Value::Object out{{"schema", "dynsyslab.class-m-landing/v1"}, {"event", o.event}, {"domain", o.domain}, {"rows", rows}, {"log", log}};
    if (!r.classM.empty()) {
        const auto& x = r.classM.front();
        out["f_at_1_1"] = json::Value::Object{{"text", x.fAt11}, {"lo", x.fAt11Lo}, {"hi", x.fAt11Hi}, {"above_minus_1_1", x.trappingInterval11}};
        out["psi_prime"] = json::Value::Object{{"lo", x.psiPrimeLo}, {"hi", x.psiPrimeHi}};
        bool all = true;
        for (const auto& y : r.classM) all = all && y.sHolds;
        out["s_holds_all"] = all;
    }
    out["note"] = "a1, c1 are lower bounds and B an upper bound, computed in outward-rounded interval arithmetic over the event's Krawczyk box "
                  "(the merge parameter itself is not a double; the landing f^3(0) = p holds exactly at it). s_holds is the literal (S) with "
                  "exponent 4 (needs exponent <= 4); s_sharp uses the computed exponent 2 / ln(mu_deep).";
    return out;
}

}  // namespace dynsyslab::workflow
