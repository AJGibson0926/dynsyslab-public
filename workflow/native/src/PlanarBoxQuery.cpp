// Analytic operation "planar_box": the certified box of the planar renormalization step, Theorem Q4' of Chapter Q
// (core/PlanarBox.hpp; docs/architecture/PLANAR_BOX.md; Lanford 1982, Bull. AMS 6:427; de Carvalho, Lyubich & Martens 2005,
// J. Stat. Phys. 121:611).
//
// {"operation":"planar_box","mode":"coupling","L":24,"r1":0.0015,"eta":0.008,"S_K":..,"rho_out":2.2}
//    -> c2sharp, N(beta_f), N(alpha_f) over the f-ball and C_N^# = S_K (2 c2sharp + N(beta) + N(alpha)/sqrt(rho_out - c)).
// {"operation":"planar_box","mode":"box","mu":..,"beta":..,"gamma":..,"theta":..,"r1":..,"ru":0,"c1":1,"P":1,
//  "CN_sharp":..,"K":..,"e1":..,"eta_max":..[,"b":..]}   -> Theorem Q4' (the largest b0, or the inequalities at b).
// {"operation":"planar_box","mode":"scan","L":24,"radii":[..],"aspect":1,"CN_sharp":..,"CN_sharp_old":2.935e4,"K":..,
//  "e1":..,"eta_max":..}   -> the cone at each r1 and both b0 (Theorem Q4 as first stated, Theorem Q4').
// {"operation":"planar_box","mode":"q2","eta":0.014,"e1":1e-6,"tau0":0.001,"sig0":0.018,"r_W":1.45,"r_W_out":1.8,
//  "rho_out":2.2[,"eta_step":0.001,"eta_max":0.03]}   -> the Theorem Q2 constants K, S_K, C_N, Rouche margins (core/Q2Constants.hpp,
//  interval arithmetic); with "eta_step", the largest eta on the grid that passes (over a small grid of tau0, sig0, r_W).
// The scalar domain constants S_K and K of the other modes come from mode "q2" (or constants_box.py, exact rationals).
#include <dynsyslab/core/PlanarBox.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/core/Q2Constants.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
json::Value boxJson(const c::PlanarBoxResult& r) {
    return json::Value::Object{{"holds", r.holds}, {"b0", r.b0}, {"lambda", r.lambda}, {"rho_f", r.rhoF}, {"x1", r.x1}, {"x2", r.x2},
                               {"x3", r.x3}, {"x4", r.x4}, {"x1w", r.x1w}, {"M", r.M}, {"B", r.B}, {"G", r.G}, {"T", r.T}, {"Omega_u", r.OmegaU},
                               {"Omega_s", r.OmegaS}, {"margin_unstable", r.marginUnstable}, {"margin_stable", r.marginStable},
                               {"margin_stay", r.marginStay}, {"margin_exit", r.marginExit}, {"margin_M_minus_G", r.marginMG},
                               {"binding", r.binding}, {"slope", r.slope}, {"slope_u", r.slopeU}};
}
}  // namespace

static json::Value q2Json(const c::Q2Constants& r) {
    return json::Value::Object{{"holds", r.holds}, {"failure", r.failure}, {"eta", r.eta}, {"tau0", r.tau0}, {"sig0", r.sig0}, {"r_W", r.rW},
                               {"s", r.s}, {"alpha", r.alpha}, {"univalence", r.univ}, {"m_W", r.mW}, {"n0", r.n0}, {"r_N", r.rN}, {"m_N", r.mN},
                               {"kappa0", r.kappa0}, {"kappa", r.kappa}, {"S", r.S}, {"K", r.K}, {"Delta", r.Delta}, {"tau_e", r.tauE},
                               {"sigma_e", r.sigmaE}, {"C_N", r.CN}, {"rouche_margin", r.rouche}, {"univalence_out", r.univOut},
                               {"m_W_out", r.mWOut}, {"m_V_out", r.mVOut}, {"Lgam_out", r.LgamOut}, {"Mgam_out", r.MgamOut},
                               {"Delta_out", r.DeltaOut}, {"C_N_out", r.CNOut}, {"rouche_margin_out", r.roucheOut}, {"S_k", r.Sk},
                               {"r2", r.r2}, {"S_K", r.SK}, {"R_N", r.RN}, {"R_D", r.RD}};
}

json::Value evaluatePlanarBoxQuery(const json::Value& q) {
    const std::string mode = q.at("mode").isNull() ? "box" : q.at("mode").string();
    json::Value::Object out{{"schema", "dynsyslab.planar-box/v1"}, {"mode", mode}};
    if (mode == "q2") {
        c::Q2Input in;
        in.eta = q.at("eta").number(jobDefault("planar-box.eta")); in.e1 = q.at("e1").number(jobDefault("planar-box.e1")); in.tau0 = q.at("tau0").number(jobDefault("planar-box.tau0"));
        in.sig0 = q.at("sig0").number(in.eta + 0.004); in.rW = q.at("r_W").number(jobDefault("planar-box.r_W")); in.rWOut = q.at("r_W_out").number(jobDefault("planar-box.r_W_out"));
        in.rhoOut = q.at("rho_out").number(jobDefault("planar-box.rho_out")); in.L = std::size_t(q.at("L").number(jobDefault("planar-box.L"))); in.arcs = std::size_t(q.at("arcs").number(jobDefault("planar-box.arcs")));
        out["q2"] = q.at("eta_step").isNull() ? q2Json(c::q2Constants(in))
                                              : q2Json(c::q2LargestEta(in, in.eta, q.at("eta_step").number(), q.at("eta_max").number(jobDefault("planar-box.eta_max"))));
        return out;
    }
    if (mode == "coupling") {
        const auto r = c::centredCoupling(std::size_t(q.at("L").number(jobDefault("planar-box.L"))), q.at("r1").number(jobDefault("planar-box.r1")), q.at("eta").number(jobDefault("planar-box.eta")),
                                          q.at("S_K").number(1), q.at("rho_out").number(jobDefault("planar-box.rho_out")), q.at("tail_weight").number(1));
        out["c2sharp"] = r.c2sharp; out["N_beta"] = r.normBeta; out["N_beta_u"] = r.normBetaU; out["N_alpha"] = r.normAlpha;
        out["N_alpha_u"] = r.normAlphaU; out["N_beta_w"] = r.normBetaW; out["N_alpha_w"] = r.normAlphaW;
        out["N_beta_g"] = r.normBetaG; out["N_alpha_g"] = r.normAlphaG; out["N_Dbeta"] = r.normDBeta; out["N_Dalpha"] = r.normDAlpha;
        out["c2sharp_u"] = r.c2sharpU; out["c2sharp_w"] = r.c2sharpW; out["factor_w"] = r.factorW; out["CN_sharp_w"] = r.CNsharpW; out["Rf2_low"] = r.secondDerivativeLow; out["factor"] = r.factor; out["CN_sharp"] = r.CNsharp;
        return out;
    }
    c::PlanarBoxInput in;
    in.CNsharp = q.at("CN_sharp").number(); in.CNsharpW = q.at("CN_sharp_w").number(0); in.K = q.at("K").number(); in.e1 = q.at("e1").number(); in.etaMax = q.at("eta_max").number();
    if (mode == "box") {
        in.mu = q.at("mu").number(); in.beta = q.at("beta").number(); in.gamma = q.at("gamma").number(); in.theta = q.at("theta").number();
        in.r1 = q.at("r1").number(); in.ru = q.at("ru").number(0); in.c1 = q.at("c1").number(1); in.P = q.at("P").number(1);
        out["q4prime"] = boxJson(q.at("b").isNull() ? c::planarBoxQ4Prime(in) : c::planarBoxAt(in, q.at("b").number()));
        out["b0_q4"] = c::planarBoxQ4(in);
        return out;
    }
    if (mode == "scan") {
        std::vector<double> radii;
        for (const auto& x : q.at("radii").array()) radii.push_back(x.number());
        const auto rows = c::planarBoxScan(std::size_t(q.at("L").number(jobDefault("planar-box.L"))), radii, in.CNsharp, q.at("CN_sharp_old").number(jobDefault("planar-box.CN_sharp_old")),
                                           in.K, in.e1, in.etaMax, q.at("aspect").number(1), in.CNsharpW);
        json::Value::Array a;
        for (const auto& r : rows)
            a.push_back(json::Value::Object{{"r1", r.r1}, {"ru", r.ru}, {"mu", r.mu}, {"beta", r.beta}, {"gamma", r.gamma}, {"theta", r.theta},
                                            {"Omega", r.Omega}, {"b0_q4", r.b0Q4}, {"q4prime", boxJson(r.q4prime)}});
        out["rows"] = a;
        return out;
    }
    throw std::invalid_argument("planar_box: mode must be q2, coupling, box or scan");
}

// Operation "ndim_box": Theorem Q4'_n (research/theory-compendium/NDIM.md, sections 3.4 and 8) in dimension n = 2 + m. The
// Q2 scalars S, kappa, R_D, R_N, m_N on the ball (eta = eta_max, e1) give K_n (core::transverseConstant); the box and scan
// modes are those of "planar_box" with K replaced by K_n; C_N^# and C_N,w^# are reused (Theorem Q2_n).
// {"operation":"ndim_box","mode":"scan","m":1,"radii":[0.0013,0.0015],"CN_sharp":1714.24,"CN_sharp_w":1452.40,"e1":1e-6,
//  "eta_max":0.008[,"tau0":0.001,"sig0":0.012,"r_W":1.45,"K_floor":3.0388,"omega":1,"T_sup":[[..],[..]]]}
// K_floor (optional) is a lower floor for K (the published planar K), so m = 0 reproduces the published planar numbers.
json::Value evaluateNdimBoxQuery(const json::Value& q) {
    c::Q2Input in;
    in.eta = q.at("eta_max").number(jobDefault("planar-box.eta_max_2")); in.e1 = q.at("e1").number(jobDefault("planar-box.e1")); in.tau0 = q.at("tau0").number(jobDefault("planar-box.tau0"));
    in.sig0 = q.at("sig0").number(in.eta + 0.004); in.rW = q.at("r_W").number(jobDefault("planar-box.r_W")); in.L = std::size_t(q.at("L").number(jobDefault("planar-box.L")));
    const c::Q2Constants k = c::q2Constants(in);
    if (!k.holds) throw std::runtime_error("ndim_box: the Q2 constants fail on this ball: " + k.failure);
    const std::size_t m = std::size_t(q.at("m").number(1));
    const double Kn = std::max(c::transverseConstant(k, in.e1, m), q.at("K_floor").number(0));
    json::Value request = q;
    request.object()["K"] = Kn;
    json::Value out = evaluatePlanarBoxQuery(request);
    out.object()["schema"] = std::string("dynsyslab.ndim-box/v1");
    out.object()["m"] = double(m);
    out.object()["K_n"] = Kn;
    out.object()["K_planar"] = c::transverseConstant(k, in.e1, 0);
    out.object()["q2"] = q2Json(k);
    if (!q.at("T_sup").isNull()) {   // item 2(d): e(F) from enclosed bounds on |T_ij|, against b0 (mode box)
        std::vector<std::vector<double>> T;
        for (const auto& row : q.at("T_sup").array()) {
            T.emplace_back();
            for (const auto& x : row.array()) T.back().push_back(x.number());
        }
        const double e = c::transverseSize(T, q.at("omega").number(1));
        out.object()["transverse_size"] = e;
        if (!out.at("q4prime").isNull()) out.object()["transverse_size_below_b0"] = e <= out.at("q4prime").at("b0").number();
    }
    return out;
}

}  // namespace dynsyslab::workflow
