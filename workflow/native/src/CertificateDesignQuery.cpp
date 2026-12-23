// family_certificate modes "design" and "items", and the analytic operation "hr_constants" (core/CertificateDesign.hpp,
// core/FamilyItems.hpp, core/HrConstants.hpp; docs/architecture/FAMILY_CERTIFICATE.md, HR_CONSTANTS.md).
//
// design: {"mode":"design","map":..,"amplitude":{"center":A,"radius":R},"frame":{..}|"levels":[level rows],"tilt":t,
//          "periods":N,"layout":{"side":0.25,"rows":[[k,jLow,jHigh],..]},"samples_per_cell":3,"h":[..],"L":24,
//          "ps":[-1,-0.5,0,0.5,1],"p_degree":2,"steps":320,"critical_guess":s0,
//          "level_rule":{"c2sharp":32.6516,"r1":0.0038,"b0":1.27e-9},"propose":{"defect":5.4e-5,"r1":0.0038,"ru":0,"graph_slope":0}} (ru: anisotropic box; graph_slope: Lemma S)
//   -> level, frame and periods (for the certificate's chart), heads at each p, "polynomial" (P's rows by p-degree) and,
//      with "propose", J = [-a, a] and the predicted margins. Floating point: design values only.
// items: {"mode":"items","L":24,"r1":0.0038,"polynomial":..,"a":0.26,"R":2e-8,"delta1":..,"deltaJ":..,"e_bound":..,
//         "b0":1.27e-9,"pieces":52} -> items 1 to 3 of Hypothesis F in interval arithmetic.
// hr_constants: {"operation":"hr_constants","parts":["c0","trap","eigenvector"],"rows":[{"r":..,"mu":..,...}] |
//                "cone":{"L":24,"radii":[0,1e-4,...,0.0038]},"r1":0.0038,"b0":5.44e-12,"q4prime":false,"margins":[...],
//                "boxes":[[r1,b0],..],"pieces":4000}
#include "CertificateCoverSupport.hpp"
#include "JobDefaults.hpp"
#include "LevelFrameQuery.hpp"

#include <dynsyslab/core/FamilyItems.hpp>
#include <dynsyslab/core/HrConstants.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using namespace cover;

namespace {
json::Value numbers(const std::vector<double>& v) { json::Value::Array a; for (double x : v) a.push_back(x); return a; }
std::vector<double> doubles(const json::Value& v, std::vector<double> fallback = {}) {
    if (v.isNull()) return fallback;
    std::vector<double> out;
    for (const auto& x : v.array()) out.push_back(x.number());
    return out;
}
json::Value parts(const std::vector<std::complex<double>>& z, bool imag) {
    json::Value::Array a;
    for (const auto& x : z) a.push_back(imag ? x.imag() : x.real());
    return a;
}
std::vector<std::complex<double>> complexes(const json::Value& re, const json::Value& im) {
    const auto r = doubles(re), i = doubles(im);
    std::vector<std::complex<double>> out;
    for (std::size_t k = 0; k < r.size(); ++k) out.emplace_back(r[k], i.at(k));
    return out;
}
c::HeadPolynomial polynomialOf(const json::Value& v, std::size_t L) {
    c::HeadPolynomial P;
    P.L = L;
    for (const auto& row : v.array()) {
        P.coefficient.push_back(doubles(row));
        if (P.coefficient.back().size() != 2 * L) throw std::invalid_argument("family_certificate: each polynomial row has 2L numbers");
    }
    return P;
}
json::Value frameJson(const c::ForwardChartFrame& f) {
    return json::Value::Object{{"critical", numbers({f.critical[0], f.critical[1]})}, {"origin", numbers({f.origin[0], f.origin[1]})},
                               {"u", numbers({f.u[0], f.u[1]})}, {"e", numbers({f.e[0], f.e[1]})}, {"lambda", f.lambda}, {"pi_c", f.piC}};
}
}  // namespace

json::Value evaluateFamilyDesign(const json::Value& q) {
    json::Value::Object chart = q.object();
    json::Value::Object out{{"schema", "dynsyslab.family-design/v1"}};
    if (!q.at("levels").isNull()) {   // choose the level from the study's level rows (levels_wu format)
        std::vector<c::LevelCandidate> cands;
        for (const auto& r : q.at("levels").array())
            cands.push_back({int(r.at("n").number()), r.at("b_N").number(), r.at("discs").at("r1.2").at("conj").number(INFINITY)});
        const auto& rule = q.at("level_rule");
        const auto choice = c::chooseLevel(cands, rule.at("c2sharp").number(jobDefault("certificate-design.c2sharp")), rule.at("r1").number(jobDefault("certificate-design.r1")), rule.at("b0").number(jobDefault("certificate-design.b0")));
        if (choice.level < 0) throw std::runtime_error("family_certificate design: " + choice.reason);
        for (const auto& r : q.at("levels").array())
            if (int(r.at("n").number()) == choice.level) {
                chart["frame"] = json::Value::Object{{"critical", r.at("critical_point")}, {"origin", r.at("frame_o")}, {"u", r.at("frame_u")},
                                                     {"e", r.at("frame_e")}, {"lambda", r.at("Lambda")}, {"pi_c", r.at("pi_c")}};
                chart["periods"] = r.at("N").number();
            }
        out["level"] = double(choice.level);
        out["level_reason"] = choice.reason;
    }
    std::vector<double> levelH;
    double radius = q.at("amplitude").at("radius").number(0);
    if (!q.at("level_frames").isNull()) {   // build the level rows here (core/LevelFrames.hpp), then choose as above
        c::ChartOracle map = oracleOf(json::Value(json::Value::Object{{"map", q.at("map")}, {"amplitude", json::Value::Object{{"center", 0.0}}},
            {"frame", json::Value::Object{{"critical", numbers({0, 0})}, {"origin", numbers({0, 0})}, {"u", numbers({1, 0})},
                                          {"e", numbers({0, 1})}, {"lambda", 1.0}, {"pi_c", 0.0}}}}), 64);
        const auto lf = designLevelFrames(q.at("level_frames"), map, q.at("amplitude").at("center"), q.at("level_rule"));
        out["levels"] = lf.json;
        out["gamma"] = lf.gamma;
        if (!lf.refinement.isNull()) out["gamma_refinement"] = lf.refinement;
        if (!lf.stopped.empty()) out["levels_stopped"] = lf.stopped;
        if (lf.choice.level < 0) {   // no level meets the rule: report the rows, which say how far each level got
            out["level"] = json::Value();
            out["level_reason"] = lf.choice.reason;
            return out;
        }
        const auto& row = lf.rows.at(std::size_t(lf.choice.level));
        c::ForwardChartFrame f = row.frame;
        chart["frame"] = frameJson(f);
        chart["periods"] = double(row.N);
        json::Value::Object amp = q.at("amplitude").isNull() ? json::Value::Object{} : q.at("amplitude").object();
        amp["center"] = lf.gamma;
        if (amp.find("radius") == amp.end() && lf.radius > 0) { amp["radius"] = lf.radius; radius = lf.radius; out["radius_default"] = lf.radius; }
        chart["amplitude"] = amp;
        levelH = row.conjugacy;
        out["level"] = double(lf.choice.level);
        out["level_reason"] = lf.choice.reason;
    }
    c::ChartOracle o = oracleOf(json::Value(chart), int(q.at("steps").number(jobDefault("certificate-design.steps"))));
    {   // The chart's s scale, carried by the length of e (|lambda| s e is the step from the critical point). The level-5
        // pendulum's chart has |dX/ds| near 0.5 at s = 0, which its layout and tilt sampling assume; a steeper chart (the
        // Josephson junction: about 40) is not monotone across the layout, so "auto" rescales s to that slope.
        double scale = 1;
        if (std::holds_alternative<double>(q.at("s_scale").storage())) scale = q.at("s_scale").number();
        else {
            const double slope = std::abs(o.evaluate({std::complex<double>(0, 0)}, o.gamma, 0, false).dx.at(0));
            if (slope > 1) scale = 0.5 / slope;
        }
        o.frame.e = {scale * o.frame.e[0], scale * o.frame.e[1]};
        out["s_scale"] = scale;
    }
    if (q.at("tilt").isNull() || std::holds_alternative<double>(q.at("tilt").storage())) {
        o.frame = c::tiltedFrame(o.frame, q.at("tilt").number(0));
    } else {   // "auto" or an options object: the tilt with the largest sampled min |dX/ds| (core/LevelFrames.hpp)
        const auto t = designTilt(q.at("tilt"), o, o.gamma.real());
        o.frame = c::tiltedFrame(o.frame, t.tilt);
        json::Value::Array scores;
        for (const auto& sc : t.scores)
            scores.push_back(json::Value::Object{{"tilt", sc.tilt}, {"min_slope", sc.minSlope}, {"points", double(sc.points)}});
        out["tilt"] = t.tilt;
        out["tilt_scores"] = scores;
    }
    // Default: the level-5 pendulum's layout (hypothesis-checks/family-design.json), in that chart's s. Its critical point
    // is s* = 2.1618 with dt/ds = -0.4322 there (t = (X - c) / (v - c)). Unless "layout_map" is "none" (the default with an
    // explicit layout; "auto" maps an explicit one too), the chart is normalized to that one: with this chart's s* and
    // dt/ds, rho = -0.4322 / (dt/ds) and the line's base point and e become critical + |lambda| (s* - 2.1618 rho) e and
    // rho e, so the same cells cover the same part of D_out here, in the design and in the covers (which take the frame
    // given here). At level 4 of the same pendulum dt/ds is -0.257, and unnormalized cells stop at |x^2 - c| = 1.5.
    const json::Value defaultLayout = json::parse(R"({"side":0.25,"rows":[[0,-7,31],[1,-7,31],[2,-7,31],[3,-6,31],[4,-6,31],[5,-5,30],
        [6,-5,30],[7,-4,29],[8,-3,28],[9,-2,27],[10,-1,26],[11,1,25],[12,3,23],[13,6,21],[14,12,16]]})");
    constexpr double kRefS = 2.1618, kRefSlope = -0.4322;
    const auto& lay = q.at("layout").isNull() ? defaultLayout : q.at("layout");
    const std::size_t L = std::size_t(q.at("L").number(jobDefault("certificate-design.L")));
    const double gamma = o.gamma.real(), R = radius;
    const auto ps = doubles(q.at("ps"), {-1, -0.5, 0, 0.5, 1});
    double guess = q.at("critical_guess").isNull() ? std::numeric_limits<double>::quiet_NaN() : q.at("critical_guess").number();
    const auto& lm = q.at("layout_map");
    const std::string lmode = std::holds_alternative<std::string>(lm.storage()) ? lm.string() : (q.at("layout").isNull() ? "auto" : "none");
    if (lmode == "auto" && q.at("head_samples").isNull()) {
        const auto cr = c::designCritical(o, gamma, guess);
        const double slope = o.extrapolated({std::complex<double>(cr.s, 0)}, gamma, 0).dx.at(0).real() / (cr.v - cr.c);
        const double rho = kRefSlope / slope, shift = std::abs(o.frame.lambda) * (cr.s - kRefS * rho);
        auto& f = o.frame;
        for (int i = 0; i < 2; ++i) f.critical[std::size_t(i)] += shift * f.e[std::size_t(i)];
        f.e = {rho * f.e[0], rho * f.e[1]};
        guess = kRefS;
        out["layout_map"] = json::Value::Object{{"s_star", cr.s}, {"c", cr.c}, {"v", cr.v}, {"dt_ds", slope}, {"rho", rho}};
    }
    const double side = lay.at("side").number(jobDefault("certificate-design.side"));
    const int k = int(q.at("samples_per_cell").number(jobDefault("certificate-design.samples_per_cell")));
    std::vector<std::complex<double>> samples;
    for (const auto& r : lay.at("rows").array())
        for (int j = int(r.array().at(1).number()); j <= int(r.array().at(2).number()); ++j)
            for (int a = 0; a < k; ++a)
                for (int b = 0; b < k; ++b)
                    samples.emplace_back(j * side + ((a + 0.5) / k - 0.5) * side, r.array().at(0).number() * side + ((b + 0.5) / k - 0.5) * side);
    // h: given, or ("auto", the default without "h") fitted on the chart at p = 0 from the level's conjugacy (core
    // fitChartConjugacy); the level frames' h belongs to the 1-D reduction along W^u, not to the chart's line.
    std::vector<double> h = q.at("h_start").isNull() ? levelH : doubles(q.at("h_start"));   // h_start: the fit's start
    std::vector<c::HeadSamples> sampled(ps.size());
    if (!q.at("head_samples").isNull()) {   // the chart samples of an earlier run ("diagnostics":{"samples":true}): no oracle calls
        const auto& hsIn = q.at("head_samples").array();
        if (hsIn.size() != ps.size()) throw std::invalid_argument("family_certificate design: head_samples has one entry per p");
        for (std::size_t i = 0; i < ps.size(); ++i) {
            const auto cr = doubles(hsIn[i].at("critical"));
            sampled[i].critical = {cr.at(0), cr.at(1), cr.at(2)};
            sampled[i].values.x = complexes(hsIn[i].at("x_re"), hsIn[i].at("x_im"));
            sampled[i].values.f2 = complexes(hsIn[i].at("f2_re"), hsIn[i].at("f2_im"));
        }
    }
    if (std::holds_alternative<json::Value::Array>(q.at("h").storage())) h = doubles(q.at("h"));
    else try {
        const auto n = c::adaptedNorm(L, q.at("propose").at("r1").number(jobDefault("certificate-design.r1")), 1, 2.2, q.at("propose").at("ru").number(0));
        const auto at0 = std::find(ps.begin(), ps.end(), 0.0);
        const std::size_t i0 = at0 == ps.end() ? 0 : std::size_t(at0 - ps.begin());
        if (sampled[i0].values.x.empty()) sampled[i0] = c::sampleHead(o, gamma + R * ps[i0], samples, guess);
        const auto wOf = [&](const std::vector<double>& t) {
            try {
                c::HeadPolynomial P1; P1.L = L; P1.coefficient = {c::fitHead(sampled[i0], t, L).head};
                return c::headCoordinates(n, P1, 0, 0).w;
            } catch (const std::exception&) { return std::numeric_limits<double>::infinity(); }
        };
        const double wStart = wOf(h);
        double w = 0;
        h = c::fitChartConjugacy(sampled[i0], h, n, L, &w);
        json::Value::Array scan;   // N(w) along the leading coefficient (the quadratic coordinate change) about the fit
        for (int k = -4; k <= 4; ++k) {
            auto t = h; t[0] += k * 1e-4;
            scan.push_back(numbers({k * 1e-4, wOf(t)}));
        }
        out["h_fit"] = json::Value::Object{{"start", numbers(levelH)}, {"w_start", wStart}, {"h", numbers(h)}, {"w", w}, {"scan_h0", scan}};
    } catch (const std::exception& e) {   // no adapted norm at this L and r1 (small test designs): keep the level's h
        out["h_fit"] = json::Value::Object{{"skipped", std::string(e.what())}};
    }
    out["h"] = numbers(h);
    std::vector<std::vector<double>> heads;
    json::Value::Array perP;
    for (std::size_t i = 0; i < ps.size(); ++i) {
        const double p = ps[i];
        if (sampled[i].values.x.empty()) sampled[i] = c::sampleHead(o, gamma + R * p, samples, guess);
        const auto f = c::fitHead(sampled[i], h, L);
        heads.push_back(f.head);
        perP.push_back(json::Value::Object{{"p", p}, {"s", f.critical.s}, {"c", f.critical.c}, {"v", f.critical.v},
                                           {"fit_residual", f.residual}, {"samples", double(f.samples)}, {"head", numbers(f.head)}});
    }
    const int pd = int(q.at("p_degree").number(ps.size() > 2 ? 2 : int(ps.size()) - 1));
    const auto rows = c::fitInParameter(ps, heads, pd);
    json::Value::Array poly;
    for (const auto& r : rows) poly.push_back(numbers(r));
    if (q.at("diagnostics").at("samples").boolean(false)) {   // the chart samples (for head_samples) and what the fit sees
        json::Value::Array dump;
        for (std::size_t i = 0; i < ps.size(); ++i) {
            const auto& v = sampled[i].values;
            const auto rs = c::headResiduals(sampled[i], h);
            const auto& cr = sampled[i].critical;
            dump.push_back(json::Value::Object{{"p", ps[i]}, {"critical", numbers({cr.s, cr.c, cr.v})}, {"x_re", parts(v.x, false)},
                {"x_im", parts(v.x, true)}, {"f2_re", parts(v.f2, false)}, {"f2_im", parts(v.f2, true)}, {"hx_re", parts(rs.x, false)},
                {"hx_im", parts(rs.x, true)}, {"r_re", parts(rs.r, false)}, {"r_im", parts(rs.r, true)}});
        }
        out["head_samples"] = dump;
    }
    if (q.at("diagnostics").at("norm").boolean(false)) {   // M and omega of the adapted norm (y = M head, N(w) = sum omega_j |y_j|)
        const auto n = c::adaptedNorm(L, q.at("propose").at("r1").number(jobDefault("certificate-design.r1")), 1, 2.2, q.at("propose").at("ru").number(0));
        json::Value::Array M;
        for (const auto& row : n.M) M.push_back(numbers(row));
        out["norm"] = json::Value::Object{{"L", double(L)}, {"r1", n.r1}, {"ru", n.ru}, {"M", M}, {"omega", numbers(n.omega)},
                                          {"c2sharp_w", n.c2sharpW}, {"kappa_phi", n.kappaPhi}, {"kappa_beta", n.kappaBeta}};
    }
    out["frame"] = frameJson(o.frame);
    out["periods"] = double(o.periods);
    out["heads"] = perP;
    out["polynomial"] = poly;
    out["samples"] = double(samples.size());
    if (!q.at("propose").isNull()) {
        auto n = c::adaptedNorm(L, q.at("propose").at("r1").number(jobDefault("certificate-design.r1")), 1, 2.2, q.at("propose").at("ru").number(0));
        n.graphSlope = q.at("propose").at("graph_slope").number(0);   // Lemma S (planar_box "slope_u")
        c::HeadPolynomial P; P.L = L; P.coefficient = rows;
        json::Value::Array coords;
        for (double p : ps) {
            const auto co = c::headCoordinates(n, P, p, p);
            coords.push_back(json::Value::Object{{"p", p}, {"u", co.u.mid()}, {"w", co.w}});
        }
        const auto pr = c::proposeInterval(n, P, q.at("propose").at("defect").number(), R);
        out["coordinates"] = coords;
        out["c2sharp"] = n.c2sharp; out["ru"] = n.ru;
        {   // N(w_P) over the sampled p and the defect it leaves for item 1's w part: (r1 - sup N(w_P)) / c2sharp_w
            double supW = 0;
            for (double p : ps) supW = std::max(supW, c::headCoordinates(n, P, p, p).w);
            const double cw = n.c2sharpW > 0 ? n.c2sharpW : n.c2sharp;
            out["N_w_P"] = supW; out["c2sharp_w"] = cw; out["defect_budget_w"] = (n.r1 - supW) / cw;
        }
        out["proposal"] = json::Value::Object{{"a", pr.a}, {"J", numbers({gamma - pr.a * R, gamma + pr.a * R})}, {"margin_item1", pr.margin1},
                                              {"margin_item2", pr.margin2}, {"L_prime", pr.lPrime}, {"L", pr.l}, {"feasible", pr.feasible},
                                              {"note", pr.note}};
    }
    out["note"] = "floating-point design values (RK4 with Richardson extrapolation); the certificate re-checks everything";
    return out;
}

json::Value evaluateFamilyItems(const json::Value& q) {
    const std::size_t L = std::size_t(q.at("L").number(jobDefault("certificate-design.L")));
    auto n = c::adaptedNorm(L, q.at("r1").number(jobDefault("certificate-design.r1")), 1, 2.2, q.at("ru").number(0));
    n.graphSlope = q.at("graph_slope").number(0);   // Lemma S (planar_box "slope_u"); 0: |h(s)| <= ||s|| ru / r1
    const auto P = polynomialOf(q.at("polynomial"), L);
    c::FamilyItemsInput in;
    in.a = q.at("a").number(jobDefault("certificate-design.a")); in.R = q.at("R").number(jobDefault("certificate-design.R"));
    in.delta1 = q.at("delta1").number(); in.deltaJ = q.at("deltaJ").number(in.delta1);
    in.eF = q.at("e_bound").number(); in.b0 = q.at("b0").number(jobDefault("certificate-design.b0")); in.pieces = int(q.at("pieces").number(jobDefault("certificate-design.pieces")));
    const auto r = c::familyItems(n, P, in);
    const double gamma = q.at("gamma").number(0);
    return json::Value::Object{
        {"schema", "dynsyslab.family-items/v1"}, {"holds", r.holds}, {"item1", r.item1}, {"item2", r.item2}, {"item3", r.item3},
        {"J", numbers({gamma - in.a * in.R, gamma + in.a * in.R})}, {"c2sharp", n.c2sharp}, {"r1", n.r1}, {"ru", n.ru}, {"c2sharp_u", n.c2sharpU}, {"c2sharp_w", n.c2sharpW}, {"eta_J", r.etaJ}, {"eta_J_u", r.etaJU}, {"eta_J_w", r.etaJW}, {"eta_1", r.eta1},
        {"sup_u_P", r.uPSup}, {"sup_Nw_P", r.wPSup}, {"du_P", numbers({r.duLow, r.duHigh})}, {"sup_Ndw_P", r.dwSup},
        {"u_P_minus", numbers({r.uMinus.lo, r.uMinus.hi})}, {"u_P_plus", numbers({r.uPlus.lo, r.uPlus.hi})},
        {"sup_u", r.supU}, {"sup_Nw", r.supW}, {"sup_s", r.sNorm}, {"margin", r.margin},
        {"item2_minus", r.item2Minus}, {"item2_plus", r.item2Plus}, {"cauchy", r.cauchy}, {"L_prime", r.lPrime}, {"L", r.l}};
}

json::Value evaluateHrConstantsQuery(const json::Value& q) {
    std::vector<std::string> parts{"c0", "trap", "eigenvector"};
    if (!q.at("parts").isNull()) { parts.clear(); for (const auto& p : q.at("parts").array()) parts.push_back(p.string()); }
    const auto want = [&](const char* s) { return std::find(parts.begin(), parts.end(), s) != parts.end(); };
    json::Value::Object out{{"schema", "dynsyslab.hr-constants/v1"}};
    const double r1 = q.at("r1").number(jobDefault("certificate-design.r1")), b0 = q.at("b0").number(jobDefault("certificate-design.b0_2"));
    if (want("c0")) {
        std::vector<c::ConeRow> rows;
        if (!q.at("rows").isNull()) {
            for (const auto& r : q.at("rows").array())
                rows.push_back({r.at("r").number(), r.at("mu").number(), r.at("beta").number(), r.at("gamma").number(), r.at("theta").number(),
                                r.at("Omega").number(), r.at("A").number(), r.at("B").number(), r.at("C").number(), r.at("D").number(),
                                // mu - gamma rounded down (the given mu is a lower and gamma an upper bound)
                                std::nextafter(r.at("mu").number() - r.at("gamma").number(), -INFINITY)});
        } else {
            rows = c::certifyConeRows(std::size_t(q.at("cone").at("L").number(jobDefault("certificate-design.L"))),
                                      doubles(q.at("cone").at("radii"), {0, 1e-4, 5e-4, 1e-3, 1.5e-3, 2e-3, 2.5e-3, 3e-3, 3.5e-3, 3.8e-3}));
        }
        json::Value::Array cone;
        for (const auto& r : rows)
            cone.push_back(json::Value::Object{{"r", r.r}, {"mu", r.mu}, {"beta", r.beta}, {"gamma", r.gamma}, {"theta", r.theta},
                                               {"Omega", r.Omega}, {"A", r.A}, {"B", r.B}, {"C", r.C}, {"D", r.D},
                                               {"M_minus_G", r.graphGap}, {"graph_contraction", r.graphGap > 1}});
        // "q4prime": true puts C0 on the box of Theorem Q4' (Chapter Q, section Q.11) with its constants; overrides K, CN,
        // CN_w, e1 are accepted for other boxes of that theorem.
        c::HrBox box = q.at("q4prime").boolean(false) ? c::hrBoxQ4Prime(r1, b0) : c::HrBox{};
        box.r1 = r1; box.b0 = b0;
        if (box.q4prime) {
            box.K = q.at("K").number(box.K); box.CN = q.at("CN").number(box.CN); box.CNw = q.at("CN_w").number(box.CNw);
            box.eMax = q.at("e1").number(box.eMax);
        }
        const auto t = c::hrC0(rows, box, doubles(q.at("margins"), {1e-4, 2e-4, 5e-4, 1e-3, 1.5e-3, 1.7e-3}));
        json::Value::Array table;
        for (const auto& r : t.rows)
            table.push_back(json::Value::Object{{"m", r.m}, {"sum_s", r.sumS}, {"sum_d", r.sumD}, {"stable_L2_sum", r.stableL2},
                                                {"ln_C0", r.lnC0}, {"C0", r.C0}, {"y_max", r.yMax}, {"sum_zeta", r.sumZeta}});
        out["cone_rows"] = cone;
        out["c0"] = json::Value::Object{{"L2", t.L2}, {"C_plus_D", t.LCD}, {"growth", t.growth}, {"N_x_star", t.eigenvectorShift},
                                        {"q0", t.q0}, {"beta0", t.beta0}, {"sum_sigma", t.sumSigma}, {"sum_x1", t.sumX1}, {"table", table}};
    }
    if (want("trap")) {
        json::Value::Array boxes;
        std::vector<std::pair<double, double>> list{{r1, b0}};
        if (!q.at("boxes").isNull()) { list.clear(); for (const auto& b : q.at("boxes").array()) list.push_back({b.array().at(0).number(), b.array().at(1).number()}); }
        for (const auto& [r, b] : list) {
            const auto t = c::hrTrap(r, b, int(q.at("pieces").number(jobDefault("certificate-design.pieces_2"))));
            boxes.push_back(json::Value::Object{{"r1", t.r1}, {"b0", t.b0}, {"I", numbers({t.a, t.b})}, {"trapping", t.trapping},
                                                {"margin_top", t.marginTop}, {"margin_bottom", t.marginBottom}, {"sup_D_f_minus_g", t.etaD},
                                                {"eta", t.eta}, {"inf_g", t.infG}, {"sup_g", t.supG}, {"sup_dg", t.supDg}, {"d_K", t.dK},
                                                {"M_K", t.MK}, {"ln_M_K", t.lnMK}});
        }
        out["trap"] = boxes;
    }
    if (want("eigenvector")) {
        const auto e = c::hrUnstableEigenvector();
        out["eigenvector"] = json::Value::Object{{"eigenvalue", e.eigenvalue}, {"plain_norm", e.plainNorm}, {"label", "[N] power iteration"}};
    }
    return out;
}

}  // namespace dynsyslab::workflow
