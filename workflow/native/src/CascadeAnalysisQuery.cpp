// Analytic query operations "crossover_curve" and "cascade_corrections" (core/CascadeAnalysis.hpp;
// docs/architecture/CASCADE_ANALYSIS.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"crossover_curve",
//  "henon_c":[c, ...] | "henon_grid":{"c_min":1.2e-4,"c_max":0.5,"per_octave":4}, "levels":13,
//  "min_level":4, "max_level":10, "bin_width":0.125, "curve":{"log2_s":[...],"D":[...]},
//  "runs":[<flip_cascade or map_cascade result> | {"label":..., "crossover":[{"m","s","delta"}]} |
//          {"label":..., "m":[...], "s":[...], "delta":[...]}], "henon_reference_levels":9,
//  "law_min_level":1, "even_fit":{"s_max":0.35}, "flip_curve":{"sigma":[...], "Xi":[...], "s":[...]}}
//   -> dynsyslab.crossover-curve/v1: the Henon cascades at b = -e^(-c) (Henon 1976) and their (m, s, delta); D(s) binned in
//      log2 s from levels min_level..max_level (or the given "curve"); the spread of different cascades at equal s; the
//      midpoint s_1/2 where D = (8.7211 + 4.6692)/2 and the area e^(-s_1/2) kept there; the minimum of D (the dip below
//      Feigenbaum's value, van der Weele et al. 1986); per run and level m: e_m = delta_m - D(s_m), A_m = e_m prod D(s_k),
//      and up to henon_reference_levels the Henon ratio at the same (s_m, m) and the residual (Zisook 1981; Quispel 1985);
//      per run the fitted constants of the A law e_m = A / prod D and the K law e_m = K D (1 + D) / prod D with their rms
//      (rows m >= law_min_level); the even fit delta_c - D = kappa s^2 - kappa4 s^4 on the Henon points with s <= s_max,
//      beside a fit in s and s^2 (D is even in s); and, from a sampled flip curve Xi, D(s) = delta_c w(s/2)/w(s) with
//      w(s) = Xi(s) - Xi(2 s)/delta_c (core/CascadeAnalysis.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"cascade_corrections",
//  "parameters":["3.0", [hi, lo], 3.449, ...] | "report":<map_cascade or flip_cascade result>, "s":[...],
//  "D":4.6692016091 | "curve":{"log2_s":[...],"D":[...]},
//  "decomposition":{"terms":[8,9,10], "top":15, "exponents":[...] | "l2":-0.123652712, "l3":-0.057307021, "limit":"3.56..."},
//  "log_periodic":{"x":[...], "y":[...], "period":1.5410, "harmonics":[0,1,2], "x_max":[1e-3, 1e-4]}}
//   -> dynsyslab.cascade-corrections/v1: delta_m, D(s_m), e_m, A_m and K_m, with the A and K laws fitted over
//      m >= law_min_level ("correction_laws"); Aitken limits of successive triples and the limit
//      a_K + (a_K - a_{K-1}) / (delta - 1); the decomposition a_k = a_inf + sum c_j mu_j^k at each number of terms (Feigenbaum
//      1979, J. Stat. Phys. 21:669), with C = c_1, A = c_2 / c_1, B = c_3 / c_1 and the spread of a_inf between term counts;
//      log-periodic fits of ln y = c0 + chi ln x + harmonics in ln x of period P.
// Numerical evidence, not certificates.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/CascadeAnalysis.hpp>
#include <dynsyslab/core/MapCascade.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using DD = dynsyslab::numerics::DoubleDouble;

namespace {

json::Value pairOf(DD v) { return json::Value::Array{v.hi, v.lo}; }
json::Value numbers(const std::vector<double>& v) { json::Value::Array a; for (const double x : v) a.emplace_back(x); return a; }
std::vector<double> doubles(const json::Value& v) { std::vector<double> out; for (const auto& x : v.array()) out.push_back(x.number()); return out; }
bool isString(const json::Value& v) { return std::holds_alternative<std::string>(v.storage()); }
bool isArray(const json::Value& v) { return std::holds_alternative<json::Value::Array>(v.storage()); }

DD ddOf(const json::Value& v) {
    if (isString(v)) return c::parseDoubleDouble(v.string());
    if (isArray(v) && v.array().size() == 2) return DD(v.array()[0].number(), v.array()[1].number());
    return DD(v.number());
}

// One run's ratios: a "crossover" table (flip_cascade, map_cascade), or parallel m, s, delta columns.
c::CascadeRatios runOf(const json::Value& r, std::size_t index) {
    c::CascadeRatios run;
    run.label = r.at("label").string(r.at("system").string("run " + std::to_string(index + 1)));
    if (!r.at("crossover").isNull()) {
        for (const auto& p : r.at("crossover").array())
            run.points.push_back({p.at("m").number(), p.at("s").number(), p.at("delta").number()});
        return run;
    }
    const auto m = doubles(r.at("m")), s = doubles(r.at("s")), d = doubles(r.at("delta"));
    if (s.size() != d.size() || (!m.empty() && m.size() != d.size()))
        throw std::invalid_argument("crossover_curve: a run's m, s and delta must have equal lengths");
    for (std::size_t k = 0; k < d.size(); ++k) run.points.push_back({m.empty() ? double(k + 1) : m[k], s[k], d[k]});
    return run;
}

json::Value pointsJson(const c::CascadeRatios& r) {
    json::Value::Array a;
    for (const auto& p : r.points) a.push_back(json::Value::Object{{"m", p.m}, {"s", p.s}, {"delta", p.delta}});
    return a;
}

json::Value curveJson(const c::CrossoverCurve& curve) {
    json::Value::Array counts;
    for (const auto n : curve.counts) counts.emplace_back(double(n));
    return json::Value::Object{{"log2_s", numbers(curve.log2s)}, {"D", numbers(curve.D)}, {"counts", counts}};
}

json::Value rowsJson(const std::vector<c::CorrectionRow>& rows) {
    json::Value::Array a;
    for (const auto& q : rows) {
        json::Value::Object o{{"m", q.m}, {"s", q.s}, {"delta", q.delta}, {"D", q.D}, {"e", q.e}, {"A", q.A},
                              {"K", q.A / (q.D * (1 + q.D))}};
        if (std::isfinite(q.henon)) { o["henon_same_s_m"] = q.henon; o["residual"] = q.residual; }
        a.push_back(o);
    }
    return a;
}

json::Value lawsJson(const c::CorrectionLawFit& f) {
    json::Value::Object o{{"rows", double(f.rows)}};
    if (std::isfinite(f.A)) { o["A"] = f.A; o["rms_A"] = f.rmsA; o["K"] = f.K; o["rms_K"] = f.rmsK; }
    return o;
}

double maxResidual(const std::vector<c::CorrectionRow>& rows, double from, double to) {
    double worst = 0;
    for (const auto& q : rows) if (q.m >= from && q.m <= to && std::isfinite(q.residual)) worst = std::max(worst, std::abs(q.residual));
    return worst;
}

}  // namespace

json::Value evaluateCrossoverCurveQuery(const json::Value& request) {
    std::vector<double> cs = doubles(request.at("henon_c"));
    if (const auto& g = request.at("henon_grid"); !g.isNull()) {
        const double lo = g.at("c_min").number(), hi = g.at("c_max").number(), per = g.at("per_octave").number(jobDefault("cascade-analysis.per_octave"));
        if (!(lo > 0 && hi >= lo && per > 0)) throw std::invalid_argument("crossover_curve: henon_grid needs 0 < c_min <= c_max, per_octave > 0");
        for (double k = std::ceil(std::log2(lo) * per); k <= std::log2(hi) * per + 1e-9; ++k) cs.push_back(std::exp2(k / per));
    }
    if (cs.size() > 200) throw std::invalid_argument("crossover_curve: at most 200 Henon cascades");
    const std::size_t levels = std::size_t(request.at("levels").number(jobDefault("cascade-analysis.levels")));
    if (levels < 3 || levels > 20) throw std::invalid_argument("crossover_curve: levels must lie in 3..20");
    std::vector<c::CascadeRatios> henon;
    json::Value::Array henonOut;
    for (const double cv : cs) {
        henon.push_back(c::henonCrossoverCascade(cv, levels));
        henonOut.push_back(json::Value::Object{{"c", cv}, {"b", -std::exp(-cv)}, {"points", pointsJson(henon.back())}});
    }
    c::CrossoverCurve curve;
    if (const auto& given = request.at("curve"); !given.isNull()) {
        curve = c::crossoverCurveFromTable(doubles(given.at("log2_s")), doubles(given.at("D")));
    } else {
        if (henon.empty()) throw std::invalid_argument("crossover_curve: give henon_c, henon_grid or a curve");
        curve = c::crossoverCurve(henon, request.at("min_level").number(jobDefault("cascade-analysis.min_level")), request.at("max_level").number(jobDefault("cascade-analysis.max_level")),
                                  request.at("bin_width").number(jobDefault("cascade-analysis.bin_width")));
    }
    const std::size_t reference = std::size_t(request.at("henon_reference_levels").number(0));
    if (reference > 12) throw std::invalid_argument("crossover_curve: henon_reference_levels must be <= 12");
    json::Value::Array runs;
    const auto& given = request.at("runs").array();
    for (std::size_t i = 0; i < given.size(); ++i) {
        const auto run = runOf(given[i], i);
        const auto rows = c::crossoverCorrections(run, curve, reference);
        json::Value::Object o{{"label", run.label}, {"rows", rowsJson(rows)},
                              {"correction_laws", lawsJson(c::fitCorrectionLaws(rows, request.at("law_min_level").number(1)))}};
        if (reference > 0) { o["max_residual_levels_3_9"] = maxResidual(rows, 3, 9); o["max_residual_levels_4_9"] = maxResidual(rows, 4, 9); }
        runs.push_back(o);
    }
    json::Value::Object out{{"schema", "dynsyslab.crossover-curve/v1"},
                            {"curve", curveJson(curve)},
                            {"spread_same_s", curve.spread},
                            {"henon", henonOut},
                            {"runs", runs},
                            {"limits", json::Value::Object{{"area_preserving", c::kAreaPreservingDelta}, {"dissipative", c::kDissipativeDelta}}},
                            {"note", "numerical evidence, not a certificate"}};
    if (!henon.empty()) {
        try {
            const auto f = c::evenCrossoverFit(henon, request.at("min_level").number(jobDefault("cascade-analysis.min_level")), request.at("max_level").number(jobDefault("cascade-analysis.max_level")),
                                               request.at("even_fit").at("s_max").number(jobDefault("cascade-analysis.s_max")));
            out["even_fit"] = json::Value::Object{{"kappa", f.kappa}, {"kappa4", f.kappa4}, {"rms", f.rms}, {"points", double(f.points)},
                                                  {"linear_coefficient", f.linear}, {"quadratic_coefficient", f.quadratic},
                                                  {"rms_with_linear", f.rmsLinear}};
        } catch (const std::exception& e) { out["even_fit"] = json::Value::Object{{"error", std::string(e.what())}}; }
    }
    if (const auto& fc = request.at("flip_curve"); !fc.isNull()) {
        std::vector<double> at = doubles(fc.at("s"));
        if (at.empty()) for (const double x : curve.log2s) at.push_back(std::exp2(x));
        const auto D = c::crossoverFromFlipCurve(doubles(fc.at("sigma")), doubles(fc.at("Xi")), at);
        json::Value::Array rows;
        for (std::size_t i = 0; i < at.size(); ++i) {
            json::Value::Object r{{"s", at[i]}};
            if (std::isfinite(D[i])) { r["D"] = D[i]; r["D_curve"] = curve.evaluate(at[i]); }
            rows.push_back(r);
        }
        out["flip_curve_D"] = rows;
    }
    if (std::isfinite(curve.log2sMid)) {
        const double s = std::exp2(curve.log2sMid);
        out["midpoint"] = json::Value::Object{{"log2_s", curve.log2sMid}, {"s", s}, {"area_kept", std::exp(-s)}};
    }
    if (std::isfinite(curve.minimum))
        out["minimum"] = json::Value::Object{{"D", curve.minimum}, {"log2_s", curve.log2sAtMinimum}, {"s", std::exp2(curve.log2sAtMinimum)}};
    return out;
}

json::Value evaluateCascadeCorrectionsQuery(const json::Value& request) {
    std::vector<DD> a;
    std::vector<double> s = doubles(request.at("s")), periods;
    if (const auto& report = request.at("report"); !report.isNull()) {
        const bool fillS = s.empty();
        for (const auto& f : report.at("flips").array()) {
            a.push_back(!f.at("parameter_dd").isNull() ? ddOf(f.at("parameter_dd")) : DD(f.at("parameter_value").number(f.at("parameter").number())));
            if (fillS && !f.at("shrink_s").isNull()) s.push_back(f.at("shrink_s").number());
            periods.push_back(f.at("period").number(0));
        }
    } else {
        for (const auto& v : request.at("parameters").array()) a.push_back(ddOf(v));
    }
    if (a.size() < 3) throw std::invalid_argument("cascade_corrections: needs at least three flip parameters");
    if (!s.empty() && s.size() != a.size()) throw std::invalid_argument("cascade_corrections: s needs one value per flip");
    c::CrossoverCurve curve;
    const bool table = !request.at("curve").isNull();
    if (table) curve = c::crossoverCurveFromTable(doubles(request.at("curve").at("log2_s")), doubles(request.at("curve").at("D")));
    const double constant = request.at("D").number(c::kDissipativeDelta);
    // Ratios with their D: the curve at s_m when both are given, else the constant.
    json::Value::Array deltas;
    std::vector<c::CorrectionRow> lawRows;
    double product = 1;
    for (std::size_t k = 1; k + 1 < a.size(); ++k) {
        const DD d = (a[k] - a[k - 1]) / (a[k + 1] - a[k]);
        const double m = periods.size() == a.size() && periods[0] > 0 ? std::log2(periods[k] / periods[0]) : double(k);
        const double D = table && !s.empty() ? curve.evaluate(s[k]) : constant;
        product *= D;
        const double e = d.toDouble() - D;
        json::Value::Object row{{"m", m}, {"delta", d.toDouble()}, {"D", D}, {"e", e}, {"A", e * product},
                                {"K", e * product / (D * (1 + D))}};
        c::CorrectionRow law;
        law.m = m; law.D = D; law.e = e;
        lawRows.push_back(law);
        if (!s.empty()) row["s"] = s[k];
        deltas.push_back(row);
    }
    json::Value::Array aitken;
    for (const auto& v : c::aitkenLimits(a)) aitken.push_back(json::Value::Object{{"value", v.toDouble()}, {"value_dd", pairOf(v)}});
    const DD last = a.back() + (a.back() - a[a.size() - 2]) / (DD(constant) - DD(1));
    json::Value::Object out{{"schema", "dynsyslab.cascade-corrections/v1"},
                            {"levels", double(a.size())},
                            {"ratios", deltas},
                            {"aitken", aitken},
                            {"correction_laws", lawsJson(c::fitCorrectionLaws(lawRows, request.at("law_min_level").number(1)))},
                            {"limit_by_ratio", json::Value::Object{{"value", last.toDouble()}, {"value_dd", pairOf(last)}}},
                            {"note", "numerical evidence, not a certificate"}};
    if (const auto& dec = request.at("decomposition"); !dec.isNull()) {
        std::vector<DD> exponents;
        for (const auto& v : dec.at("exponents").array()) exponents.push_back(ddOf(v));
        if (exponents.empty()) exponents = c::defaultScalingExponents(dec.at("l2").number(jobDefault("cascade-analysis.l2")), dec.at("l3").number(jobDefault("cascade-analysis.l3")));
        std::vector<double> terms = doubles(dec.at("terms"));
        if (terms.empty()) terms = {8, 9, 10};
        const std::size_t top = std::min<std::size_t>(a.size(), std::size_t(dec.at("top").number(jobDefault("cascade-analysis.top"))));
        const bool fixed = !dec.at("limit").isNull();
        const DD limit = fixed ? ddOf(dec.at("limit")) : DD(0);
        json::Value::Array fits;
        std::vector<DD> limits;
        for (const double t : terms) {
            const auto r = c::scalingDecomposition(a, exponents, std::size_t(t), top, fixed ? &limit : nullptr);
            json::Value::Array coefficients, used;
            for (const auto& v : r.coefficients) coefficients.emplace_back(v.toDouble());
            for (const auto k : r.levels) used.emplace_back(double(k));
            json::Value::Object o{{"terms", t}, {"levels", used}, {"limit", r.limit.toDouble()}, {"limit_dd", pairOf(r.limit)},
                                  {"coefficients", coefficients}};
            if (r.coefficients.size() >= 3 && r.coefficients[0].hi != 0) {
                o["C"] = r.coefficients[0].toDouble();
                o["A"] = (r.coefficients[1] / r.coefficients[0]).toDouble();
                o["B"] = (r.coefficients[2] / r.coefficients[0]).toDouble();
            }
            fits.push_back(o);
            limits.push_back(r.limit);
        }
        double spread = 0;
        for (std::size_t i = 1; i < limits.size(); ++i) spread = std::max(spread, std::abs((limits[i] - limits[i - 1]).toDouble()));
        out["decomposition"] = json::Value::Object{{"fits", fits}, {"limit_spread", spread}, {"top", double(top)}};
    }
    if (const auto& lp = request.at("log_periodic"); !lp.isNull()) {
        const auto x = doubles(lp.at("x")), y = doubles(lp.at("y"));
        std::vector<double> harmonics = doubles(lp.at("harmonics")), xmax = doubles(lp.at("x_max"));
        if (harmonics.empty()) harmonics = {0, 1, 2};
        if (xmax.empty()) xmax = {std::numeric_limits<double>::infinity()};
        json::Value::Array fits;
        for (const double xm : xmax)
            for (const double h : harmonics) {
                json::Value::Object o{{"harmonics", h}};
                if (std::isfinite(xm)) o["x_max"] = xm;
                try {
                    const auto f = c::logPeriodicFit(x, y, lp.at("period").number(0), std::size_t(h), xm);
                    o["exponent"] = f.exponent; o["standard_error"] = f.standardError; o["rms"] = f.rms;
                    o["intercept"] = f.intercept; o["coefficients"] = numbers(f.harmonics); o["points"] = double(f.points);
                } catch (const std::exception& e) { o["error"] = std::string(e.what()); }
                fits.push_back(o);
            }
        out["log_periodic"] = fits;
    }
    return out;
}

}  // namespace dynsyslab::workflow
