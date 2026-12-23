// Analytic query operation "complex_period_map": a validated enclosure of P^N of a driven oscillator on a complex polydisc
// (core/ComplexPeriodMap.hpp; docs/architecture/COMPLEX_PERIOD_MAP.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"complex_period_map",
//  "map":{"a":2.25,"kappa":2.25,"omega":1,"phase":0,"beta":0.75,"linear":0,"cubic":0,"bias":0},
//  "amplitude":{"center":1.0828402706,"radius":1e-9},
//  "chart":{"center":[-0.1045,2.8489],"matrix":[[0.01,0],[0,0.01]]},
//  "output_chart":{...},                     // optional; the result is reported in its coordinates (default: "chart")
//  "initial":{"x":[[i,j,l,re,im],...],"v":[...],"error":[ex,ev]},   // optional: a curved polydisc, the initial state as
//                                            // polynomials in (z1, z2, p) with remainders; replaces "chart" as the start
//  "periods":16,"degree":16,"param_degree":1,"steps_per_period":64,"taylor_order":18,
//  "coefficients":false,"probes":[[z1_re,z1_im,z2_re,z2_im,p_re,p_im]]}
// Complex numbers are a number or [re, im]. The state is center + matrix (z1, z2) for |z1|, |z2| <= 1, the amplitude
// center + radius p for |p| <= 1. Returns dynsyslab.complex-period-map/v1: the sup-norm errors of P^N (state and output
// chart coordinates), their growth per period, the coefficient norms by degree, and optionally the coefficients and enclosures
// of the map at probe points.
//
// Operation "complex_renormalization" (the same keys, plus "levels":k and "scale_ratio":r, default 1/alpha = -0.39953):
// encloses F_0 = P^periods on "chart", then F_m = (F_{m-1})^2 on the chart with the same centre and matrix r^m times the
// first one, by composition only (core/ComplexRenormalization.hpp). "direct":true also integrates P^(periods 2^m) on each
// chart and reports the largest coefficient difference over the sum of the two errors (at most 1 when both are right).
// "fixed_point":[x, v] moves the centre towards that point by the same ratio (an off-centre window of a self-similar family).
// Returns dynsyslab.complex-renormalization/v1 with, per level, the errors in window units (the chart's own coordinates).
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/ComplexPeriodMap.hpp>
#include <dynsyslab/core/ComplexRenormalization.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>

#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;

namespace {
bool isArray(const json::Value& v) { return std::holds_alternative<json::Value::Array>(v.storage()); }
Complex complexValue(const json::Value& v) {
    if (isArray(v)) return {v.array().at(0).number(), v.array().at(1).number()};
    return {v.number(), 0};
}
c::PolydiscChart chart(const json::Value& v) {
    if (v.isNull()) throw std::invalid_argument("complex_period_map: \"chart\" is required");
    c::PolydiscChart ch;
    for (int i = 0; i < 2; ++i) ch.center[i] = complexValue(v.at("center").array().at(i));
    const auto& m = v.at("matrix").array();
    for (int r = 0; r < 2; ++r)
        for (int k = 0; k < 2; ++k) ch.matrix[r * 2 + k] = complexValue(m.at(r).array().at(k));
    return ch;
}
std::size_t count(const json::Value& request, const char* key, double fallback) {
    const double n = request.at(key).number(fallback);
    if (!(n >= 0 && n <= 1e6)) throw std::invalid_argument(std::string("complex_period_map: ") + key + " is out of range");
    return std::size_t(n);
}
json::Value box(const numerics::CInterval& z) { return json::Value::Array{z.re.lo, z.re.hi, z.im.lo, z.im.hi}; }
json::Value degreeNorms(const c::CTM& m) {
    json::Value::Array out;
    for (int t = 0; t <= m.degree(); ++t) {
        double s = 0;
        for (int l = 0; l <= m.paramDegree(); ++l) s += m.gradedNorm(t, l);
        out.push_back(s);
    }
    return out;
}
struct Request {
    c::DrivenSineOscillator osc;
    c::ComplexParameterDisc amplitude;
    c::ComplexPeriodMapOptions options;
};
Request parse(const json::Value& request) {
    Request q;
    const auto& map = request.at("map");
    q.osc.beta = numerics::Interval(map.at("beta").number(0));
    q.osc.a = map.at("a").number(0);
    q.osc.linear = map.at("linear").number(0);
    q.osc.cubic = map.at("cubic").number(0);
    q.osc.bias = map.at("bias").number(0);
    q.osc.kappa = map.at("kappa").number(1);
    q.osc.omega = map.at("omega").number(1);
    q.osc.phase = map.at("phase").number(0);
    q.amplitude.center = complexValue(request.at("amplitude").at("center"));
    q.amplitude.radius = request.at("amplitude").at("radius").number(0);
    q.options.degree = int(count(request, "degree", 16));
    q.options.paramDegree = int(count(request, "param_degree", 1));
    q.options.stepsPerPeriod = count(request, "steps_per_period", 64);
    q.options.order = count(request, "taylor_order", 18);
    q.options.periods = count(request, "periods", 1);
    return q;
}
// Largest |a_k - b_k| / (error_a + error_b) over the coefficients of two enclosures of one function.
double agreement(const c::CTM& a, const c::CTM& b) {
    double worst = 0;
    for (std::size_t k = 0; k < a.size(); ++k)
        worst = std::max(worst, std::abs(a.coefficients()[k] - b.coefficients()[k]) / (a.error + b.error));
    return worst;
}
// A model from [[i, j, l, re, im], ...] and a remainder.
c::CTM model(const json::Value& terms, double error, int degree, int paramDegree) {
    c::CTM m(degree, paramDegree);
    for (const auto& t : terms.array()) {
        const auto& a = t.array();
        const int i = int(a.at(0).number()), j = int(a.at(1).number()), l = int(a.at(2).number());
        if (i < 0 || j < 0 || l < 0 || i + j > degree || l > paramDegree)
            throw std::invalid_argument("complex_period_map: an initial term is outside the model's degrees");
        m.coefficient(i, j, l) += Complex(a.at(3).number(), a.at(4).number());
    }
    if (!(error >= 0)) throw std::invalid_argument("complex_period_map: initial errors must be nonnegative");
    m.error = error;
    return m;
}
json::Value coefficients(const c::CTM& m) {
    json::Value::Array out;
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= m.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                const Complex z = m.coefficient(t - j, j, l);
                if (z != Complex(0)) out.push_back(json::Value::Array{double(t - j), double(j), double(l), z.real(), z.imag()});
            }
    return out;
}
}  // namespace

json::Value evaluateComplexPeriodMapQuery(const json::Value& request) {
    const Request q = parse(request);
    const auto& osc = q.osc;
    const auto& amplitude = q.amplitude;
    const auto& options = q.options;
    const auto& initial = request.at("initial");
    const c::PolydiscChart in = chart(initial.isNull() || !request.at("chart").isNull() ? request.at("chart") : request.at("output_chart"));
    const c::PolydiscChart out = request.at("output_chart").isNull() ? in : chart(request.at("output_chart"));
    std::array<c::CTM, 2> start;
    if (initial.isNull()) start = c::chartModels(in, options.degree, options.paramDegree);
    else
        for (int k = 0; k < 2; ++k)
            start[k] = model(initial.at(k == 0 ? "x" : "v"), initial.at("error").isNull() ? 0.0 : initial.at("error").array().at(k).number(),
                             options.degree, options.paramDegree);
    const auto r = c::encloseComplexPeriodMap(osc, amplitude, start[0], start[1], options);
    const auto local = c::toChart(out, r.x, r.v);

    json::Value::Array errorGrowth, seconds, probes;
    for (const double e : r.errorAfterPeriod) errorGrowth.push_back(e);
    for (const double s : r.secondsAfterPeriod) seconds.push_back(s);
    if (!request.at("probes").isNull())
        for (const auto& p : request.at("probes").array()) {
            const auto& a = p.array();
            const Complex z1(a.at(0).number(), a.at(1).number()), z2(a.at(2).number(), a.at(3).number()), q(a.at(4).number(), a.at(5).number());
            probes.push_back(json::Value::Object{{"at", p}, {"state", json::Value::Array{box(r.x.evaluate(z1, z2, q)), box(r.v.evaluate(z1, z2, q))}},
                                                 {"chart", json::Value::Array{box(local[0].evaluate(z1, z2, q)), box(local[1].evaluate(z1, z2, q))}}});
        }
    json::Value::Object result{
        {"schema", "dynsyslab.complex-period-map/v1"},
        {"periods", double(options.periods)}, {"degree", double(options.degree)}, {"param_degree", double(options.paramDegree)},
        {"error", json::Value::Array{r.x.error, r.v.error}},
        {"chart_error", json::Value::Array{local[0].error, local[1].error}},
        {"error_after_period", errorGrowth}, {"seconds_after_period", seconds},
        {"seconds", r.secondsAfterPeriod.empty() ? 0.0 : r.secondsAfterPeriod.back()},
        {"local_error", r.localError},
        {"range", json::Value::Array{box(r.x.range()), box(r.v.range())}},
        {"chart_range", json::Value::Array{box(local[0].range()), box(local[1].range())}},
        {"chart_degree_norms", json::Value::Array{degreeNorms(local[0]), degreeNorms(local[1])}},
        {"probes", probes},
        {"note", "validated: for every |z1|, |z2|, |p| <= 1 the map P^N at center + matrix z, amplitude center + radius p, differs "
                 "from the polynomial by at most \"error\" (state) and \"chart_error\" (output chart coordinates); probe boxes "
                 "enclose the true values (complex Taylor models with Lohner error transport, double precision)"}};
    if (request.at("coefficients").boolean(false))
        result["coefficients"] = json::Value::Array{coefficients(local[0]), coefficients(local[1])};
    return result;
}

json::Value evaluateComplexRenormalizationQuery(const json::Value& request) {
    const Request q = parse(request);
    const std::size_t levels = count(request, "levels", 3);
    const double ratio = request.at("scale_ratio").number(jobDefault("complex-period-map.scale_ratio"));
    const bool direct = request.at("direct").boolean(false);
    const auto clock = std::chrono::steady_clock::now();
    auto seconds = [&] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - clock).count(); };
    c::PolydiscChart ch = chart(request.at("chart"));
    const auto start = c::chartModels(ch, q.options.degree, q.options.paramDegree);
    const auto first = c::encloseComplexPeriodMap(q.osc, q.amplitude, start[0], start[1], q.options);
    c::ChartedMap F{ch, first.x, first.v};
    json::Value::Array rows;
    for (std::size_t m = 0; m <= levels; ++m) {
        if (m > 0) {
            for (auto& e : ch.matrix) e *= ratio;
            if (!request.at("fixed_point").isNull())   // the centre moves towards the fixed point at the same ratio
                for (int i = 0; i < 2; ++i) {
                    const Complex fp = complexValue(request.at("fixed_point").array().at(i));
                    ch.center[i] = fp + ratio * (ch.center[i] - fp);
                }
            try { F = c::squareOnChart(F, ch); }
            catch (const std::domain_error& e) {
                rows.push_back(json::Value::Object{{"level", double(m)}, {"failed", std::string(e.what())}});
                break;
            }
        }
        const double t = seconds();
        const auto local = c::toChart(ch, F.x, F.v);
        json::Value::Object row{{"level", double(m)}, {"periods", double(q.options.periods << m)},
                                {"error", json::Value::Array{F.x.error, F.v.error}},
                                {"window_error", json::Value::Array{local[0].error, local[1].error}},
                                {"window_degree_norms", json::Value::Array{degreeNorms(local[0]), degreeNorms(local[1])}},
                                {"seconds", t}};
        if (direct) {
            c::ComplexPeriodMapOptions o = q.options;
            o.periods = q.options.periods << m;
            const auto s0 = c::chartModels(ch, o.degree, o.paramDegree);
            try {
                const auto d = c::encloseComplexPeriodMap(q.osc, q.amplitude, s0[0], s0[1], o);
                row["direct_error"] = json::Value::Array{d.x.error, d.v.error};
                row["agreement"] = std::max(agreement(F.x, d.x), agreement(F.v, d.v));
            } catch (const std::exception& e) { row["direct_failed"] = std::string(e.what()); }
            row["direct_seconds"] = seconds() - t;
        }
        if (request.at("coefficients").boolean(false)) row["window_coefficients"] = json::Value::Array{coefficients(local[0]), coefficients(local[1])};
        rows.push_back(row);
    }
    return json::Value::Object{{"schema", "dynsyslab.complex-renormalization/v1"}, {"levels", rows},
                               {"note", "validated: level m encloses P^(periods 2^m) on the level-m chart, by composition of the "
                                        "level-(m-1) enclosure with itself; window_error is in the chart's own coordinates"}};
}

}  // namespace dynsyslab::workflow
