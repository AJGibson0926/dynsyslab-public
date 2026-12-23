// Analytic query operation "forward_chart": validated pieces of the forward chart of a level map, for the certificate that a
// driven oscillator's level map lies in the box of Chapter Q (core/ForwardChart.hpp; docs/architecture/FORWARD_CHART_CERTIFICATE.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"forward_chart","mode":"line"|"slab"|"normalization",
//  "map":{...},"amplitude":{"center":A,"radius":R},             // as complex_period_map (A + R p, |p| <= 1)
//  "param_degree":1,                                              // degree in p of the models (0: p into the remainder)
//  "frame":{"critical":[x,v],"origin":[x,v],"u":[..],"e":[..],"lambda":L,"pi_c":P},
//  "periods":32,"degree":12,"steps_per_period":64,"taylor_order":18,
//  line:  "center":[re,im],"radius":r,"y0":Y0,"y_radius":ry,      // the disc |s - center| <= r of the slices Y0 + ry p
//         "batch":[{...},...]                                     // optional: several pieces, each entry overriding these keys
//         "drop_slices":true                                      // slice dependence into the remainder (p becomes free)
//         "slice_band":[p0,rp]                                    // keep only the slices p0 + rp p of the models
//         "models":{...}                                          // optional: models saved by an earlier run (no integration)
//         "save_models":true, "critical":true, "critical_refine":{"gamma_radius":rho,"degree":8},
//         "normalization":{"c":[lo,hi],"v":[lo,hi],"p":[...],"slice":[y0,ry]},   // slice: c = y0 + ry p exactly
//         "cell":{"subdivisions":m,"rho_out":2.2,"half_side":h},  // classification and defect sup on the square |Re|,|Im| <= h
//         "edges":[{"a":[re,im],"b":[re,im],"k":n}],              // segments in s; images must avoid closure(D_out)
//         "points":[[re,im],...]                                  // enclosures of X and F2 at points s (slice Y0)
//  slab:  "chart":{"yc":[..],"xc":[..],"ry":..,"rx":..,"S":[[..],..]},"normalization":{...},
//         "cell":{"rho":1.5,"rho_x":-1,"h1":..,"h2":..,"m":2},"edges":[{"a":..,"b":..,"k":n}]  (edges in xi; P^N only: bounds of
//         the Jacobian factors on the cell and the image box F(cell) in the straight coordinates (yq, sq));
//         "points":[[Y, xi],...] (each a [re,im] pair) gives enclosures of X, yq, sq, s there;
//         "family_normalization":{"c":model,"v":model,"h":[..]} replaces "normalization" by the critical point and value as
//         models in the amplitude parameter (core/FamilyCertificate.hpp): bounds and edges then hold for every amplitude;
//         "fold":{"rho":r,"k":n} counts the zeros of dX/dxi inside |z2| = r on the central slice (argument principle)
//  normalization: "normalization":{...},"polygon":[[re,im],...],"rho":1.5,"k":n   // H on the polygon's edges avoids D-bar
// }
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/FamilyCertificate.hpp>
#include <dynsyslab/core/ForwardChart.hpp>

#include <chrono>
#include <cmath>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using Complex = std::complex<double>;
using numerics::Interval;

namespace {
bool isArray(const json::Value& v) { return std::holds_alternative<json::Value::Array>(v.storage()); }
Complex cx(const json::Value& v) { return isArray(v) ? Complex(v.array().at(0).number(), v.array().at(1).number()) : Complex(v.number(), 0); }
std::array<double, 2> pair(const json::Value& v) { return {v.array().at(0).number(), v.array().at(1).number()}; }
json::Value box(const numerics::CInterval& z) { return json::Value::Array{z.re.lo, z.re.hi, z.im.lo, z.im.hi}; }
json::Value terms(const c::CTM& m) {
    json::Value::Array out;
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= m.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                const Complex z = m.coefficient(t - j, j, l);
                if (z != Complex(0)) out.push_back(json::Value::Array{double(t - j), double(j), double(l), z.real(), z.imag()});
            }
    return json::Value::Object{{"terms", out}, {"error", m.error}, {"degree", double(m.degree())}, {"param_degree", double(m.paramDegree())}};
}
c::CTM model(const json::Value& v) {
    c::CTM m(int(v.at("degree").number()), int(v.at("param_degree").number()));
    for (const auto& t : v.at("terms").array()) {
        const auto& a = t.array();
        m.coefficient(int(a.at(0).number()), int(a.at(1).number()), int(a.at(2).number())) = Complex(a.at(3).number(), a.at(4).number());
    }
    m.error = v.at("error").number();
    return m;
}
c::ForwardChartFrame frameOf(const json::Value& f) {
    c::ForwardChartFrame fr;
    fr.critical = pair(f.at("critical")); fr.origin = pair(f.at("origin")); fr.u = pair(f.at("u")); fr.e = pair(f.at("e"));
    fr.lambda = f.at("lambda").number(); fr.piC = f.at("pi_c").number();
    return fr;
}
c::ChartNormalization normalizationOf(const json::Value& v) {
    c::ChartNormalization n;
    if (v.isNull()) return n;
    n.c = Interval(v.at("c").array().at(0).number(), v.at("c").array().at(1).number());
    n.v = Interval(v.at("v").array().at(0).number(), v.at("v").array().at(1).number());
    if (!v.at("p").isNull()) for (const auto& p : v.at("p").array()) n.p.push_back(p.number());
    if (!v.at("slice").isNull()) { n.sliceCenter = v.at("slice").array().at(0).number(); n.sliceRadius = v.at("slice").array().at(1).number(); }
    return n;
}
json::Value segment(const c::SegmentImage& s) {
    return json::Value::Object{{"outside_margin", s.outsideMargin}, {"arg_change", s.argChange}, {"arg_error", s.argError},
                               {"max_half_angle", s.maxHalfAngle}};
}
json::Value interval(const Interval& x) { return json::Value::Array{x.lo, x.hi}; }

json::Value linePiece(const json::Value& q, const c::DrivenSineOscillator& osc, const c::ComplexParameterDisc& amp, const c::ComplexPeriodMapOptions& o) {
    const Complex center = cx(q.at("center"));
    const double radius = q.at("radius").number();
    c::LinePiece piece;
    if (!q.at("models").isNull()) {
        piece.x = model(q.at("models").at("x"));
        if (!q.at("models").at("f2").isNull()) { piece.f2 = model(q.at("models").at("f2")); piece.hasF2 = true; }
    } else {
        piece = c::encloseLinePiece(osc, amp, frameOf(q.at("frame")), center, radius, q.at("y0").number(0), q.at("y_radius").number(0), o);
    }
    if (!q.at("slice_band").isNull()) {   // only the slices p0 + rp p of the pieces' models
        const double p0 = q.at("slice_band").array().at(0).number(), rp = q.at("slice_band").array().at(1).number();
        piece.x = c::restrictParameter(piece.x, p0, rp);
        if (piece.hasF2) piece.f2 = c::restrictParameter(piece.f2, p0, rp);
    }
    if (q.at("drop_slices").boolean(false)) {   // every slice at once; p is then free (see core::dropParameter)
        piece.x = c::dropParameter(piece.x);
        if (piece.hasF2) piece.f2 = c::dropParameter(piece.f2);
    }
    json::Value::Object r{{"schema", "dynsyslab.forward-chart-line/v1"}, {"x_error", piece.x.error}, {"has_f2", piece.hasF2},
                          {"seconds", piece.seconds}, {"x_range", box(piece.x.range())}};
    if (piece.hasF2) { r["f2_error"] = piece.f2.error; r["f2_range"] = box(piece.f2.range()); }
    else r["f2_failure"] = piece.failure;
    if (q.at("save_models").boolean(false)) {
        json::Value::Object m{{"x", terms(piece.x)}};
        if (piece.hasF2) m["f2"] = terms(piece.f2);
        r["models"] = m;
    }
    if (q.at("critical").boolean(false)) {
        const auto cp = c::criticalPoint(piece);
        r["critical"] = json::Value::Object{{"z", interval(cp.z)}, {"c", interval(cp.c)}, {"v", interval(cp.v)},
                                            {"second_derivative_low", cp.secondDerivativeLow}};
    }
    if (!q.at("critical_refine").isNull()) {
        if (!q.at("models").isNull()) throw std::invalid_argument("forward_chart: critical_refine needs the state models (no saved models)");
        c::ComplexPeriodMapOptions go = o;
        go.degree = int(q.at("critical_refine").at("degree").number(jobDefault("forward-chart.degree")));
        const auto rc = c::refineCriticalPoint(osc, amp, frameOf(q.at("frame")), piece, center.real(), radius,
                                               q.at("critical_refine").at("gamma_radius").number(),
                                               q.at("critical_refine").at("gamma_perp").number(jobDefault("forward-chart.gamma_perp")), go);
        r["critical_refined"] = json::Value::Object{{"s", interval(rc.s)}, {"c", interval(rc.c)}, {"v", interval(rc.v)},
                                                    {"gradient_error", rc.gradientError}, {"tangent_error", rc.tangentError}};
    }
    if (!q.at("points").isNull()) {
        json::Value::Array pts;
        for (const auto& p : q.at("points").array()) {
            const Complex z = (cx(p) - center) / radius;
            json::Value::Object e{{"s", p}, {"x", box(piece.x.evaluate(0, z, 0))}};
            if (piece.hasF2) e["f2"] = box(piece.f2.evaluate(0, z, 0));
            pts.push_back(e);
        }
        r["points"] = pts;
    }
    const auto n = normalizationOf(q.at("normalization"));
    if (!q.at("cell").isNull()) {
        const auto g = c::certifiedFeigenbaumG();
        const auto rep = c::defectOnCell(g, n, piece.x, piece.hasF2 ? &piece.f2 : nullptr, int(q.at("cell").at("subdivisions").number(jobDefault("forward-chart.subdivisions"))),
                                         q.at("cell").at("rho_out").number(jobDefault("forward-chart.rho_out")), q.at("cell").at("half_side").number(1 / std::sqrt(2.0) / (1 + 1e-7)));
        r["cell"] = json::Value::Object{{"defect", std::isfinite(rep.bound) ? json::Value(rep.bound) : json::Value("unbounded")},
                                        {"inside", double(rep.inside)}, {"outside", double(rep.outside)}, {"boundary", double(rep.boundary)}};
    }
    if (!q.at("edges").isNull()) {
        json::Value::Array es;
        for (const auto& e : q.at("edges").array())
            es.push_back(segment(c::segmentImage(n, piece.x, (cx(e.at("a")) - center) / radius, (cx(e.at("b")) - center) / radius,
                                                 int(e.at("k").number(jobDefault("forward-chart.k"))), q.at("rho_out").number(jobDefault("forward-chart.rho_out")))));
        r["edges"] = es;
    }
    return r;
}

json::Value slabPiece(const json::Value& q, const c::DrivenSineOscillator& osc, const c::ComplexParameterDisc& amp, const c::ComplexPeriodMapOptions& o) {
    const auto& ch = q.at("chart");
    c::SlabChart chart;
    chart.yc = cx(ch.at("yc")); chart.xc = cx(ch.at("xc")); chart.ry = ch.at("ry").number(); chart.rx = ch.at("rx").number();
    for (const auto& row : ch.at("S").array()) {
        chart.S.emplace_back();
        for (const auto& v : row.array()) chart.S.back().push_back(v.number());
    }
    const auto piece = c::encloseSlabPiece(osc, amp, frameOf(q.at("frame")), chart, o);
    const auto n = normalizationOf(q.at("normalization"));
    const double h1 = q.at("cell").at("h1").number(jobDefault("forward-chart.h1")), h2 = q.at("cell").at("h2").number(jobDefault("forward-chart.h2"));
    const double rho = q.at("cell").at("rho").number(jobDefault("forward-chart.rho"));
    const double r1 = h1 * std::sqrt(2.0) * (1 + 1e-9);   // the slices of the cell: z1 in the circumdisc of its square
    json::Value::Object r{{"schema", "dynsyslab.forward-chart-slab/v1"}, {"x_error", piece.x.error}, {"seconds", piece.seconds}};
    const double rhoX = q.at("cell").at("rho_x").isNull() ? rho : q.at("cell").at("rho_x").number();   // a negative value: no test
    const bool family = !q.at("family_normalization").isNull();
    c::FamilyNormalization fn;
    if (family) {
        fn.c = model(q.at("family_normalization").at("c"));
        fn.v = model(q.at("family_normalization").at("v"));
        for (const auto& h : q.at("family_normalization").at("h").array()) fn.h.push_back(h.number());
    }
    const auto cb = family ? c::familySlabCellBounds(piece, fn, h1, h2, int(q.at("cell").at("m").number(jobDefault("forward-chart.m"))), rhoX < 0 ? INFINITY : rhoX, rho)
                           : c::slabCellBounds(piece, n, h1, h2, int(q.at("cell").at("m").number(jobDefault("forward-chart.m"))), rhoX < 0 ? INFINITY : rhoX, rho);
    const auto num = [](double v) { return std::isfinite(v) ? json::Value(v) : json::Value("unbounded"); };
    r["bounds"] = json::Value::Object{{"relevant", double(cb.relevant)}, {"total", double(cb.total)}, {"h_y_inf", num(cb.hYInf)},
                                      {"slope_inf", num(cb.slopeInf)}, {"h_x_sup", num(cb.hXSup)}, {"slope_sup", num(cb.slopeSup)},
                                      {"yq", box(cb.yq)}, {"sq", box(cb.sq)}};
    const double T = 2 * 3.14159265358979323846 / osc.omega * double(o.periods);
    r["det_p"] = std::exp(-osc.beta.lo * T) * (1 + 1e-12);   // Liouville: det DP^N = exp(-beta T)
    if (!q.at("points").isNull()) {   // enclosures of X, yq, sq at points (Y, xi) of the piece
        json::Value::Array pts;
        for (const auto& p : q.at("points").array()) {
            const Complex z1 = (cx(p.array().at(0)) - chart.yc) / chart.ry, z2 = (cx(p.array().at(1)) - chart.xc) / chart.rx;
            pts.push_back(json::Value::Object{{"x", box(piece.x.evaluate(z1, z2, 0))}, {"yq", box(piece.yq.evaluate(z1, z2, 0))},
                                              {"sq", box(piece.sq.evaluate(z1, z2, 0))}, {"s", box(piece.s.evaluate(z1, z2, 0))}});
        }
        r["points"] = pts;
    }
    if (!q.at("fold").isNull()) {
        // zeros of dX/dxi on the central slice inside the circle |z2| = rho (argument principle over a k-gon), and where
        // H(X), H(Y) lie there: a critical point of the chart (pi o F, pi) when the winding is nonzero
        const double fr = q.at("fold").at("rho").number(jobDefault("forward-chart.fold_rho"));
        const int k = int(q.at("fold").at("k").number(jobDefault("forward-chart.fold_k")));
        const double theta = fr * (1 + 4.0 / k);
        if (!(theta < 1)) throw std::invalid_argument("forward_chart: fold circle too large");
        const double rr = std::min(0.999, theta * 1.05);   // the central slice, z2 on the disc of radius rr
        c::CTM dx = c::restrictModel(c::derivativeZ2(piece.x), 0, 0, 0, rr);
        dx.error = (dx.error + piece.x.error / (1 - theta)) * (1 + 1e-9);   // Cauchy's estimate on |z2| <= theta
        c::ChartNormalization id;
        id.c = Interval(0); id.v = Interval(1);
        double total = 0, err = 0;
        for (int i = 0; i < k; ++i) {
            const Complex a = std::polar(fr / rr, 2 * 3.14159265358979323846 * i / k), b = std::polar(fr / rr, 2 * 3.14159265358979323846 * (i + 1) / k);
            const auto seg = c::segmentImage(id, dx, a, b, 2, -1e300);
            total += seg.argChange; err += seg.argError;
        }
        const c::CTM xd = c::restrictModel(piece.x, 0, 0, 0, theta), yd = c::restrictModel(piece.y, 0, 0, 0, theta);
        double mx = 0, my = 0;
        const auto px = c::positionOf(n, xd, rho, &mx), py = c::positionOf(n, yd, rho, &my);
        const auto name = [](c::DomainPosition p) { return p == c::DomainPosition::Inside ? "inside" : p == c::DomainPosition::Outside ? "outside" : "boundary"; };
        r["fold"] = json::Value::Object{{"winding", total / (2 * 3.14159265358979323846)}, {"winding_error", err / (2 * 3.14159265358979323846)},
                                        {"x_position", name(px)}, {"x_margin", mx}, {"y_position", name(py)}, {"y_margin", my},
                                        {"derivative_error", dx.error}};
    }
    if (!q.at("edges").isNull()) {
        json::Value::Array es;
        // edges in xi, for every slice of the piece (z1 over the disc of radius r1): avoidance; winding at the central slice
        constexpr double kEdgeShrink = 1 - 1e-6;   // restrictions stay strictly inside the unit polydisc after rounding
        const c::CTM xAll = c::restrictModel(piece.x, 0, r1, 0, kEdgeShrink);
        for (const auto& e : q.at("edges").array()) {
            const Complex a = (cx(e.at("a")) - chart.xc) / chart.rx, b = (cx(e.at("b")) - chart.xc) / chart.rx;
            const int k = int(e.at("k").number(jobDefault("forward-chart.k")));
            const c::CTM xMid = c::restrictModel(piece.x, 0, 0, 0, kEdgeShrink);
            auto all = family ? c::familySegmentImage(fn, xAll, a / (kEdgeShrink), b / (kEdgeShrink), k, rho)
                              : c::segmentImage(n, xAll, a / (kEdgeShrink), b / (kEdgeShrink), k, rho);
            const auto mid = family ? c::familySegmentImage(fn, xMid, a / (kEdgeShrink), b / (kEdgeShrink), k, rho)
                                    : c::segmentImage(n, xMid, a / (kEdgeShrink), b / (kEdgeShrink), k, rho);
            all.argChange = mid.argChange; all.argError = mid.argError; all.maxHalfAngle = std::max(all.maxHalfAngle, mid.maxHalfAngle);
            es.push_back(segment(all));
        }
        r["edges"] = es;
    }
    return r;
}

json::Value normalizationCheck(const json::Value& q) {
    const auto n = normalizationOf(q.at("normalization"));
    const auto& poly = q.at("polygon").array();
    const int k = int(q.at("k").number(jobDefault("forward-chart.k_2")));
    const double rho = q.at("rho").number(jobDefault("forward-chart.rho"));
    double total = 0, err = 0, margin = INFINITY, half = 0;
    for (std::size_t i = 0; i < poly.size(); ++i) {
        const Complex a = cx(poly[i]), b = cx(poly[(i + 1) % poly.size()]);
        const Complex m = 0.5 * (a + b);
        const double r = std::abs(b - a) / 2 * 1.01;
        const c::CTM x = c::CTM::variable(4, 0, 1, m, r);   // the identity on the disc around the edge
        const auto s = c::segmentImage(n, x, (a - m) / r, (b - m) / r, k, rho);
        total += s.argChange; err += s.argError; margin = std::min(margin, s.outsideMargin); half = std::max(half, s.maxHalfAngle);
    }
    return json::Value::Object{{"schema", "dynsyslab.forward-chart-normalization/v1"}, {"arg_change", total}, {"arg_error", err},
                               {"outside_margin", margin}, {"max_half_angle", half}};
}
}  // namespace

json::Value evaluateForwardChartQuery(const json::Value& q) {
    const std::string mode = q.at("mode").string();
    if (mode == "normalization") return normalizationCheck(q);
    c::DrivenSineOscillator osc;
    const auto& map = q.at("map");
    osc.beta = Interval(map.at("beta").number(0));
    osc.a = map.at("a").number(0);
    osc.kappa = map.at("kappa").number(1);
    osc.omega = map.at("omega").number(1);
    c::ComplexParameterDisc amp;
    amp.center = cx(q.at("amplitude").at("center"));
    amp.radius = q.at("amplitude").at("radius").number(0);
    c::ComplexPeriodMapOptions o;
    o.degree = int(q.at("degree").number(jobDefault("forward-chart.degree_2")));
    o.paramDegree = int(q.at("param_degree").number(1));
    o.stepsPerPeriod = std::size_t(q.at("steps_per_period").number(jobDefault("forward-chart.steps_per_period")));
    o.order = std::size_t(q.at("taylor_order").number(jobDefault("forward-chart.taylor_order")));
    o.periods = std::size_t(q.at("periods").number(jobDefault("forward-chart.periods")));
    if (mode == "line" && !q.at("batch").isNull()) {   // several pieces in one process: each entry overrides the query's keys
        json::Value::Array out;
        for (const auto& item : q.at("batch").array()) {
            json::Value::Object merged = q.object();
            merged.erase("batch");
            for (const auto& [key, value] : item.object()) merged[key] = value;
            try { out.push_back(linePiece(json::Value(merged), osc, amp, o)); }
            catch (const std::exception& e) { out.push_back(json::Value::Object{{"error", std::string(e.what())}}); }
        }
        return json::Value::Object{{"schema", "dynsyslab.forward-chart-batch/v1"}, {"results", out}};
    }
    if (mode == "line") return linePiece(q, osc, amp, o);
    if (mode == "slab") return slabPiece(q, osc, amp, o);
    throw std::invalid_argument("forward_chart: mode is line, slab or normalization");
}

}  // namespace dynsyslab::workflow
