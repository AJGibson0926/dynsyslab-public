// Analytic query operation "family_certificate": the family certificate of Hypothesis F (core/FamilyCertificate.hpp;
// docs/architecture/FAMILY_CERTIFICATE.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"family_certificate","mode":"basis"|"coordinates",
//  basis:        "L":24,"r1":0.0038,"tail_weight":1,"rho_out":2.2          // the adapted norm N (cone re-certified) and g's
//                                                                         // coefficients psi(c + w) = sum q_k w^k (midpoints)
//  coordinates:  "L":24,"r1":..,"polynomial":[[2L numbers],...],           // P's coefficients by p-degree
//                "intervals":[[p0,p1],...]                                // u(P) and N(w(P)), and of dP/dp, on each
//  critical:     "map","amplitude":{"center":A,"radius":R},"frame","periods","degree","param_degree","steps_per_period",
//                "taylor_order" (as forward_chart), "center":s0,"radius":r (the critical line piece on the slice Y = 0),
//                "work_radius":rw,"theta":0.5,"gamma_radius":5e-4,"gamma_perp":5e-5,"gamma_degree":8
//                -> zeta_n, epsilon, contraction, c and v as models in p ("terms" as forward_chart's saved models)
//  cells:        "normalization":{"c":model,"v":model,"h":[...]},"polynomial":[[...],...],"bands":[[p0,rp],...],
//                "rho_out":2.2,"batch":[{"center":[re,im],"radius":r,"models":{"x":..,"f2":..},
//                "cell":{"subdivisions":m,"half_side":h},"edges":[{"a":[re,im],"b":[re,im],"k":n}]},...]
//                -> per item: the defect sup |f - g - P| on each band (p = p0 + rp q, |q| <= 1), the sub-square counts, and
//                   the edge margins (all |p| <= 1) with the arg change at p = 0
//  normalization: "normalization":{"c":model,"v":model,"h":[...]},"polygon":[[re,im],...],"rho":1.5,"k":n
//                -> H_p on the polygon's edges avoids the closure of {|w^2 - 0.7| < rho} for every |p| <= 1 (margin), and the
//                   arg change at p = 0
//  design, items: CertificateDesignQuery.cpp (design of P, J and R from a target system; the verdict of items 1 to 3)
// }
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/FamilyCertificate.hpp>

#include <cmath>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
json::Value evaluateFamilyDesign(const json::Value& request);   // CertificateDesignQuery.cpp
json::Value evaluateFamilyItems(const json::Value& request);
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
json::Value numbers(const std::vector<double>& v) {
    json::Value::Array a;
    for (double x : v) a.push_back(x);
    return a;
}
json::Value interval(const Interval& x) { return json::Value::Array{x.lo, x.hi}; }

c::AdaptedNorm normOf(const json::Value& q) {
    return c::adaptedNorm(std::size_t(q.at("L").number(jobDefault("family-certificate.L"))), q.at("r1").number(jobDefault("family-certificate.r1")), q.at("tail_weight").number(1),
                          q.at("rho_out").number(jobDefault("family-certificate.rho_out")), q.at("ru").number(0));
}

json::Value basis(const json::Value& q) {
    const auto n = normOf(q);
    json::Value::Array M;
    for (const auto& row : n.M) M.push_back(numbers(row));
    const auto g = c::certifiedFeigenbaumG();
    json::Value::Array qs;
    for (const auto& z : g.q) qs.push_back(json::Value::Array{z.re.mid(), z.im.mid()});
    return json::Value::Object{{"schema", "dynsyslab.family-basis/v1"}, {"L", double(n.L)}, {"c", n.c}, {"rho", n.rho},
                               {"kappa_phi", n.kappaPhi}, {"kappa_beta", n.kappaBeta}, {"tail_weight", n.tailWeight},
                               {"r1", n.r1}, {"ru", n.ru}, {"Omega", n.Omega}, {"c2sharp", n.c2sharp}, {"c2sharp_u", n.c2sharpU}, {"c2sharp_w", n.c2sharpW}, {"epsilon_T", n.epsilonT},
                               {"omega", numbers(n.omega)}, {"M", M},
                               {"g", json::Value::Object{{"q", qs}, {"c", g.c}, {"rho", g.rho}, {"err", g.err}, {"alpha", g.alpha.mid()}}}};
}

bool isArray(const json::Value& v) { return std::holds_alternative<json::Value::Array>(v.storage()); }
std::complex<double> cx(const json::Value& v) {
    return isArray(v) ? std::complex<double>(v.array().at(0).number(), v.array().at(1).number()) : std::complex<double>(v.number(), 0);
}
std::array<double, 2> pair(const json::Value& v) { return {v.array().at(0).number(), v.array().at(1).number()}; }
json::Value terms(const c::CTM& m) {
    json::Value::Array out;
    for (int l = 0; l <= m.paramDegree(); ++l)
        for (int t = 0; t <= m.degree(); ++t)
            for (int j = 0; j <= t; ++j) {
                const auto z = m.coefficient(t - j, j, l);
                if (z != std::complex<double>(0)) out.push_back(json::Value::Array{double(t - j), double(j), double(l), z.real(), z.imag()});
            }
    return json::Value::Object{{"terms", out}, {"error", m.error}, {"degree", double(m.degree())}, {"param_degree", double(m.paramDegree())}};
}
c::CTM model(const json::Value& v) {
    c::CTM m(int(v.at("degree").number()), int(v.at("param_degree").number()));
    for (const auto& t : v.at("terms").array()) {
        const auto& a = t.array();
        m.coefficient(int(a.at(0).number()), int(a.at(1).number()), int(a.at(2).number())) =
            std::complex<double>(a.at(3).number(), a.at(4).number());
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

c::HeadPolynomial polynomialOf(const json::Value& v, std::size_t L) {
    c::HeadPolynomial P;
    P.L = L;
    for (const auto& row : v.array()) {
        std::vector<double> r;
        for (const auto& x : row.array()) r.push_back(x.number());
        if (r.size() != 2 * L) throw std::invalid_argument("family_certificate: each polynomial row has 2L numbers");
        P.coefficient.push_back(r);
    }
    return P;
}

json::Value coordinates(const json::Value& q) {
    const auto n = normOf(q);
    const auto P = polynomialOf(q.at("polynomial"), n.L);
    json::Value::Array out;
    for (const auto& iv : q.at("intervals").array()) {
        const double p0 = iv.array().at(0).number(), p1 = iv.array().at(1).number();
        const auto a = c::headCoordinates(n, P, p0, p1), d = c::headDerivativeCoordinates(n, P, p0, p1);
        out.push_back(json::Value::Object{{"p", iv}, {"u", interval(a.u)}, {"w", a.w}, {"du", interval(d.u)}, {"dw", d.w}});
    }
    return json::Value::Object{{"schema", "dynsyslab.family-coordinates/v1"}, {"c2sharp", n.c2sharp}, {"Omega", n.Omega}, {"results", out}};
}
json::Value critical(const json::Value& q) {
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
    o.degree = int(q.at("degree").number(jobDefault("family-certificate.degree")));
    o.paramDegree = int(q.at("param_degree").number(1));
    o.stepsPerPeriod = std::size_t(q.at("steps_per_period").number(jobDefault("family-certificate.steps_per_period")));
    o.order = std::size_t(q.at("taylor_order").number(jobDefault("family-certificate.taylor_order")));
    o.periods = std::size_t(q.at("periods").number(jobDefault("family-certificate.periods")));
    const auto frame = frameOf(q.at("frame"));
    const auto piece = c::encloseLinePiece(osc, amp, frame, cx(q.at("center")), q.at("radius").number(), 0, 0, o);
    c::ComplexPeriodMapOptions go = o;
    go.degree = int(q.at("gamma_degree").number(jobDefault("family-certificate.gamma_degree")));
    const auto r = c::familyCriticalPoint(osc, amp, frame, piece, q.at("work_radius").number(jobDefault("family-certificate.work_radius")), q.at("theta").number(jobDefault("family-certificate.theta")),
                                          q.at("gamma_radius").number(jobDefault("family-certificate.gamma_radius")), q.at("gamma_perp").number(jobDefault("family-certificate.gamma_perp")), go);
    json::Value::Array zeta;
    for (int l = 0; l <= r.zeta.paramDegree(); ++l) zeta.push_back(r.zeta.coefficient(0, 0, l).real());
    return json::Value::Object{{"schema", "dynsyslab.family-critical/v1"}, {"x_error", piece.x.error}, {"f2_error", piece.f2.error},
                               {"piece_seconds", piece.seconds}, {"z0", r.z0}, {"work_radius", r.workRadius}, {"zeta", zeta},
                               {"epsilon", r.epsilon}, {"contraction", r.contraction}, {"residual", r.residual},
                               {"derivative", r.derivative}, {"gradient_error", r.gradientError}, {"seconds", r.seconds},
                               {"g_error", r.derivativeModelError}, {"tangent_error", r.tangentError},
                               {"c", terms(r.c)}, {"v", terms(r.v)}};
}

c::FamilyNormalization familyNormalizationOf(const json::Value& v) {
    c::FamilyNormalization n;
    n.c = model(v.at("c"));
    n.v = model(v.at("v"));
    for (const auto& h : v.at("h").array()) n.h.push_back(h.number());
    return n;
}

json::Value cells(const json::Value& q) {
    const auto g = c::certifiedFeigenbaumG();
    const auto n = familyNormalizationOf(q.at("normalization"));
    const std::size_t L = std::size_t(q.at("L").number(jobDefault("family-certificate.L")));
    const auto P = polynomialOf(q.at("polynomial"), L);
    const double rhoOut = q.at("rho_out").number(jobDefault("family-certificate.rho_out"));
    std::vector<std::array<double, 2>> bands;
    if (q.at("bands").isNull()) bands.push_back({0, 1});
    else for (const auto& b : q.at("bands").array()) bands.push_back({b.array().at(0).number(), b.array().at(1).number()});
    json::Value::Array out;
    for (const auto& item : q.at("batch").array()) {
        try {
            const c::CTM x = model(item.at("models").at("x"));
            const bool hasF2 = !item.at("models").at("f2").isNull();
            const c::CTM f2 = hasF2 ? model(item.at("models").at("f2")) : c::CTM();
            const std::complex<double> center = cx(item.at("center"));
            const double radius = item.at("radius").number();
            json::Value::Object r{{"x_error", x.error}};
            if (hasF2) r["f2_error"] = f2.error;
            if (!item.at("cell").isNull()) {
                json::Value::Array per;
                for (const auto& b : bands) {
                    const bool full = b[0] == 0 && b[1] == 1;
                    const auto nb = full ? n : c::restrictNormalization(n, b[0], b[1]);
                    const c::CTM xb = full ? x : c::restrictParameter(x, b[0], b[1]);
                    const c::CTM fb = hasF2 ? (full ? f2 : c::restrictParameter(f2, b[0], b[1])) : c::CTM();
                    const auto rep = c::familyDefectOnCell(g, nb, P, b[0], b[1], xb, hasF2 ? &fb : nullptr,
                                                           int(item.at("cell").at("subdivisions").number(jobDefault("family-certificate.subdivisions"))), rhoOut,
                                                           item.at("cell").at("half_side").number());
                    per.push_back(json::Value::Object{{"band", json::Value::Array{b[0], b[1]}},
                                                      {"defect", std::isfinite(rep.bound) ? json::Value(rep.bound) : json::Value("unbounded")},
                                                      {"inside", double(rep.inside)}, {"outside", double(rep.outside)},
                                                      {"boundary", double(rep.boundary)}});
                }
                r["bands"] = per;
            }
            if (!item.at("edges").isNull()) {
                json::Value::Array es;
                for (const auto& e : item.at("edges").array()) {
                    const auto s = c::familySegmentImage(n, x, (cx(e.at("a")) - center) / radius, (cx(e.at("b")) - center) / radius,
                                                         int(e.at("k").number(jobDefault("family-certificate.k"))), rhoOut);
                    es.push_back(json::Value::Object{{"outside_margin", s.outsideMargin}, {"arg_change", s.argChange},
                                                     {"arg_error", s.argError}, {"max_half_angle", s.maxHalfAngle}});
                }
                r["edges"] = es;
            }
            out.push_back(r);
        } catch (const std::exception& e) { out.push_back(json::Value::Object{{"error", std::string(e.what())}}); }
    }
    return json::Value::Object{{"schema", "dynsyslab.family-cells/v1"}, {"results", out}};
}
json::Value normalizationCheck(const json::Value& q) {
    const auto n = familyNormalizationOf(q.at("normalization"));
    const auto& poly = q.at("polygon").array();
    const int k = int(q.at("k").number(jobDefault("family-certificate.k_2")));
    const double rho = q.at("rho").number(jobDefault("family-certificate.rho"));
    double total = 0, err = 0, margin = INFINITY, half = 0;
    for (std::size_t i = 0; i < poly.size(); ++i) {
        const auto a = cx(poly[i]), b = cx(poly[(i + 1) % poly.size()]);
        const auto m = 0.5 * (a + b);
        const double r = std::abs(b - a) / 2 * 1.01;
        const c::CTM x = c::CTM::variable(n.c.degree(), n.c.paramDegree(), 1, m, r);   // the identity on the disc about the edge
        const auto s = c::familySegmentImage(n, x, (a - m) / r, (b - m) / r, k, rho);
        total += s.argChange; err += s.argError; margin = std::min(margin, s.outsideMargin); half = std::max(half, s.maxHalfAngle);
    }
    return json::Value::Object{{"schema", "dynsyslab.family-normalization/v1"}, {"arg_change", total}, {"arg_error", err},
                               {"outside_margin", margin}, {"max_half_angle", half}};
}
}  // namespace

json::Value evaluateFamilyCertificateQuery(const json::Value& q) {
    const std::string mode = q.at("mode").string();
    if (mode == "basis") return basis(q);
    if (mode == "coordinates") return coordinates(q);
    if (mode == "critical") return critical(q);
    if (mode == "cells") return cells(q);
    if (mode == "normalization") return normalizationCheck(q);
    if (mode == "design") return evaluateFamilyDesign(q);   // CertificateDesignQuery.cpp
    if (mode == "items") return evaluateFamilyItems(q);
    throw std::invalid_argument("family_certificate: mode is basis, coordinates, critical, cells, normalization, design or items");
}

}  // namespace dynsyslab::workflow
