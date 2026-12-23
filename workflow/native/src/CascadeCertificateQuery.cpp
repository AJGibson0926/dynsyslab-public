// Analytic query operations "cascade_certificate", "universal_amplitudes", "universal_jets", "certified_jets",
// "class_manifold" and "renormalization_spectrum".
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"cascade_certificate",
//  "map":{"a":2.25,"kappa":2.25,"omega":1,"phase":0,"beta":0.75},"gamma":[1.03,1.0902],
//  "domain":[[-1.05,-0.03],[2.60,3.12]],
//  "isolation":{"tiles":80,"grid":64,"refinements":3,"max_depth":7,"steps_per_period":64,"taylor_order":10},
//  "start":{"grid":64,"refinements":8,"steps_per_period":64,"taylor_order":12}, "end":{"grid":128,"refinements":6,...},
//  "parts":["isolation","start","end"],"threads":4}
// Proves, for theta'' + beta theta' + a sin theta = kappa gamma cos(omega t + phase), that orbits of least period 2^m with
// multiplier -1 exist for every m at parameters between the two given ones (core/CascadeCertificate.hpp has the theorem).
// "route":"horseshoe" with "orbit_period":q proves flips of least period q 2^m from an empty start and an end with saddles only, one
// of period q with a multiplier larger than 1; "start_at":"upper" when the empty end is the upper gamma. "patches" restricts the
// domain to small boxes around an orbit. "beta" may be a range [lo, hi]; "linear", "cubic" and "bias" add terms to the
// force; "angular":true compares x modulo 2 pi, for rotating orbits, and is refused with a "linear" or "cubic" term (the force
// must be 2 pi-periodic in x).
// Isolation settings: "method" family (default: each box enclosed once per "tiles_per_enclosure" tiles, default 8, with the
// amplitude as a coordinate), direct (per tile) or reference (the original tile-by-tile method); "seed_halves" (default true)
// starts the halves of a failing tile from its boxes on cycles. "progress": a JSON-lines file to which each tile is written as it
// is decided, and from which a restart with the same settings resumes (the CLI uses <query>.progress.jsonl when none is given).
// "derivative":"second_order" in start or end bounds DP on the kept boxes by DP(c) + D^2P(X)(X - c) instead of derivative_split
// (pendulum force only; others keep the split).
// "parts" limits the work, so that the parts can run on different machines. Returns dynsyslab.cascade-certificate/v1, whose
// "proved" is true only when all three parts were asked for and hold.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"universal_amplitudes","terms":24,"modes":4}
// Universal amplitude ratios from the renormalization operator alone (core/UniversalAmplitudes.hpp). Returns
// dynsyslab.universal-amplitudes/v1.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/CascadeCertificate.hpp>
#include <dynsyslab/core/CertifiedJets.hpp>
#include <dynsyslab/core/RenormalizationClasses.hpp>
#include <dynsyslab/core/RenormalizationSpectrum.hpp>
#include <dynsyslab/core/UniversalAmplitudes.hpp>
#include <dynsyslab/core/UniversalJets.hpp>

#include "CascadeIsolationLog.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <variant>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
const json::Value& section(const json::Value& v, const char* key) {
    static const json::Value empty{json::Value::Object{}};
    return v.at(key).isNull() ? empty : v.at(key);
}
Interval range(const json::Value& v) {
    const Interval r(v.array().at(0).number(), v.array().at(1).number());
    if (!(r.lo < r.hi)) throw std::invalid_argument("cascade_certificate: a range needs its lower end first");
    return r;
}
json::Value pair(Interval x) { return json::Value::Array{x.lo, x.hi}; }
std::size_t count(const json::Value& v, const char* key, double fallback) {
    const double n = v.at(key).number(fallback);
    if (!(n >= 0 && n <= 1e6)) throw std::invalid_argument(std::string("cascade_certificate: ") + key + " is out of range");
    return std::size_t(n);
}
struct Settings { c::DrivenSineOscillator osc; c::InvariantGraphOptions graph; };
Settings settings(const json::Value& request, const json::Value& part, double grid, double refinements, double order) {
    Settings s;
    const auto& map = request.at("map");
    s.osc.beta = std::holds_alternative<json::Value::Array>(map.at("beta").storage()) ? range(map.at("beta")) : Interval(map.at("beta").number());
    s.osc.a = map.at("a").number(0);
    s.osc.linear = map.at("linear").number(0);
    s.osc.cubic = map.at("cubic").number(0);
    s.osc.bias = map.at("bias").number(0);
    s.osc.kappa = map.at("kappa").number(1);
    s.osc.omega = map.at("omega").number(1);
    s.osc.phase = map.at("phase").number(0);
    if (!(s.osc.beta.lo > 0)) throw std::invalid_argument("cascade_certificate: the theorem needs positive damping");
    s.osc.stepsPerPeriod = count(part, "steps_per_period", 64);
    s.osc.order = count(part, "taylor_order", order);
    if (!request.at("patches").isNull())
        for (const auto& p : request.at("patches").array()) s.graph.patches.push_back({range(p.array().at(0)), range(p.array().at(1))});
    s.graph.initialGrid = count(part, "grid", grid);
    s.graph.refinements = count(part, "refinements", refinements);
    s.graph.angular = request.at("angular").boolean(false);
    // Comparing x modulo 2 pi needs P(x + 2 pi, v) = P(x, v) + (2 pi, 0): only the sine and the bias are 2 pi-periodic in x.
    if (s.graph.angular && (s.osc.linear != 0 || s.osc.cubic != 0))
        throw std::invalid_argument("cascade_certificate: \"angular\": true needs a force that is 2 pi-periodic in x; "
                                    "\"linear\" and \"cubic\" must be 0");
    s.graph.derivativeSplit = std::clamp<std::size_t>(count(part, "derivative_split", 1), 1, 8);
    s.graph.secondOrderDerivative = part.at("derivative").string("split") == "second_order";
    s.graph.threads = unsigned(std::clamp<std::size_t>(count(request, "threads", 2), 1, 64));
    return s;
}
json::Value reportJson(const c::InvariantSetReport& r, double gamma, bool proved) {
    json::Value::Array rows;
    for (const auto& k : r.components)
        rows.push_back(json::Value::Object{{"boxes", double(k.boxes)}, {"edges", double(k.edges)},
            {"hull", json::Value::Array{pair(k.hull[0]), pair(k.hull[1])}}, {"cyclic_period", double(k.cyclicPeriod)},
            {"kind", k.kind}, {k.kind == "attracting_orbit" ? "contraction" : "expansion", k.expansion},
            {"no_power_of_two_sink", k.excludesPowerOfTwoSinks()}});
    return json::Value::Object{{"gamma", gamma}, {"grid", double(r.grid)}, {"kept_boxes", double(r.keptBoxes)},
                               {"components", rows}, {"proved", proved}};
}
}  // namespace

json::Value evaluateCascadeCertificateQuery(const json::Value& request) {
    const auto gamma = range(request.at("gamma"));
    const auto& sides = request.at("domain").array();
    const numerics::IVec2 domain{range(sides.at(0)), range(sides.at(1))};
    const auto wants = [&](const char* part) {
        if (request.at("parts").isNull()) return true;
        const auto& parts = request.at("parts").array();
        return std::any_of(parts.begin(), parts.end(), [&](const json::Value& p) { return p.string() == part; });
    };
    json::Value::Object out{{"schema", "dynsyslab.cascade-certificate/v1"}, {"map", request.at("map")}, {"gamma", pair(gamma)},
                            {"domain", request.at("domain")}};
    bool all = true;
    const auto route = request.at("route").string("attractor");
    if (route != "attractor" && route != "horseshoe") throw std::invalid_argument("cascade_certificate: route is attractor or horseshoe");
    const bool horseshoe = route == "horseshoe";
    const bool upper = request.at("start_at").string("lower") == "upper";
    const double startGamma = upper ? gamma.hi : gamma.lo, endGamma = upper ? gamma.lo : gamma.hi;
    out["route"] = route;
    if (wants("start")) {
        auto s = settings(request, section(request, "start"), 64, 8, 12);
        s.osc.amplitude = Interval(startGamma);
        const auto r = c::classifyInvariantSet(s.osc, domain, s.graph);
        const bool ok = horseshoe ? r.components.empty() : r.components.size() == 1 && r.components[0].kind == "attracting_orbit";
        all = all && ok;
        out["start"] = reportJson(r, startGamma, ok);
    } else all = false;
    if (wants("end")) {
        auto s = settings(request, section(request, "end"), 128, 6, 12);
        s.osc.amplitude = Interval(endGamma);
        const auto r = c::classifyInvariantSet(s.osc, domain, s.graph);
        bool ok = std::all_of(r.components.begin(), r.components.end(), [&](const auto& k) {
            return horseshoe ? k.kind == "saddles" : k.excludesPowerOfTwoSinks(); });
        if (horseshoe) ok = ok && c::certifyRegularSaddle(s.osc, domain, s.graph, count(request, "orbit_period", 1));
        all = all && ok;
        out["end"] = reportJson(r, endGamma, ok);
    } else all = false;
    if (wants("isolation")) {
        const auto& part = section(request, "isolation");
        const auto s = settings(request, part, 64, 3, 10);
        const auto tiles = std::max<std::size_t>(1, count(part, "tiles", 80)), depth = std::min<std::size_t>(count(part, "max_depth", 7), 16);
        // "method": "family" (default; the amplitude as a coordinate, tiles_per_enclosure tiles per enclosure), "direct" (every box
        // per tile, halves still seeded) or "reference" (certifyIsolation: every tile and half from the coarse grid).
        const auto method = part.at("method").string("family");
        if (method != "family" && method != "direct" && method != "reference")
            throw std::invalid_argument("cascade_certificate: isolation method is family, direct or reference");
        c::IsolationOptions iso;
        iso.maxDepth = depth;
        iso.tilesPerEnclosure = method == "family" ? std::max<std::size_t>(1, count(part, "tiles_per_enclosure", 8)) : 0;
        iso.seedHalves = part.at("seed_halves").boolean(true);
        iso.familyTolerance = part.at("family_tolerance").number(1.0);
        auto key = part;   // the progress file belongs to these settings; where it is written does not matter
        if (!key.isNull()) key.object().erase("progress");
        cascade_log::TileLog log;
        const auto progress = part.at("progress").string(request.at("progress").string());
        if (!progress.empty())
            log = cascade_log::TileLog(progress, json::Value::Object{{"map", request.at("map")}, {"gamma", pair(gamma)},
                {"domain", request.at("domain")}, {"patches", request.at("patches")}, {"angular", request.at("angular")}, {"isolation", key}});
        const auto rowsOf = [](const std::vector<c::IsolationTile>& pieces) {
            json::Value::Array rows;
            for (const auto& t : pieces)
                rows.push_back(json::Value::Object{{"gamma", json::Value::Array{t.lo, t.hi}}, {"grid", double(t.grid)},
                    {"kept_boxes", double(t.keptBoxes)}, {"boxes_from_the_edge", double(t.margin)}, {"proved", t.proved},
                    {"integrations", double(t.enclosures)}, {"seconds", t.seconds}});
            return json::Value(rows);
        };
        iso.skip = [&](std::size_t k) { return log.done(k); };
        iso.finished = [&](std::size_t k, const std::vector<c::IsolationTile>& pieces) {
            log.write(k, rowsOf(pieces));
            bool proved = true; double seconds = 0;
            for (const auto& t : pieces) { proved = proved && t.proved; seconds += t.seconds; }
            std::cerr << "isolation tile " << k + 1 << "/" << tiles << (proved ? " proved" : " NOT proved") << " in " << seconds << " s\n";
        };
        if (method == "reference") {
            const auto edge = [&](std::size_t k) { return k == tiles ? gamma.hi : gamma.lo + (gamma.hi - gamma.lo) * double(k) / double(tiles); };
            for (std::size_t k = 0; k < tiles; ++k)
                if (!iso.skip(k)) iso.finished(k, c::certifyIsolation(s.osc, domain, edge(k), edge(k + 1), s.graph, depth));
        } else (void)c::certifyIsolationTiles(s.osc, domain, gamma.lo, gamma.hi, tiles, s.graph, iso);
        json::Value::Array rows;
        bool ok = true;
        for (std::size_t k = 0; k < tiles; ++k)
            for (const auto& row : log.pieces(k).array()) { ok = ok && row.at("proved").boolean(); rows.push_back(row); }
        all = all && ok;
        out["isolation"] = json::Value::Object{{"tiles", rows}, {"proved", ok}, {"method", method}};
    } else all = false;
    out["proved"] = all;
    out["statement"] = all ? "For every m >= 0 there is a gamma in the open range at which an orbit of least period q 2^m (q the orbit_period) in the domain has a multiplier equal to -1."
                           : "Not proved: every part must be asked for and hold.";
    return out;
}

json::Value evaluateUniversalAmplitudesQuery(const json::Value& request) {
    const auto r = c::universalAmplitudes(std::size_t(request.at("terms").number(double(c::kDefaultUniversalAmplitudeTerms))),
                                          std::size_t(request.at("modes").number(jobDefault("cascade-certificate.modes"))));
    json::Value::Array modes;
    for (std::size_t j = 0; j < r.eigenvalues.size(); ++j) {
        json::Value::Object ratios;
        if (r.nontrivial[j])
            for (const auto& e : r.events) ratios[e.name] = e.amplitude[j] / r.events[0].amplitude[j];
        modes.push_back(json::Value::Object{{"eigenvalue", r.eigenvalues[j]}, {"kind", r.nontrivial[j] ? "nontrivial" : "coordinate_change"},
                                            {"amplitude_over_flip", ratios}});
    }
    json::Value::Object positions;
    for (const auto& e : r.events) positions[e.name] = e.position;
    return json::Value::Object{{"schema", "dynsyslab.universal-amplitudes/v1"}, {"alpha", r.alpha}, {"delta", r.delta}, {"rho", r.rho},
                               {"positions", positions}, {"modes", modes},
                               {"note", "double-double series of the unstable manifold; numerical, not a certificate"}};
}

// {"operation":"universal_jets","terms":24,"modes":2,"order":2}: Taylor coefficients H_E,n of the event surfaces in Koopman
// coordinates of renormalization, and the complete set of universal constants gauge fixed on the flips.
json::Value evaluateUniversalJetsQuery(const json::Value& request) {
    const auto r = c::universalJets(count(request, "terms", 24), count(request, "modes", 2), int(request.at("order").number(jobDefault("cascade-certificate.order"))));
    json::Value::Array indices, eigenvalues, events;
    for (const auto& n : r.indices) { json::Value::Array a; for (int x : n) a.push_back(double(x)); indices.push_back(a); }
    for (const double l : r.eigenvalues) eigenvalues.push_back(l);
    for (const auto& e : r.events) {
        json::Value::Array h, inv, second;
        for (const double x : e.coefficient) h.push_back(x);
        for (const double x : e.invariant) inv.push_back(x);
        for (const double x : e.selfSecond) second.push_back(x);
        events.push_back(json::Value::Object{{"name", e.name}, {"position", e.position}, {"jet", h}, {"invariant", inv}, {"second_order", second}});
    }
    return json::Value::Object{{"schema", "dynsyslab.universal-jets/v1"}, {"alpha", r.alpha}, {"delta", r.delta},
                               {"eigenvalues", eigenvalues}, {"indices", indices}, {"events", events},
                               {"resonance_margin", r.resonanceMargin},
                               {"note", "jet: H_E,n in the computed normalization; invariant: position over the flip's for n = 0, else "
                                        "(H_E,n/H_E,0)/prod_j (H_flip,e_j/H_flip,0)^n_j, universal; second_order: H_E,2e_j H_E,0/H_E,e_j^2. "
                                        "Double-double; numerical, not a certificate"}};
}

// {"operation":"certified_jets","modes":1,"order":1,"terms_w":34,"terms_u":14}: the computer-assisted proof of
// core/CertifiedJets.hpp. Every number is an interval proved to contain the true value; "text" gives midpoint +- radius.
// About 3 minutes at the defaults; stage 1 (fixed point and eigenvalues only) takes seconds.
json::Value evaluateCertifiedJetsQuery(const json::Value& request) {
    const auto r = c::certifiedJets(int(request.at("modes").number(1)), int(request.at("order").number(1)), int(request.at("terms_w").number(jobDefault("cascade-certificate.terms_w"))),
                                    int(request.at("terms_u").number(jobDefault("cascade-certificate.terms_u"))), int(request.at("stage").number(jobDefault("cascade-certificate.stage"))));
    const auto enc = [](const c::Enclosure& e) {
        return json::Value::Object{{"lo", e.lo}, {"hi", e.hi}, {"text", e.text}};
    };
    json::Value::Array indices, eigenvalues, events, log;
    for (const auto& n : r.indices) { json::Value::Array a; for (int x : n) a.push_back(double(x)); indices.push_back(a); }
    for (const auto& l : r.eigenvalues) eigenvalues.push_back(enc(l));
    for (const auto& line : r.log) log.push_back(line);
    for (const auto& e : r.events) {
        json::Value::Array h, inv, second;
        for (const auto& x : e.coefficient) h.push_back(enc(x));
        for (const auto& x : e.invariant) inv.push_back(enc(x));
        for (const auto& x : e.selfSecond) second.push_back(enc(x));
        events.push_back(json::Value::Object{{"name", e.name}, {"position", enc(e.position)}, {"slope", enc(e.slope)}, {"jet", h},
                                             {"invariant", inv}, {"second_order", second}});
    }
    // Hypothesis M (Misiurewicz 1981; Wang & Young 2001) at the merge and at full chaos, and the window's fold (H1D)
    json::Value::Array mis, fold;
    for (const auto& m : r.misiurewicz)
        mis.push_back(json::Value::Object{{"event", m.name}, {"s", enc(m.scaleF)}, {"F_of_s", enc(m.innerMin)}, {"c2", enc(m.secondIterate)},
                                          {"landing", enc(m.landing)}, {"multiplier", enc(m.multiplier)},
                                          {"schwarzian_numerator_sup", m.schwarzianNumerator}, {"psi_prime_sup", m.psiPrimeMax},
                                          {"holds", std::abs(m.scaleF.hi) < 1 && std::abs(m.scaleF.lo) < 1 && m.innerMin.lo > 0 &&
                                                        (m.multiplier.lo > 1 || m.multiplier.hi < -1) && m.schwarzianNumerator < 0 &&
                                                        m.psiPrimeMax < 0}});
    const char* foldNames[] = {"u", "x", "f3_second", "g_low_end", "g_high_end", "e_far_end"};
    json::Value::Object foldBoxes;
    for (std::size_t i = 0; i < r.windowFold.size() && i < 6; ++i) foldBoxes[foldNames[i]] = enc(r.windowFold[i]);
    return json::Value::Object{{"schema", "dynsyslab.certified-jets/v1"}, {"alpha", enc(r.alpha)}, {"delta", enc(r.delta)},
                               {"eigenvalues", eigenvalues}, {"fixed_point_radius", r.fixedPointRadius},
                               {"largest_solve_z", r.largestSolveZ}, {"manifold_tail", r.manifoldTail}, {"indices", indices},
                               {"events", events}, {"log", log}, {"misiurewicz", mis},
                               {"window_fold", json::Value::Object{{"holds", r.windowFoldHolds}, {"boxes", foldBoxes}}},
                               {"note", "computer-assisted proof in outward-rounded double-double interval arithmetic: each "
                                        "interval contains the true value; slope excludes 0 (transversality); an invariant "
                                        "marked 'not certified' had a denominator enclosure containing 0"}};
}

// {"operation":"class_manifold","degree":4,"tupling":2,"terms":30,"order":12,"range":1.2,"at":[u...]}: W^u of the n-tupling operator at a
// critical point of degree z and the events along it (core/RenormalizationClasses.hpp). Degree 6..16 (doubling) by collocation,
// "terms" being the number of nodes; "basis" says how the returned maps are written.
json::Value evaluateClassManifoldQuery(const json::Value& request) {
    std::vector<double> at;
    if (!request.at("at").isNull()) for (const auto& u : request.at("at").array()) at.push_back(u.number());
    const auto r = c::classManifold(int(request.at("degree").number(jobDefault("cascade-certificate.degree"))), int(request.at("tupling").number(jobDefault("cascade-certificate.tupling"))), count(request, "terms", 30),
                                    int(request.at("order").number(jobDefault("cascade-certificate.order_2"))), request.at("range").number(jobDefault("cascade-certificate.range")), at);
    json::Value::Array events, norms;
    for (const auto& e : r.events)
    {
        json::Value::Array m; for (const double x : e.map) m.push_back(x);
        events.push_back(json::Value::Object{{"name", e.name}, {"position", e.position}, {"ratio", e.ratio}, {"slope", e.slope}, {"map", m}});
    }
    for (const double x : r.seriesNorms) norms.push_back(x);
    json::Value::Array samples;
    for (std::size_t i = 0; i < r.samples.size(); ++i) {
        json::Value::Array m; for (const double x : r.samples[i]) m.push_back(x);
        samples.push_back(json::Value::Object{{"u", at[i]}, {"map", m}});
    }
    return json::Value::Object{{"schema", "dynsyslab.class-manifold/v1"}, {"basis", r.basis}, {"samples", samples}, {"degree", double(r.degree)}, {"tupling", double(r.tupling)},
                               {"alpha", r.alpha}, {"delta", r.delta}, {"series_norms", norms}, {"events", events},
                               {"note", "ratio: position over the reference event's (the flip, u > 0, nearest 0; else superstable_n); universal for the class. "
                                        "Numerical, not a certificate: double-double for degree 2 and 4, double collocation from degree 6"}};
}

// {"operation":"renormalization_spectrum","degree":2,"tupling":2,"terms":36}
json::Value evaluateRenormalizationSpectrumQuery(const json::Value& request) {
    const auto r = c::renormalizationSpectrum(int(request.at("degree").number(jobDefault("cascade-certificate.degree"))), int(request.at("tupling").number(jobDefault("cascade-certificate.tupling"))), count(request, "terms", 36));
    json::Value::Array values, g;
    for (const auto& v : r.values)
        values.push_back(json::Value::Object{{"value", v.value}, {"exponent", std::log(std::abs(v.value)) / std::log(r.delta)},
                                             {"kind", v.value > 1 ? "expanding" : v.coordinateOrder ? "coordinate_change" : "scaling"}});
    for (const double v : r.fixedPoint) g.push_back(v);
    return json::Value::Object{{"schema", "dynsyslab.renormalization-spectrum/v1"}, {"alpha", r.alpha}, {"delta", r.delta},
                               {"eigenvalues", values}, {"fixed_point", g},
                               {"note", "double-double; only eigenvalues on which two truncations agree; numerical, not a certificate"}};
}
}  // namespace dynsyslab::workflow
