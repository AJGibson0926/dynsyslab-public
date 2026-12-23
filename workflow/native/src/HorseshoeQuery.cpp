// Analytic query operation "horseshoe": computer-assisted proofs of topological horseshoes by covering relations of h-sets
// (core/CoveringRelations.hpp; Zgliczynski & Gidea 2004, J. Differential Equations 202:32; Galias & Zgliczynski 2001,
// Nonlinearity 14:909), with h-sets found by core/HorseshoeSearch.hpp or given, over parameter boxes.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"horseshoe",
//  "map":{"kind":"pendulum","a":2.25,"kappa":2.25,"omega":1,"phase":0,"gamma":[lo,hi],"beta":[lo,hi],"period":1,
//         "validated_steps_per_period":64,"taylor_order":18,"steps_per_period":256}
//     or {"kind":"henon","a":[lo,hi],"b":[lo,hi]},
//  "start":[x,y], "saddle":[x,y] (optional: skips the closest-return search),
//  "h_sets":[{"center":[x,y],"u":[ux,uy],"s":[sx,sy]},...], "iterate":k, "relations":[[from,to,winding],...] (optional: no search),
//  "search":{"max_iterate":6,"samples":3000,"margin":0.08,"target_grid":40,"width_factor":2,"min_half_width":1e-5,
//            "manifold_spacing":0.002,"max_arc_length":40,"settle":500},
//  "covering":{"initial_pieces":4,"max_pieces":20000,"min_piece_fraction":1e-6},
//  "tiling":{"gamma":[lo,hi,n],"beta":[lo,hi,n],"max_depth":2,"threads":1}, "diagnostics":false,
//  "crossed_form":{"grid_u":16,"grid_s":2,"max_depth":9,"max_pieces":40000,"split_s":false,
//                 "fail_fast":true,"worst_first":true,"stop_on_failure":false} (default on; false skips it),
//  "progress":{"file":"run.progress.jsonl","min_interval_s":5,"budget_s":0,"budget_pieces":0} (optional heartbeat and budget; see
//                 core/Progress.hpp: a spent budget ends the run with an unproved partial result and "budget_exhausted": true)}
// Every proved horseshoe also gets its crossed-form (Conley-Moser cone) constants (core/CrossedForm.hpp): per relation the
// Lipschitz bounds of u = P(u', s) and s' = Q(u', s) in h-set coordinates, and lambda, the hypotheses of the Lean theorem
// DynLib.CrossedForm.full_shift ("crossed_form" in each cell's certificate).
// The pendulum is theta'' + beta theta' + a sin theta = kappa gamma cos(omega t + phase), with base map f = P^period (P: the
// period map over 2 pi / omega). The search runs on the double-precision DOP853 period map at the box's centre; the proof runs
// on the validated period map (core/ValidatedOscillator.hpp) for every (gamma, beta) in the box, and its entropy bound is per
// application of P. Without "tiling" the box is map.gamma x map.beta. With it, each grid cell is tried, and a cell that is not
// proved is split into four, down to max_depth, each sub-cell first with its parent's h-sets and then with a fresh search.
// Returns dynsyslab.horseshoe/v1.
#include <dynsyslab/workflow/AnalyticQuery.hpp>
#include "JobDefaults.hpp"

#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/CrossedForm.hpp>
#include <dynsyslab/core/HorseshoeSearch.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
constexpr double kTwoPi = 6.283185307179586;
json::Value pair(double a, double b) { return json::Value::Array{a, b}; }
json::Value interval(Interval x) { return pair(x.lo, x.hi); }
Interval intervalOf(const json::Value& v) {
    if (std::holds_alternative<double>(v.storage())) return Interval(v.number());
    return Interval(v.array().at(0).number(), v.array().at(1).number());
}
bool has(const json::Value& v, const char* key) {
    return std::holds_alternative<json::Value::Object>(v.storage()) && !v.at(key).isNull();
}
const json::Value& section(const json::Value& v, const char* key) {
    static const json::Value empty{json::Value::Object{}};
    return has(v, key) ? v.at(key) : empty;
}
c::PlanarPoint point(const json::Value& v) { return {v.array().at(0).number(), v.array().at(1).number()}; }

struct Setup {
    bool pendulum{};
    json::Value map;
    c::DrivenSineOscillator osc;          // pendulum: a, kappa, omega, phase, steps, order (parameters set per box)
    std::size_t period{1}, steps{256};
    double angle{};                        // 2 pi for the pendulum
    c::HorseshoeSearchOptions search;
    c::CoveringOptions covering;
    bool crossed{true};                    // crossed-form constants of every proved horseshoe (core/CrossedForm.hpp)
    c::CrossedFormOptions crossedOptions;
};

struct Box { Interval p, q; };   // (gamma, beta) or (a, b)

c::PlanarPointMap pointMap(const Setup& s, double p, double q) {
    if (!s.pendulum) return [p, q](const c::PlanarPoint& x) { return c::PlanarPoint{1 + x[1] - p * x[0] * x[0], q * x[0]}; };
    c::SystemConfiguration config;
    config.identifier = "nonlinear_pendulum";
    config.parameters = {{"length_m", 1.0}, {"mass_kg", 1.0}, {"gravity_m_s2", s.osc.a}, {"damping_n_m_s", q}};
    config.driver = {s.osc.kappa * p, s.osc.omega / kTwoPi, s.osc.phase};
    std::shared_ptr<c::ODESystem> system = c::createSystem(config);
    c::StroboscopicSettings settings;
    settings.stepsPerPeriod = s.steps;
    const auto driver = config.driver;
    const std::size_t period = s.period;
    return [system, driver, settings, period](const c::PlanarPoint& x) {
        std::vector<double> y{x[0], x[1]};
        for (std::size_t i = 0; i < period; ++i) y = c::stroboscopicMap(*system, driver, settings, y);
        return c::PlanarPoint{y[0], y[1]};
    };
}

c::ValidatedSetMap setMap(const Setup& s, const Box& b, std::size_t iterate) {
    if (!s.pendulum) return c::henonSetMap(b.p, b.q, iterate);
    c::DrivenSineOscillator o = s.osc;
    o.amplitude = b.p;
    o.beta = b.q;
    return c::oscillatorSetMap(o, iterate * s.period);
}

c::ValidatedJacobianMap jacobianMap(const Setup& s, const Box& b, std::size_t iterate) {
    if (!s.pendulum) return c::henonJacobianMap(b.p, b.q, iterate);
    c::DrivenSineOscillator o = s.osc;
    o.amplitude = b.p;
    o.beta = b.q;
    return c::oscillatorJacobianMap(o, iterate * s.period);
}

// The crossed-form constants as the hypotheses of DynLib.CrossedForm.Crossed and full_shift
// (research/koopman-renormalization/lean/DynLib/CrossedForm.lean).
json::Value crossedJson(const c::CrossedFormCertificate& x) {
    json::Value::Array edges;
    for (const auto& e : x.edges)
        edges.push_back(json::Value::Object{{"from", double(e.from)}, {"to", double(e.to)}, {"winding", double(e.winding)},
                                            {"lip_P", e.lipP}, {"lip_Q", e.lipQ}, {"sign_A", double(e.signA)},
                                            {"min_abs_A", std::isfinite(e.minAbsA) ? json::Value(e.minAbsA) : json::Value()},
                                            {"pieces", double(e.pieces)}, {"proved", e.proved}, {"failure", e.failure}});
    json::Value::Array alphabet, transition;
    for (const auto a : x.fullShift) alphabet.emplace_back(double(a));
    for (const int t : x.transition) transition.emplace_back(double(t));
    return json::Value::Object{
        {"proved", x.proved}, {"all_edges", x.allEdges}, {"lambda", x.lambda}, {"D", 2.0}, {"edges", edges},
        {"full_shift_symbols", alphabet}, {"transition", transition},
        {"spectral_radius", json::Value::Array{x.spectral.lower, x.spectral.upper}}, {"enclosures", double(x.enclosures)},
        {"probes", double(x.probes)}, {"not_attempted", double(x.notAttempted)}, {"budget_exhausted", x.budgetExhausted},
        {"coordinates", "h-set coordinates (u, s) in [-1,1]^2, max metric; u = P(u', s), s' = Q(u', s)"},
        {"lean", json::Value::Object{
            {"structure", "DynLib.CrossedForm.Crossed with sigma = full_shift_symbols, X = Y = [-1,1]"},
            {"lam", x.lambda}, {"hlam0", "0 <= lam"}, {"hlam1", x.proved ? "lam < 1 (certified)" : "not certified"},
            {"hP", "dist (P a b x y) (P a b x' y') <= lam * max (dist x x') (dist y y'): lip_P <= lam per edge"},
            {"hQ", "dist (Q a b x y) (Q a b x' y') <= lam * max (dist x x') (dist y y'): lip_Q <= lam per edge"},
            {"D", "2 (diameter of [-1,1])"},
            {"hF", "full_shift: from the covering relations (degree +-1, caps missed) and sign_A constant per edge"}}}};
}

json::Value setsJson(const std::vector<c::HSet>& sets) {
    json::Value::Array out;
    for (const auto& h : sets)
        out.push_back(json::Value::Object{{"center", pair(h.center[0], h.center[1])}, {"u", pair(h.frame[0], h.frame[2])},
                                          {"s", pair(h.frame[1], h.frame[3])}});
    return out;
}

struct Attempt {
    bool proved{};
    c::HorseshoeSearchResult search;
    std::vector<c::HSet> sets;
    std::vector<int> windings;
    std::size_t iterate{};
    c::HorseshoeCertificate cert;
    bool crossedRun{};
    c::CrossedFormCertificate crossed;
    double seconds{};
};

Attempt prove(const Setup& s, const Box& b, const std::vector<c::HSet>& sets, const std::vector<int>& windings, std::size_t k) {
    Attempt a;
    a.sets = sets; a.windings = windings; a.iterate = k;
    c::HorseshoeRequest r;
    r.sets = sets;
    r.anglePeriod = s.angle;
    r.mapIterate = double(k * (s.pendulum ? s.period : 1));
    r.options = s.covering;
    const std::size_t m = sets.size();
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) r.candidates.push_back({i, j, windings.empty() ? 0 : windings[i * m + j]});
    a.cert = c::certifyHorseshoe(setMap(s, b, k), r);
    a.proved = a.cert.disjoint && a.cert.entropyLowerBound > 0;
    if (a.proved && s.crossed) {
        a.crossedRun = true;
        a.crossed = c::certifyCrossedForm(jacobianMap(s, b, k), sets, a.cert.edges, s.angle, s.crossedOptions);
    }
    return a;
}

Attempt searchAndProve(const Setup& s, const Box& b, const c::PlanarPoint& start, bool saddleGiven) {
    Attempt a;
    a.search = c::searchHorseshoe(pointMap(s, b.p.mid(), b.q.mid()), start, saddleGiven, s.angle, s.search);
    if (!a.search.found) return a;
    Attempt p = prove(s, b, a.search.sets, a.search.windings, a.search.iterate);
    p.search = std::move(a.search);
    return p;
}

json::Value attemptJson(const Attempt& a, const Box& b, bool pendulum, bool diagnostics, const std::string& how) {
    json::Value::Object o{{pendulum ? "gamma" : "a", interval(b.p)}, {pendulum ? "beta" : "b", interval(b.q)},
                          {"proved", a.proved}, {"how", how}, {"seconds", a.seconds}};
    if (!a.search.note.empty() || a.search.found) {
        json::Value::Object srch{{"note", a.search.note}, {"found", a.search.found}, {"precheck", a.search.precheck},
                                 {"saddle", pair(a.search.saddle[0], a.search.saddle[1])},
                                 {"multipliers", pair(a.search.unstableMultiplier, a.search.stableMultiplier)},
                                 {"iterate", double(a.search.iterate)}, {"entropy_estimate", a.search.entropyEstimate},
                                 {"target_arc", pair(a.search.target[0], a.search.target[1])},
                                 {"spine_length", a.search.spineArc.empty() ? 0.0 : a.search.spineArc.back()}};
        if (diagnostics) {
            json::Value::Array spine, model;
            const std::size_t stride = std::max<std::size_t>(1, a.search.spine.size() / 1500);
            for (std::size_t i = 0; i < a.search.spine.size(); i += stride) spine.push_back(pair(a.search.spine[i][0], a.search.spine[i][1]));
            for (std::size_t i = 0; i < a.search.modelSigma.size(); ++i) model.push_back(pair(a.search.modelSigma[i], a.search.modelImage[i]));
            json::Value::Array arcs;
            for (const auto& x : a.search.arcs) arcs.push_back(pair(x[0], x[1]));
            srch["spine"] = spine; srch["model"] = model; srch["arcs"] = arcs;
        }
        o["search"] = srch;
    }
    if (a.sets.empty()) return o;
    o["iterate"] = double(a.iterate);
    o["h_sets"] = setsJson(a.sets);
    json::Value::Array edges, failures, transition;
    for (const auto& e : a.cert.edges)
        edges.push_back(json::Value::Array{double(e.from), double(e.to), double(e.winding), double(e.degree)});
    for (const auto& f : a.cert.failures) failures.push_back(f);
    for (int t : a.cert.transition) transition.push_back(double(t));
    o["certificate"] = json::Value::Object{{"disjoint", a.cert.disjoint}, {"edges", edges}, {"transition", transition},
                                           {"spectral_radius", pair(a.cert.spectral.lower, a.cert.spectral.upper)},
                                           {"entropy_lower_bound", a.cert.entropyLowerBound},
                                           {"enclosures", double(a.cert.enclosures)}, {"failures", failures}};
    if (a.crossedRun) o["crossed_form"] = crossedJson(a.crossed);
    return o;
}

Box split(const Box& b, int i) {
    const double pm = b.p.mid(), qm = b.q.mid();
    return {i & 1 ? Interval(pm, b.p.hi) : Interval(b.p.lo, pm), i & 2 ? Interval(qm, b.q.hi) : Interval(b.q.lo, qm)};
}

}  // namespace

json::Value evaluateHorseshoeQuery(const json::Value& request) {
    Setup s;
    const auto& map = request.at("map");
    const std::string kind = map.at("kind").string();
    if (kind != "pendulum" && kind != "henon") throw std::invalid_argument("horseshoe: map.kind must be pendulum or henon");
    s.pendulum = kind == "pendulum";
    Box box;
    if (s.pendulum) {
        s.osc.a = map.at("a").number(jobDefault("horseshoe.a"));
        s.osc.kappa = map.at("kappa").number(jobDefault("horseshoe.kappa"));
        s.osc.omega = map.at("omega").number(1.0);
        s.osc.phase = map.at("phase").number(0.0);
        s.osc.stepsPerPeriod = std::size_t(map.at("validated_steps_per_period").number(jobDefault("horseshoe.validated_steps_per_period")));
        s.osc.order = std::size_t(map.at("taylor_order").number(jobDefault("horseshoe.taylor_order")));
        s.period = std::size_t(map.at("period").number(1));
        s.steps = std::size_t(map.at("steps_per_period").number(jobDefault("horseshoe.steps_per_period")));
        s.angle = kTwoPi;
        box = {intervalOf(map.at("gamma")), intervalOf(map.at("beta"))};
        if (s.period < 1 || s.period > 64) throw std::invalid_argument("horseshoe: map.period must lie in 1..64");
    } else {
        box = {intervalOf(map.at("a")), intervalOf(map.at("b"))};
    }
    const auto& so = section(request, "search");
    auto& o = s.search;
    o.maxIterate = std::size_t(so.at("max_iterate").number(double(o.maxIterate)));
    o.samples = std::size_t(so.at("samples").number(double(o.samples)));
    o.margin = so.at("margin").number(o.margin);
    o.maxSheetDistance = so.at("max_sheet_distance").number(o.maxSheetDistance);
    o.targetGrid = std::size_t(so.at("target_grid").number(double(o.targetGrid)));
    o.widthFactor = so.at("width_factor").number(o.widthFactor);
    o.minHalfWidth = so.at("min_half_width").number(o.minHalfWidth);
    o.manifoldSpacing = so.at("manifold_spacing").number(o.manifoldSpacing);
    o.maxArcLength = so.at("max_arc_length").number(o.maxArcLength);
    o.settle = std::size_t(so.at("settle").number(double(o.settle)));
    o.foldAngle = so.at("fold_angle").number(o.foldAngle);
    const auto& co = section(request, "covering");
    s.covering.initialPieces = std::size_t(co.at("initial_pieces").number(double(s.covering.initialPieces)));
    s.covering.maxPieces = std::size_t(co.at("max_pieces").number(double(s.covering.maxPieces)));
    s.covering.minPieceFraction = co.at("min_piece_fraction").number(s.covering.minPieceFraction);
    const bool diagnostics = request.at("diagnostics").boolean(false);
    if (std::holds_alternative<bool>(request.at("crossed_form").storage())) s.crossed = request.at("crossed_form").boolean(true);
    if (std::holds_alternative<json::Value::Object>(request.at("crossed_form").storage())) {
        const auto& x = request.at("crossed_form");
        s.crossedOptions.gridU = std::size_t(x.at("grid_u").number(double(s.crossedOptions.gridU)));
        s.crossedOptions.gridS = std::size_t(x.at("grid_s").number(double(s.crossedOptions.gridS)));
        s.crossedOptions.splitS = x.at("split_s").boolean(false);
        s.crossedOptions.maxDepth = std::size_t(x.at("max_depth").number(double(s.crossedOptions.maxDepth)));
        s.crossedOptions.maxPieces = std::size_t(x.at("max_pieces").number(double(s.crossedOptions.maxPieces)));
        s.crossedOptions.failFast = x.at("fail_fast").boolean(true);
        s.crossedOptions.worstFirst = x.at("worst_first").boolean(true);
        s.crossedOptions.stopOnFailure = x.at("stop_on_failure").boolean(false);
    }

    json::Value::Object out{{"schema", "dynsyslab.horseshoe/v1"},
                            {"map", map},
                            {"theorem", "covering relations of pairwise disjoint h-sets (Zgliczynski-Gidea 2004): the map has a compact "
                                        "invariant set on which it is semiconjugate to the subshift of the transition matrix; "
                                        "topological entropy >= log rho / (applications of P)"},
                            {"assumption", "library sin, cos, exp and log accurate to 4 ulps (numerics/Interval.hpp)"}};
    if (has(request, "h_sets")) {   // check given h-sets on the box
        std::vector<c::HSet> sets;
        for (const auto& h : request.at("h_sets").array()) {
            const auto ce = point(h.at("center")), u = point(h.at("u")), sv = point(h.at("s"));
            sets.push_back({ce, {u[0], sv[0], u[1], sv[1]}});
        }
        const std::size_t k = std::size_t(request.at("iterate").number(1));
        std::vector<int> windings(sets.size() * sets.size(), 0);
        if (has(request, "relations"))
            for (const auto& r : request.at("relations").array())
                windings.at(std::size_t(r.array().at(0).number()) * sets.size() + std::size_t(r.array().at(1).number())) = int(r.array().at(2).number());
        const auto t0 = std::chrono::steady_clock::now();
        Attempt a = prove(s, box, sets, windings, k);
        a.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        out["result"] = attemptJson(a, box, s.pendulum, diagnostics, "given");
        return out;
    }
    const bool saddleGiven = has(request, "saddle");
    const c::PlanarPoint start = saddleGiven ? point(request.at("saddle")) : point(request.at("start"));
    std::vector<Box> cells;
    std::size_t maxDepth = 0, threads = 1;
    if (has(request, "tiling")) {
        const auto& t = request.at("tiling");
        const auto& gp = t.at(s.pendulum ? "gamma" : "a").array();
        const auto& gq = t.at(s.pendulum ? "beta" : "b").array();
        const std::size_t np = std::size_t(gp.at(2).number()), nq = std::size_t(gq.at(2).number());
        for (std::size_t j = 0; j < nq; ++j)
            for (std::size_t i = 0; i < np; ++i) {
                auto edgeOf = [](const json::Value::Array& g, std::size_t i, std::size_t n) {
                    return g.at(0).number() + (g.at(1).number() - g.at(0).number()) * double(i) / double(n);
                };
                cells.push_back({Interval(edgeOf(gp, i, np), edgeOf(gp, i + 1, np)), Interval(edgeOf(gq, j, nq), edgeOf(gq, j + 1, nq))});
            }
        maxDepth = std::size_t(t.at("max_depth").number(0));
        threads = std::clamp<std::size_t>(std::size_t(t.at("threads").number(1)), 1, 2);
    } else {
        cells.push_back(box);
    }
    std::vector<json::Value::Array> results(cells.size());
    std::atomic<std::size_t> next{0};
    auto worker = [&]() {
        for (std::size_t i; (i = next++) < cells.size();) {
            struct Job { Box b; std::size_t depth; const Attempt* parent; };
            std::vector<Attempt> keep;
            keep.reserve(64);
            std::vector<Job> jobs{{cells[i], 0, nullptr}};
            while (!jobs.empty()) {
                Job j = jobs.back(); jobs.pop_back();
                const auto t0 = std::chrono::steady_clock::now();
                Attempt a;
                std::string how = "search";
                if (j.parent && !j.parent->sets.empty()) {
                    a = prove(s, j.b, j.parent->sets, j.parent->windings, j.parent->iterate);
                    a.search = j.parent->search;
                    how = "parent h-sets";
                }
                if (!a.proved) {
                    try { a = searchAndProve(s, j.b, start, saddleGiven); how = "search"; }
                    catch (const std::exception& e) { a = Attempt{}; a.search.note = e.what(); }
                }
                a.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (a.proved || j.depth >= maxDepth) { results[i].push_back(attemptJson(a, j.b, s.pendulum, diagnostics, how)); continue; }
                if (keep.size() == keep.capacity()) { results[i].push_back(attemptJson(a, j.b, s.pendulum, diagnostics, how)); continue; }
                keep.push_back(std::move(a));
                for (int q = 0; q < 4; ++q) jobs.push_back({split(j.b, q), j.depth + 1, &keep.back()});
            }
        }
    };
    std::vector<std::thread> pool;
    for (std::size_t t = 1; t < threads; ++t) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();
    json::Value::Array leaves;
    for (auto& r : results) for (auto& x : r) leaves.push_back(std::move(x));
    out["cells"] = leaves;
    return out;
}

}  // namespace dynsyslab::workflow
