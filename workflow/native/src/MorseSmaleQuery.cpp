// Analytic query operation "certify_morse_smale": computer-assisted proof that the period map of a driven pendulum is
// Morse-Smale on whole parameter boxes (core/MorseSmaleCertificate.hpp; theory in docs/architecture/MORSE_SMALE_CERTIFICATE.md).
// Sink blocks, cone-and-covering saddle blocks (Newhouse 2004; Zgliczynski & Gidea 2004, J. Differential Equations 202:32),
// fold blocks, and an outer-approximation graph of the absorbing band (Dellnitz & Hohmann 1997, Numer. Math. 75:293; Arai et
// al. 2009, SIAM J. Appl. Dyn. Syst. 8:757) whose only recurrence is at the saddle blocks (Conley 1978).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"certify_morse_smale",
//  "map":{"kind":"pendulum","a":2.25,"kappa":2.25,"omega":1,"phase":0,"gamma":[lo,hi],"beta":[lo,hi],
//         "validated_steps_per_period":48,"max_step_angle":0.8,"slices":4,"taylor_order":14,"half_period":false},
//  "cells":{"theta":32,"omega":4,"max_depth":4}, "blocks":{"sink_radius":0.4,"saddle_radius":0.2,"fold_radius":0.1,
//  "fold_blocks":true}, "census":{"windings":2,"hyperbolic_margin":0.1},
//  "tiling":{"gamma":[lo,hi,n],"beta":[lo,hi,n],"max_depth":2,"threads":1}}
// The pendulum is theta'' + beta theta' + a sin theta = kappa gamma cos(omega t + phase). Without "tiling" the box is
// map.gamma x map.beta. With it each grid cell is tried and a cell not proved is split into four, down to tiling.max_depth;
// the leaves are returned, so a strip that is not proved is visible. At most 2 threads. Returns dynsyslab.morse-smale/v1.
// "half_period":true certifies the half-period map G = S o flow(T/2) instead of P (the drive has u(t + T/2) = -u(t)); each box
// then says "map":"G = S o flow(T/2)", and "morse_smale" is a statement about G alone (no deduction for P is made here).
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <dynsyslab/core/MorseSmaleCertificate.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using numerics::Interval;

namespace {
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

struct Box { Interval gamma, beta; };

Box split(const Box& b, int q) {
    const double gm = b.gamma.mid(), bm = b.beta.mid();
    return {q & 1 ? Interval(gm, b.gamma.hi) : Interval(b.gamma.lo, gm), q & 2 ? Interval(bm, b.beta.hi) : Interval(b.beta.lo, bm)};
}

json::Value blockJson(const c::MorseSmaleBlock& b) {
    json::Value::Object o;
    o["kind"] = b.kind;
    o["center"] = pair(b.center[0], b.center[1]);
    o["frame"] = json::Value::Array{b.frame[0], b.frame[1], b.frame[2], b.frame[3]};
    o["radius"] = pair(b.radius[0], b.radius[1]);
    o["winding"] = double(b.winding);
    o["proved"] = b.proved;
    o["contraction_or_aspect"] = b.contraction;
    if (!b.note.empty()) o["note"] = b.note;
    return o;
}

json::Value resultJson(const c::MorseSmaleBoxResult& r, const Box& box, std::size_t level) {
    json::Value::Object o;
    o["gamma"] = interval(box.gamma);
    o["beta"] = interval(box.beta);
    o["level"] = double(level);
    o["map"] = r.halfPeriod ? "G = S o flow(T/2)" : "P";
    o["morse_smale"] = r.proved;
    o["morse_smale_off_fold_curve"] = r.foldProved;
    o["sinks"] = double(r.sinks);
    o["saddles"] = double(r.saddles);
    o["graph_depth"] = double(r.depth);
    o["cells"] = double(r.cells);
    o["images"] = double(r.images);
    o["band"] = pair(r.omegaLow, r.omegaHigh);
    o["seconds"] = r.seconds;
    if (!r.failure.empty()) o["failure"] = r.failure;
    json::Value::Array blocks;
    for (const auto& b : r.blocks) blocks.push_back(blockJson(b));
    o["blocks"] = blocks;
    return o;
}
}  // namespace

json::Value evaluateMorseSmaleQuery(const json::Value& request) {
    const auto& map = request.at("map");
    if (map.at("kind").string() != "pendulum") throw std::invalid_argument("certify_morse_smale: map.kind must be \"pendulum\"");
    c::MorseSmaleSettings s;
    s.a = map.at("a").number(s.a);
    s.kappa = map.at("kappa").number(s.kappa);
    s.omega = map.at("omega").number(s.omega);
    s.phase = map.at("phase").number(s.phase);
    s.stepsPerPeriod = std::size_t(map.at("validated_steps_per_period").number(double(s.stepsPerPeriod)));
    s.order = std::size_t(map.at("taylor_order").number(double(s.order)));
    s.maxStepAngle = map.at("max_step_angle").number(s.maxStepAngle);
    if (has(map, "half_period")) s.halfPeriod = map.at("half_period").boolean();
    s.slices = int(map.at("slices").number(double(s.slices)));
    if (s.slices < 1) throw std::invalid_argument("certify_morse_smale: map.slices must be at least 1");
    const auto& cells = section(request, "cells");
    s.coarseTheta = int(cells.at("theta").number(s.coarseTheta));
    s.coarseOmega = int(cells.at("omega").number(s.coarseOmega));
    s.maxDepth = int(cells.at("max_depth").number(s.maxDepth));
    const auto& blocks = section(request, "blocks");
    s.sinkRadius = blocks.at("sink_radius").number(s.sinkRadius);
    s.saddleRadius = blocks.at("saddle_radius").number(s.saddleRadius);
    s.foldRadius = blocks.at("fold_radius").number(s.foldRadius);
    if (has(blocks, "fold_blocks")) s.foldBlocks = blocks.at("fold_blocks").boolean();
    const auto& census = section(request, "census");
    s.windings = int(census.at("windings").number(s.windings));
    s.hyperbolicMargin = census.at("hyperbolic_margin").number(s.hyperbolicMargin);

    std::vector<Box> roots;
    std::size_t maxLevel = 0, threads = 1;
    if (has(request, "tiling")) {
        const auto& t = request.at("tiling");
        const auto& gg = t.at("gamma").array();
        const auto& gb = t.at("beta").array();
        const std::size_t ng = std::size_t(gg.at(2).number()), nb = std::size_t(gb.at(2).number());
        auto edge = [](const json::Value::Array& g, std::size_t i, std::size_t n) {
            return g.at(0).number() + (g.at(1).number() - g.at(0).number()) * double(i) / double(n);
        };
        for (std::size_t j = 0; j < nb; ++j)
            for (std::size_t i = 0; i < ng; ++i)
                roots.push_back({Interval(edge(gg, i, ng), edge(gg, i + 1, ng)), Interval(edge(gb, j, nb), edge(gb, j + 1, nb))});
        maxLevel = std::size_t(t.at("max_depth").number(0));
        threads = std::clamp<std::size_t>(std::size_t(t.at("threads").number(1)), 1, 2);
    } else {
        roots.push_back({intervalOf(map.at("gamma")), intervalOf(map.at("beta"))});
    }

    std::vector<json::Value::Array> results(roots.size());
    std::atomic<std::size_t> next{0};
    auto worker = [&]() {
        for (std::size_t i; (i = next++) < roots.size();) {
            std::vector<std::pair<Box, std::size_t>> jobs{{roots[i], 0}};
            while (!jobs.empty()) {
                const auto [box, level] = jobs.back();
                jobs.pop_back();
                c::MorseSmaleBoxResult r;
                try {
                    r = c::certifyMorseSmaleBox(s, box.beta, box.gamma);
                } catch (const std::exception& e) {
                    r.failure = e.what();
                }
                if (r.proved || r.foldProved || level >= maxLevel) { results[i].push_back(resultJson(r, box, level)); continue; }
                for (int q = 0; q < 4; ++q) jobs.push_back({split(box, q), level + 1});
            }
        }
    };
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<std::thread> pool;
    for (std::size_t t = 1; t < threads; ++t) pool.emplace_back(worker);
    worker();
    for (auto& t : pool) t.join();

    json::Value::Array leaves;
    double proved = 0, fold = 0, area = 0;
    for (auto& r : results)
        for (auto& x : r) {
            const double a = (x.at("gamma").array().at(1).number() - x.at("gamma").array().at(0).number()) *
                             (x.at("beta").array().at(1).number() - x.at("beta").array().at(0).number());
            area += a;
            if (x.at("morse_smale").boolean()) proved += a;
            else if (x.at("morse_smale_off_fold_curve").boolean()) fold += a;
            leaves.push_back(std::move(x));
        }
    json::Value::Object out;
    out["schema"] = "dynsyslab.morse-smale/v1";
    out["operation"] = "certify_morse_smale";
    out["theorem"] = s.halfPeriod ? "certified Morse-Smale box theorem for the half-period map G (MORSE_SMALE_CERTIFICATE.md); a statement about G, not P"
                                  : "certified Morse-Smale box theorem; certified fold box theorem (MORSE_SMALE_CERTIFICATE.md)";
    out["boxes"] = leaves;
    out["area"] = area;
    out["area_morse_smale"] = proved;
    out["area_morse_smale_off_fold_curve"] = fold;
    out["seconds"] = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return out;
}

}  // namespace dynsyslab::workflow
