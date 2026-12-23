// Analytic query operations about merges and crises on the Taylor period map (docs/architecture/ORBIT_CENSUS.md); common
// fields in OrbitCensusCommon.hpp.
//
// "band_merge_lyapunov" (BandMergeLyapunov.hpp): "flips":[a_1,...] or "cascade":<dynsyslab.flip-cascade/v1 report>,
//   "levels":3, "start":[...], "before":0.3, "settle":4000, "tangency":{"segment","samples","max_images",
//   "continuation_steps"}, "lyapunov":{"transient","blocks","block_length","starts"} ({"skip":true} for none),
//   "band_check":{"offset","per_class","margin","quantile","max_level"}, "statistical":false, "saddle_points":8,
//   "acceptance":1e-5
//   -> dynsyslab.band-merge-lyapunov/v1: per level the merge as a homoclinic tangency (Grebogi, Ott & Yorke 1983), the
//   exponent there and 2^k Lambda, the band counts on both sides, and the ratios of successive merges.
// "crisis_lifetimes" (AttractorCensus.hpp): "parameter":{"name"}, "inside":p_in (a chaotic attractor), "outside":p_out,
//   "chaotic_start":[...], "survive_periods":200000, "bisection_steps":26, "distances":[...], "seeds":400, census and entry
//   options -> the crisis bracket and the mean transient lifetime at each distance past it with the log-log slope chi
//   (Grebogi, Ott & Yorke 1983; Grebogi, Ott, Romeiras & Yorke 1987).
// "slip_rates" (PeriodMapStatistics.hpp): "parameter", "start", "settle":3000, "keep":200000, "calibration":p_below or
//   "threshold":{"component","value"}, "persist":4, "max_lag":2000, "observable":0 -> per value the phase slips past a two-band
//   merge, their rate, and |lambda| from the alternating autocorrelation (koopman-renormalization THEORY section F).
#include "OrbitCensusCommon.hpp"

#include <dynsyslab/core/BandMergeLyapunov.hpp>

#include <algorithm>
#include <cmath>

namespace dynsyslab::workflow {
using namespace census;

namespace {
json::Value bandMergeQuery(const json::Value& r) {
    c::BandMergeLevelOptions o;
    o.flips = numbers(r.at("flips"));
    if (o.flips.empty() && !r.at("cascade").isNull())
        for (const auto& f : r.at("cascade").at("flips").array()) o.flips.push_back(f.at("amplitude").number());
    o.levels = count(r, "levels", 3, 20);
    o.start = numbers(r.at("start"));
    o.before = r.at("before").number(o.before);
    o.settle = count(r, "settle", double(o.settle));
    const auto& t = r.at("tangency");
    if (!t.isNull()) {
        o.tangency.segment = t.at("segment").number(o.tangency.segment);
        o.tangency.samples = count(t, "samples", double(o.tangency.samples));
        o.tangency.maxImages = count(t, "max_images", double(o.tangency.maxImages));
        o.tangency.continuationSteps = count(t, "continuation_steps", double(o.tangency.continuationSteps));
        o.tangency.tolerance = t.at("tolerance").number(o.tangency.tolerance);
    }
    const auto& l = r.at("lyapunov");
    o.lyapunov = l.isNull() || !l.at("skip").boolean(false);
    if (!l.isNull()) {
        o.lyapunovOptions.transient = count(l, "transient", double(o.lyapunovOptions.transient));
        o.lyapunovOptions.blocks = count(l, "blocks", double(o.lyapunovOptions.blocks));
        o.lyapunovOptions.blockLength = count(l, "block_length", double(o.lyapunovOptions.blockLength));
        o.lyapunovStarts = states(l.at("starts"));
    }
    const auto& b = r.at("band_check");
    o.bandCheck = !b.isNull();
    o.statistical = r.at("statistical").boolean(false);
    if (!b.isNull()) {
        o.checkOffset = b.at("offset").number(o.checkOffset);
        o.bandOptions.perClass = count(b, "per_class", double(o.bandOptions.perClass));
        o.bandOptions.margin = b.at("margin").number(o.bandOptions.margin);
        o.bandOptions.quantile = b.at("quantile").number(o.bandOptions.quantile);
        o.bandOptions.maxLevel = count(b, "max_level", double(o.levels + 1), 20);
    }
    o.bisectionSteps = count(r, "bisection_steps", double(o.bisectionSteps), 60);
    o.saddlePoints = count(r, "saddle_points", double(o.saddlePoints), 4096);
    o.acceptance = r.at("acceptance").number(o.acceptance);
    auto fs = forcedSystem(r);
    auto map = fs.map();
    const auto res = c::bandMergeLevels(*map, o);
    json::Value::Array rows;
    for (const auto& v : res.levels) {
        json::Value::Object row{{"level", double(v.level)}, {"saddle_period", double(v.saddlePeriod)}, {"predicted", v.predicted},
                                {"theorem_t_prediction", v.theoremPrediction}};
        if (!v.error.empty()) { row["error"] = v.error; rows.push_back(std::move(row)); continue; }
        row["merge"] = v.merge;
        row["distance"] = v.merge - res.accumulation;
        row["refinement"] = v.refinement;
        row["candidates"] = double(v.candidates);
        row["flip_merge_ratio"] = v.flipMergeRatio;
        if (v.rho != 0) row["rho"] = v.rho;
        row["saddle"] = array(v.saddle);
        row["unstable_multiplier"] = v.unstable;
        row["stable_multiplier"] = v.stable;
        if (o.lyapunov) {
            row["lyapunov"] = array(v.lyapunov);
            row["standard_error"] = array(v.standardError);
            row["scaled_lyapunov"] = v.scaledLyapunov;
        }
        if (o.bandCheck) { row["bands_below"] = double(v.bandsBelow); row["bands_above"] = double(v.bandsAbove); }
        if (o.statistical) row["statistical_bracket"] = array({v.statisticalLow, v.statisticalHigh});
        rows.push_back(std::move(row));
    }
    return json::Value::Object{{"schema", "dynsyslab.band-merge-lyapunov/v1"}, {"accumulation", res.accumulation},
        {"levels", rows}, {"merge_ratios", array(res.mergeRatios)},
        {"note", "numerical evidence: merges as homoclinic tangencies on the Taylor period map, not a certificate"}};
}

json::Value crisisQuery(const json::Value& r) {
    const auto name = r.at("parameter").at("name").string("amplitude");
    double inside = r.at("inside").number(), outside = r.at("outside").number();
    const double sign = outside > inside ? 1.0 : -1.0;
    const auto seed = numbers(r.at("chaotic_start"));
    const auto survive = count(r, "survive_periods", 200000);
    // The chaotic attractor survives at p when 20 blocks of its exponent are all positive (crisis2.py).
    const auto survives = [&](double p) {
        const auto map = forcedSystem(r, name, p).map();
        try {
            const auto run = c::periodMapLyapunov(*map, seed, {0, 20, std::max<std::size_t>(1, survive / 20), 0});
            for (const double b : run.blockMeans) if (!(b > 0)) return false;
            return true;
        } catch (const std::runtime_error&) { return false; }
    };
    for (std::size_t i = 0, n = count(r, "bisection_steps", 26, 200); i < n; ++i) {
        const double mid = 0.5 * (inside + outside);
        if (survives(mid)) inside = mid; else outside = mid;
    }
    const double crisis = 0.5 * (inside + outside);
    // Points of the chaotic attractor just inside: the seeds of the transients.
    const auto ghostMap = forcedSystem(r, name, inside).map();
    const auto ghost = c::periodMapOrbit(*ghostMap, seed, 2000, 4000);
    const std::size_t dim = seed.size(), nseeds = count(r, "seeds", 400, 4000);
    std::vector<std::vector<double>> seeds;
    for (std::size_t i = 0; i < nseeds; ++i) {
        const std::size_t k = (i * 4000) / nseeds;
        seeds.emplace_back(ghost.begin() + std::ptrdiff_t(k * dim), ghost.begin() + std::ptrdiff_t((k + 1) * dim));
    }
    const auto starts = startStates(r, 3, 30);
    c::CensusOptions co;
    c::EntryOptions eo;
    eo.maxPeriods = count(r, "max_periods", 1000000);
    eo.threads = threads(r);
    json::Value::Array rows;
    double sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
    for (const double d : numbers(r.at("distances"))) {
        const double p = outside + sign * d;
        const auto map = forcedSystem(r, name, p).map();
        auto atts = c::attractorCensus(*map, starts, co);
        atts.erase(std::remove_if(atts.begin(), atts.end(), [](const c::Attractor& a) { return a.kind != "periodic"; }), atts.end());
        json::Value::Object row{{"parameter", p}, {"distance", std::abs(p - crisis)}};
        if (atts.empty()) { row["error"] = "no periodic attractor"; rows.push_back(std::move(row)); continue; }
        const auto life = c::transientLifetimes(c::attractorEntryTimes(*map, atts, seeds, eo));
        row["mean"] = life.mean; row["median"] = life.median; row["standard_error"] = life.standardError;
        row["finished"] = double(life.finished); row["unfinished"] = double(life.unfinished);
        rows.push_back(std::move(row));
        if (life.finished && life.mean > 0) {
            const double x = std::log(std::abs(p - crisis)), y = std::log(life.mean);
            sx += x; sy += y; sxx += x * x; sxy += x * y; m += 1;
        }
    }
    json::Value::Object out{{"schema", "dynsyslab.crisis-lifetimes/v1"}, {"parameter_name", name}, {"crisis", crisis},
        {"bracket", array({std::min(inside, outside), std::max(inside, outside)})}, {"lifetimes", rows},
        {"note", "numerical evidence, not a certificate"}};
    if (m >= 3) out["exponent"] = -(m * sxy - sx * sy) / (m * sxx - sx * sx);
    return out;
}

json::Value slipQuery(const json::Value& r) {
    const auto line = parameterLine(r);
    const auto start = numbers(r.at("start"));
    const auto settle = count(r, "settle", 3000), keep = count(r, "keep", 200000), persist = count(r, "persist", 4);
    const auto maxLag = count(r, "max_lag", 2000), observable = count(r, "observable", 0);
    c::BandThreshold threshold;
    if (!r.at("threshold").isNull()) {
        threshold.component = count(r.at("threshold"), "component", 0);
        threshold.threshold = r.at("threshold").at("value").number();
    } else {
        const auto map = forcedSystem(r, line.name, r.at("calibration").number()).map();
        threshold = c::calibrateBandThreshold(c::periodMapOrbit(*map, start, settle, 20000), start.size());
        if (!(threshold.gap > 0)) throw std::invalid_argument("slip_rates: the calibration record has no two separated bands");
    }
    json::Value::Array rows;
    for (const double value : line.values) {
        const auto map = forcedSystem(r, line.name, value).map();
        const auto rec = c::periodMapOrbit(*map, start, settle, keep);
        const std::size_t n = start.size();
        std::vector<int> labels(keep);
        std::vector<double> obs(keep);
        for (std::size_t i = 0; i < keep; ++i) { labels[i] = rec[i * n + threshold.component] > threshold.threshold; obs[i] = rec[i * n + observable]; }
        const auto slips = c::phaseSlips(labels, persist);
        json::Value::Object row{{"parameter", value}, {"returns", double(slips.returns)}, {"slips", double(slips.slips)},
            {"rate", slips.rate}, {"balance", slips.balance},
            {"first_slip", slips.firstSlip ? json::Value(double(*slips.firstSlip)) : json::Value()}};
        try {
            const auto alt = c::alternatingCorrelationDecay(obs, maxLag);
            row["alternating_modulus"] = alt.modulus;
            row["fit_window"] = array({double(alt.first), double(alt.last)});
        } catch (const std::invalid_argument&) {}
        rows.push_back(std::move(row));
    }
    return json::Value::Object{{"schema", "dynsyslab.slip-rates/v1"}, {"parameter_name", line.name},
        {"threshold", json::Value::Object{{"component", double(threshold.component)}, {"value", threshold.threshold}, {"gap", threshold.gap}}},
        {"rows", rows}, {"note", "numerical evidence; 1 - |lambda| = 2 rate for a two-state chain"}};
}
}  // namespace

json::Value evaluateMergeStatisticsQuery(const json::Value& request) {
    const auto op = request.at("operation").string();
    if (op == "band_merge_lyapunov") return bandMergeQuery(request);
    if (op == "crisis_lifetimes") return crisisQuery(request);
    if (op == "slip_rates") return slipQuery(request);
    throw std::invalid_argument("unknown period-map statistics operation " + op);
}

}  // namespace dynsyslab::workflow
