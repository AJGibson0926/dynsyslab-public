// Analytic query operations on the Taylor period map of a driven system (docs/architecture/ORBIT_CENSUS.md). Common fields:
// OrbitCensusCommon.hpp ("system", "angle_components", "taylor_order", "steps_per_period", "parameter", "threads").
//
// "period_map_lyapunov" (PeriodMapStatistics.hpp; Benettin et al. 1980): "starts":[[...],...], "transient":30000, "blocks":20,
//   "block_length":10000, "band_count":{"max_level":8,"per_class":4096,"margin":3,"quantile":0.99} (optional)
//   -> dynsyslab.period-map-lyapunov/v1: per parameter value, the exponent per start with its block standard error, the mean,
//   an error max(half the spread of the starts, rms block error), ln|det DP| per period, the second exponent and the Kaplan-Yorke
//   dimension (planar maps), and the band count.
// "attractor_census" (AttractorCensus.hpp): "starts" or "random_starts", "census":{settle,max_period,close_return,
//   chaotic_samples}, "grid":{"low":[..],"high":[..],"counts":[nx,ny]} (optional: entry times and basin labels on a grid),
//   "entry":{radius,max_periods,hold} -> dynsyslab.attractor-census/v1 with the attractors, basin fractions, entry-time survival
//   and escape rate (Kantz & Grassberger 1985).
// "basin_uncertainty": the census, then "samples", "shifts", "component", "low", "high", "seed" -> f(eps) and the uncertainty
//   exponent alpha with its standard error (Grebogi, McDonald, Ott & Yorke 1983).
// "periodic_orbit_census" (PeriodicOrbitCensus.hpp): "max_period", "low", "high", "grid", "grid_samples", "transient_starts",
//   "close_return", "dedupe", "continuation":true, "include_orbits":false -> per parameter value N_p, saddles, N(P^n) and
//   ln N(P^n) / n (Bowen 1971). Continuation seeds each value with the orbits of the previous one.
// "window_order": "start", "settle":3000, "max_period":64, "u_max_period":6 -> the attracting period at each value, the windows,
//   the logistic U-sequence and whether the windows follow it (Metropolis, Stein & Stein 1973).
// "stable_windows" (StableWindows.hpp): "parameter":{"name","range":[first,last]}, "low", "high", "max_period":6, "census_values":5,
//   "seeds":24, "narrowest", "max_periods" -> every attracting cycle found in the range, by Newton's method and continuation
//   (Keller 1977): its period, where it is born (in a fold or not) and stops attracting, and a state on it, however small its basin.
// Numerical evidence, not certificates.
#include "OrbitCensusCommon.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/PeriodMapStatistics.hpp>
#include <dynsyslab/core/PeriodicOrbitCensus.hpp>
#include <dynsyslab/core/StableWindows.hpp>

#include <algorithm>
#include <cmath>
#include <thread>

namespace dynsyslab::workflow {
using namespace census;

namespace {
json::Value complexArray(const std::vector<std::complex<double>>& v) {
    json::Value::Array a;
    for (const auto& z : v) a.push_back(json::Value::Array{json::Value(z.real()), json::Value(z.imag())});
    return a;
}
c::CensusOptions censusOptions(const json::Value& r) {
    c::CensusOptions o;
    const auto& q = r.at("census");
    if (q.isNull()) return o;
    o.settle = count(q, "settle", double(o.settle));
    o.maxPeriod = count(q, "max_period", double(o.maxPeriod), 4096);
    o.closeReturn = q.at("close_return").number(o.closeReturn);
    o.chaoticSamples = count(q, "chaotic_samples", double(o.chaoticSamples));
    o.chaoticMerge = q.at("chaotic_merge").number(o.chaoticMerge);
    return o;
}
c::EntryOptions entryOptions(const json::Value& r) {
    c::EntryOptions o;
    const auto& e = r.at("entry");
    if (!e.isNull()) {
        o.radius = e.at("radius").number(o.radius);
        o.maxPeriods = count(e, "max_periods", double(o.maxPeriods));
        o.hold = count(e, "hold", double(o.hold));
    }
    o.threads = threads(r);
    return o;
}
json::Value attractorsJson(const std::vector<c::Attractor>& atts) {
    json::Value::Array a;
    for (const auto& t : atts) {
        json::Value::Object o{{"kind", t.kind}};
        if (t.kind == "periodic") {
            o["period"] = double(t.period);
            o["points"] = arrays(t.points);
            o["multipliers"] = complexArray(t.multipliers);
            o["largest_multiplier"] = t.largestMultiplier;
        } else {
            std::vector<double> mean(t.points.front().size(), 0.0);
            for (const auto& p : t.points) for (std::size_t i = 0; i < p.size(); ++i) mean[i] += p[i] / double(t.points.size());
            o["mean"] = array(mean);
            o["samples"] = double(t.points.size());
            o["first_points"] = arrays({t.points.begin(), t.points.begin() + std::ptrdiff_t(std::min<std::size_t>(16, t.points.size()))});
        }
        a.push_back(std::move(o));
    }
    return a;
}

json::Value lyapunovQuery(const json::Value& r) {
    const auto line = parameterLine(r);
    const auto starts = states(r.at("starts"));
    if (starts.empty()) throw std::invalid_argument("period_map_lyapunov: starts must list at least one state");
    c::PeriodMapLyapunovOptions o;
    o.transient = count(r, "transient", 30000);
    o.blocks = count(r, "blocks", 20);
    o.blockLength = count(r, "block_length", 10000);
    const bool bands = !r.at("band_count").isNull();
    c::BandCountOptions bo;
    if (bands) {
        const auto& b = r.at("band_count");
        bo.maxLevel = count(b, "max_level", double(bo.maxLevel), 20);
        bo.perClass = count(b, "per_class", double(bo.perClass));
        bo.margin = b.at("margin").number(bo.margin);
        bo.quantile = b.at("quantile").number(bo.quantile);
    }
    // One job per (value, start); maps are built serially, then run on the threads.
    struct Job { std::size_t value, start; std::unique_ptr<c::TaylorPeriodMap> map; c::PeriodMapLyapunov result; c::BandCount bands; std::string error; };
    std::vector<Job> jobs;
    for (std::size_t v = 0; v < line.values.size(); ++v)
        for (std::size_t s = 0; s < starts.size(); ++s) jobs.push_back({v, s, forcedSystem(r, line.name, line.values[v]).map(), {}, {}, {}});
    const std::size_t nthreads = std::min(threads(r), jobs.size());
    auto work = [&](std::size_t t) {
        for (std::size_t j = t; j < jobs.size(); j += nthreads) {
            try {
                jobs[j].result = c::periodMapLyapunov(*jobs[j].map, starts[jobs[j].start], o);
                if (bands) jobs[j].bands = c::periodMapBandCount(*jobs[j].map, jobs[j].result.finalState, 0, bo);
            } catch (const std::exception& e) { jobs[j].error = e.what(); }
        }
    };
    if (nthreads <= 1) work(0);
    else { std::vector<std::thread> pool; for (std::size_t t = 0; t < nthreads; ++t) pool.emplace_back(work, t); for (auto& th : pool) th.join(); }
    json::Value::Array rows;
    for (std::size_t v = 0; v < line.values.size(); ++v) {
        json::Value::Array runs;
        double sum = 0, se2 = 0, lo = 1e300, hi = -1e300, logDet = 0;
        std::size_t ok = 0;
        for (const auto& j : jobs) {
            if (j.value != v) continue;
            json::Value::Object run{{"start", array(starts[j.start])}};
            if (!j.error.empty()) { run["error"] = j.error; runs.push_back(std::move(run)); continue; }
            const auto& res = j.result;
            run["exponent"] = res.exponent;
            run["standard_error"] = res.standardError;
            run["log_determinant"] = res.logDeterminant;
            run["final_state"] = array(res.finalState);
            run["block_means"] = array(res.blockMeans);
            if (bands) {
                json::Value::Array levels;
                for (const auto& l : j.bands.levels)
                    levels.push_back(json::Value::Object{{"level", double(l.level)}, {"per_class", double(l.perClass)},
                                                         {"ratio", l.ratio}, {"separated", l.separated}});
                run["bands"] = double(j.bands.bands);
                run["band_levels"] = levels;
            }
            runs.push_back(std::move(run));
            sum += res.exponent; se2 += res.standardError * res.standardError; logDet += res.logDeterminant;
            lo = std::min(lo, res.exponent); hi = std::max(hi, res.exponent); ++ok;
        }
        json::Value::Object row{{"parameter", line.values[v]}, {"runs", runs}};
        if (ok) {
            const double mean = sum / double(ok), det = logDet / double(ok);
            row["exponent"] = mean;
            row["error"] = std::max(0.5 * (hi - lo), std::sqrt(se2 / double(ok)));
            row["log_determinant"] = det;
            if (starts.front().size() == 2) {
                const double second = det - mean;
                row["second_exponent"] = second;
                if (mean > 0 && second < 0) row["kaplan_yorke_dimension"] = 1 + mean / std::abs(second);
            }
        }
        rows.push_back(std::move(row));
    }
    return json::Value::Object{{"schema", "dynsyslab.period-map-lyapunov/v1"}, {"parameter_name", line.name},
        {"periods", double(o.blocks * o.blockLength)}, {"transient", double(o.transient)}, {"rows", rows},
        {"note", "numerical evidence (Taylor period map, renormalized tangent vector), not a certificate"}};
}

json::Value censusQuery(const json::Value& r, bool uncertainty) {
    const auto line = parameterLine(r);
    const auto starts = startStates(r, 7, 60);
    json::Value::Array rows;
    for (const double value : line.values) {
        const auto fs = forcedSystem(r, line.name, value);
        const auto map = fs.map();
        const auto atts = c::attractorCensus(*map, starts, censusOptions(r));
        json::Value::Object row{{"parameter", value}, {"attractors", attractorsJson(atts)}};
        const auto entry = entryOptions(r);
        if (!uncertainty && !r.at("grid").isNull()) {
            const auto& g = r.at("grid");
            const auto low = numbers(g.at("low")), high = numbers(g.at("high"));
            const auto counts = numbers(g.at("counts"));
            if (low.size() != 2 || high.size() != 2 || counts.size() != 2) throw std::invalid_argument("attractor_census: grid is planar");
            std::vector<std::vector<double>> pts;
            for (std::size_t j = 0; j < std::size_t(counts[1]); ++j)
                for (std::size_t i = 0; i < std::size_t(counts[0]); ++i)
                    pts.push_back({low[0] + (high[0] - low[0]) * double(i) / counts[0],
                                   low[1] + (high[1] - low[1]) * (counts[1] > 1 ? double(j) / (counts[1] - 1) : 0.5)});
            const auto e = c::attractorEntryTimes(*map, atts, pts, entry);
            const auto esc = c::escapeRate(e.time);
            json::Value::Array labels, times, fractions, survival;
            for (std::size_t i = 0; i < pts.size(); ++i) { labels.emplace_back(double(e.label[i])); times.emplace_back(double(e.time[i])); }
            for (std::size_t a = 0; a < atts.size(); ++a)
                fractions.emplace_back(double(std::count(e.label.begin(), e.label.end(), int(a))) / double(pts.size()));
            const std::size_t stride = std::max<std::size_t>(1, esc.survival.size() / 60);
            for (std::size_t k = 0; k < esc.survival.size(); k += stride)
                survival.push_back(json::Value::Array{json::Value(double(k)), json::Value(esc.survival[k])});
            row["labels"] = labels;
            row["entry_times"] = times;
            row["basin_fractions"] = fractions;
            row["unresolved_fraction"] = double(esc.unresolved) / double(pts.size());
            row["entry_mean"] = esc.mean;
            row["entry_max"] = esc.maximum;
            row["survival"] = survival;
            row["escape_rate"] = esc.kappa ? json::Value(*esc.kappa) : json::Value();
        }
        if (uncertainty) {
            c::UncertaintyOptions u;
            u.samples = count(r, "samples", double(u.samples));
            u.shifts = numbers(r.at("shifts"));
            u.component = count(r, "component", 0);
            u.low = numbers(r.at("low"));
            u.high = numbers(r.at("high"));
            u.seed = std::uint64_t(r.at("seed").number(jobDefault("orbit-census.seed")));
            u.minCount = count(r, "min_count", double(u.minCount));
            u.entry = entry;
            if (atts.size() < 2) { row["note"] = "one attractor: no basin boundary"; rows.push_back(std::move(row)); continue; }
            const auto res = c::basinUncertainty(*map, atts, u);
            json::Value::Array unc;
            for (const auto n : res.uncertain) unc.emplace_back(double(n));
            row["shifts"] = array(res.shifts);
            row["uncertain"] = unc;
            row["fractions"] = array(res.fractions);
            row["exponent"] = res.exponent ? json::Value(*res.exponent) : json::Value();
            row["standard_error"] = res.standardError ? json::Value(*res.standardError) : json::Value();
            row["points_used"] = double(res.pointsUsed);
        }
        rows.push_back(std::move(row));
    }
    return json::Value::Object{{"schema", uncertainty ? "dynsyslab.basin-uncertainty/v1" : "dynsyslab.attractor-census/v1"},
        {"parameter_name", line.name}, {"rows", rows}, {"note", "numerical evidence, not a certificate"}};
}

json::Value orbitCensusQuery(const json::Value& r) {
    const auto line = parameterLine(r);
    c::OrbitCensusOptions o;
    o.maxPeriod = count(r, "max_period", double(o.maxPeriod), 64);
    o.low = numbers(r.at("low"));
    o.high = numbers(r.at("high"));
    o.grid = count(r, "grid", double(o.grid), 4096);
    o.gridSamples = count(r, "grid_samples", 0);
    o.transientStarts = count(r, "transient_starts", double(o.transientStarts));
    o.transientLength = count(r, "transient_length", double(o.transientLength));
    o.closeReturn = r.at("close_return").number(o.closeReturn);
    o.dedupe = r.at("dedupe").number(o.dedupe);
    o.seed = std::uint64_t(r.at("seed").number(1));
    o.threads = threads(r);
    const bool continuation = r.at("continuation").boolean(true), withOrbits = r.at("include_orbits").boolean(false);
    std::vector<std::vector<double>> previous;
    json::Value::Array rows;
    for (const double value : line.values) {
        const auto map = forcedSystem(r, line.name, value).map();
        const auto res = c::periodicOrbitCensus(*map, o, continuation ? previous : std::vector<std::vector<double>>{});
        previous.clear();
        for (const auto& orb : res.orbits) previous.insert(previous.end(), orb.points.begin(), orb.points.end());
        const auto counts = [](const std::vector<std::size_t>& v) { json::Value::Array a; for (const auto x : v) a.emplace_back(double(x)); return json::Value(a); };
        json::Value::Object row{{"parameter", value}, {"prime_orbits", counts(res.prime)}, {"saddle_orbits", counts(res.saddles)},
            {"fixed_points", counts(res.fixedPoints)}, {"entropy_estimate", array(res.entropyEstimate)}, {"seeds", double(res.seeds)}};
        if (withOrbits) {
            json::Value::Array orbs;
            for (const auto& orb : res.orbits)
                orbs.push_back(json::Value::Object{{"period", double(orb.period)}, {"point", array(orb.points[0])},
                                                   {"largest_multiplier", orb.largestMultiplier}});
            row["orbits"] = orbs;
        }
        rows.push_back(std::move(row));
    }
    return json::Value::Object{{"schema", "dynsyslab.periodic-orbit-census/v1"}, {"parameter_name", line.name}, {"rows", rows},
        {"note", "numerical lower bounds: seeds can miss orbits; ln N(P^n)/n is a crude entropy estimate (Bowen 1971)"}};
}

json::Value windowOrderQuery(const json::Value& r) {
    const auto line = parameterLine(r);
    auto x = numbers(r.at("start"));
    const auto settle = count(r, "settle", 3000), maxPeriod = count(r, "max_period", 64, 4096);
    const auto uMax = count(r, "u_max_period", 6, 12);
    std::vector<std::size_t> periods;
    json::Value::Array rows;
    for (const double value : line.values) {
        const auto map = forcedSystem(r, line.name, value).map();
        if (x.size() != map->dimension()) throw std::invalid_argument("window_order: start state dimension");
        std::size_t period = 0;
        try {
            map->advance(x.data(), settle);
            const auto rec = c::periodMapOrbit(*map, x, 0, 4 * maxPeriod + 4);
            const std::size_t n = x.size(), m = rec.size() / n;
            for (std::size_t p = 1; p <= maxPeriod && !period; ++p) {
                double worst = 0;
                for (std::size_t i = 0; i + p < m; ++i)
                    for (std::size_t c = 0; c < n; ++c) {
                        double d = rec[(i + p) * n + c] - rec[i * n + c];
                        for (const auto a : map->settings().angles) if (a == c) d = std::remainder(d, 2 * 3.141592653589793);
                        worst = std::max(worst, std::abs(d));
                    }
                if (worst < 1e-6) period = p;
            }
            x.assign(rec.end() - std::ptrdiff_t(n), rec.end());
        } catch (const std::runtime_error&) {
        }
        periods.push_back(period);
        rows.push_back(json::Value::Object{{"parameter", value}, {"period", double(period)}});
    }
    const auto windows = c::windowsFromPeriods(line.values, periods);
    const auto u = c::logisticUSequence(uMax);
    json::Value::Array w, us;
    for (const auto& win : windows)
        if (win.period) w.push_back(json::Value::Object{{"period", double(win.period)}, {"from", win.from}, {"to", win.to}});
    for (const auto& win : u) us.push_back(json::Value::Object{{"period", double(win.period)}, {"r", win.from}});
    return json::Value::Object{{"schema", "dynsyslab.window-order/v1"}, {"parameter_name", line.name}, {"rows", rows},
        {"windows", w}, {"logistic_u_sequence", us}, {"follows_u_sequence", c::followsUSequence(windows, u, uMax)},
        {"note", "numerical: windows narrower than the parameter step are missed"}};
}

json::Value stableWindowsQuery(const json::Value& r) {
    const auto name = r.at("parameter").at("name").string("amplitude");
    const auto range = numbers(r.at("parameter").at("range"));
    if (range.size() != 2 || !(range[0] < range[1])) throw std::invalid_argument("stable_windows needs parameter.range: [first, last]");
    c::StableWindowOptions o;
    o.low = numbers(r.at("low"));
    o.high = numbers(r.at("high"));
    o.maxPeriod = count(r, "max_period", double(o.maxPeriod), 64);
    o.values = count(r, "census_values", double(o.values), 1000);
    o.seeds = count(r, "seeds", double(o.seeds), 4096);
    o.maxPeriods = count(r, "max_periods", double(o.maxPeriods));
    o.narrowest = r.at("narrowest").number(o.narrowest);
    o.threads = threads(r);
    const auto first = forcedSystem(r, name, range[0]);
    if (o.low.size() != first.system->descriptor().stateDimension || o.high.size() != o.low.size())
        throw std::invalid_argument("stable_windows needs low and high, a box of states with one number per component");
    if (!c::supportsTaylorPeriodMap(*first.system)) throw std::invalid_argument("stable_windows: this system has no Taylor period map");
    c::StroboscopicSettings map;
    map.angles = first.settings.angles;
    const auto found = c::stableWindows([&](double value) {
        auto member = first;                       // the amplitude alone: the same system, built once
        if (name == "amplitude") member.driver.amplitude = value;
        else member = forcedSystem(r, name, value);
        return std::pair<std::shared_ptr<const c::ODESystem>, c::SinusoidalDriver>{member.system, member.driver};
    }, map, range[0], range[1], o);
    json::Value::Array rows;
    for (const auto& w : found.windows)
        rows.push_back(json::Value::Object{{"period", double(w.period)}, {"birth", w.birth}, {"end", w.end}, {"born_in_fold", w.fold},
            {"birth_inside", w.birthInside}, {"end_inside", w.endInside}, {"last_expected", w.lastExpected()},
            {"start_parameter", w.startParameter}, {"cycle", arrays(w.start)}});
    return json::Value::Object{{"schema", "dynsyslab.stable-windows/v1"}, {"parameter_name", name}, {"range", array(range)}, {"windows", rows},
        {"cycles", double(found.cycles)}, {"curves", double(found.curves)},
        {"note", "numerical: a cycle that exists only between two census values is missed; raise census_values to look closer"}};
}
}  // namespace

json::Value evaluateMergeStatisticsQuery(const json::Value& request);   // MergeStatisticsQuery.cpp

json::Value evaluateOrbitCensusQuery(const json::Value& request) {
    const auto op = request.at("operation").string();
    if (op == "period_map_lyapunov") return lyapunovQuery(request);
    if (op == "attractor_census") return censusQuery(request, false);
    if (op == "basin_uncertainty") return censusQuery(request, true);
    if (op == "periodic_orbit_census") return orbitCensusQuery(request);
    if (op == "window_order") return windowOrderQuery(request);
    if (op == "stable_windows") return stableWindowsQuery(request);
    return evaluateMergeStatisticsQuery(request);
}

}  // namespace dynsyslab::workflow
