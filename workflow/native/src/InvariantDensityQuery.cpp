// Analytic query operation "invariant_density" of a one-dimensional map (core/IntervalErgodicTheory.hpp;
// docs/architecture/ERGODIC_THEORY.md): the invariant density by Ulam's method and by an orbit histogram, against the exact
// density when it is known; the leading spectrum of the transfer operator; Lyapunov exponents from the orbit, the density
// and the exact value, with the Pesin check against the metric entropy; topological entropy; decay of correlations; and
// return times to a set with Kac's lemma.
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"invariant_density",
//  "map":{"name":"logistic_map","parameters":{"r":4}}, "bins":400, "samples_per_bin":64, "start":0.2,
//  "transient":1000, "orbit_iterates":1000000, "spectrum_bins":200, "eigenvalues":12, "correlation_lags":40,
//  "observable":"x" | "cos" (cos 2 pi x on the domain), "return_set":[a, b] (default: the middle tenth), "block":14,
//  "lap_iterates":30}
// -> dynsyslab.invariant-density/v1
#include "IntervalMapQueryCommon.hpp"

#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <algorithm>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;
using namespace detail;

json::Value evaluateInvariantDensityQuery(const json::Value& request) {
    const std::string op = "invariant_density";
    const auto map = intervalMapFrom(request, op);
    const auto facts = map.facts();
    const auto bins = std::max<std::size_t>(8, countFrom(request, "bins", 400, 20000));
    const auto ulam = c::ulamOperator(map, bins, std::max<std::size_t>(1, countFrom(request, "samples_per_bin", 64, 4096)));
    const auto density = c::ulamDensity(ulam);
    const double start = startFrom(request, map);
    const auto points = c::intervalMapPoints(map, start, countFrom(request, "transient", 1000, 1e8),
                                             std::max<std::size_t>(100, countFrom(request, "orbit_iterates", 1e6, 5e7)));
    std::vector<double> orbit;
    orbit.reserve(points.size());
    for (const auto& p : points) orbit.push_back(p.x);
    const auto histogram = c::orbitHistogram(ulam, orbit);

    json::Value::Object out{{"schema", "dynsyslab.invariant-density/v1"}, {"map", mapDescription(map)},
                            {"graph", mapGraph(map)}, {"centres", numberArray(density.centres)},
                            {"ulam_density", numberArray(density.density)}, {"histogram", numberArray(histogram)},
                            {"ulam_iterations", double(density.iterations)}, {"ulam_residual", density.residual},
                            {"orbit_iterates", double(orbit.size())}};
    std::optional<double> setMeasure;
    const auto& set = request.at("return_set").array();
    const double span = map.upper() - map.lower();
    const double a = set.size() == 2 ? set[0].number() : map.lower() + 0.45 * span;
    const double b = set.size() == 2 ? set[1].number() : map.lower() + 0.55 * span;
    if (facts.density) {
        std::vector<double> exact;
        for (const double x : density.centres) exact.push_back(facts.density(x));
        out["exact_density"] = numberArray(exact);
        out["ulam_l1_error"] = c::densityL1Error(ulam, density.density, facts.density);
        out["histogram_l1_error"] = c::densityL1Error(ulam, histogram, facts.density);
        double mass = 0;   // mu([a, b)) from the exact density, by the midpoint rule on 4000 points
        for (int k = 0; k < 4000; ++k) mass += facts.density(a + (b - a) * (k + 0.5) / 4000.0) * (b - a) / 4000.0;
        setMeasure = mass;
    } else {   // from the Ulam density: an estimate independent of the orbit
        const double width = span / double(bins);
        double mass = 0;
        for (std::size_t j = 0; j < bins; ++j) {
            const double lo = map.lower() + double(j) * width, hi = lo + width;
            mass += density.density[j] * std::max(0.0, std::min(hi, b) - std::max(lo, a));
        }
        setMeasure = mass;
    }

    // Lyapunov exponents and the Pesin check (h_mu = lambda for an absolutely continuous invariant measure; h_mu <= lambda).
    const auto lyapunov = c::lyapunovExponent(map, points);
    const auto blocks = c::blockEntropy(map, orbit, countFrom(request, "block", 14, 40));
    json::Value::Object entropy{{"metric_block", blocks.entropy}, {"block_entropies", numberArray(blocks.blockEntropies)},
                                {"block_rates", numberArray(blocks.rates)}, {"exact_topological", numberOrNull(facts.topologicalEntropy)}};
    if (map.turningPoint()) {
        const auto k = c::kneading(map);
        entropy["kneading"] = k.entropy;
        entropy["kneading_itinerary"] = k.itinerary.substr(0, 64);
    }
    if (map.finitelyManyLaps()) {
        const auto laps = c::lapCounts(map, countFrom(request, "lap_iterates", 30, 60), 200000);
        entropy["laps"] = laps.entropy;
        entropy["lap_counts"] = numberArray(laps.laps);
        entropy["lap_ratios"] = numberArray(laps.ratios);
    }
    out["entropy"] = json::Value(std::move(entropy));
    const double densityLyapunov = c::densityLyapunov(ulam, density);
    out["lyapunov"] = json::Value::Object{
        {"orbit", birkhoffJson(lyapunov)}, {"density", densityLyapunov}, {"exact", numberOrNull(facts.lyapunov)},
        {"pesin_gap", lyapunov.mean - blocks.entropy},   // lambda - h_mu: 0 for an acim, positive otherwise (Ruelle)
        {"pesin_consistent", blocks.entropy <= lyapunov.mean + 3 * lyapunov.standardError + 0.02}};

    // The leading spectrum of the transfer operator: 1, then the rate of mixing |lambda_2| (Dellnitz, Froyland & Sertl 2000).
    const auto spectrumBins = std::clamp<std::size_t>(countFrom(request, "spectrum_bins", 200, 1500), 8, 1500);
    const auto spectrum = c::ulamSpectrum(c::ulamOperator(map, spectrumBins, 64), countFrom(request, "eigenvalues", 12, 200));
    std::vector<double> re, im;
    for (const auto& z : spectrum) { re.push_back(z.real()); im.push_back(z.imag()); }
    out["spectrum"] = json::Value::Object{{"bins", double(spectrumBins)}, {"real", numberArray(re)}, {"imag", numberArray(im)},
                                          {"second_modulus", spectrum.size() > 1 ? std::abs(spectrum[1]) : 0.0}};

    // Decay of correlations of an observable.
    const std::string observable = request.at("observable").string("x");
    std::vector<double> values = orbit;
    if (observable == "cos")
        for (auto& v : values) v = std::cos(2 * 3.141592653589793 * (v - map.lower()) / span);
    else if (observable != "x") throw std::invalid_argument(op + ": observable must be x or cos");
    const auto correlations = c::correlationDecay(values, countFrom(request, "correlation_lags", 40, 5000));
    out["correlations"] = json::Value::Object{
        {"observable", observable}, {"lags", numberArray(correlations.lags)}, {"values", numberArray(correlations.values)},
        {"noise", correlations.noise}, {"exponential_rate", numberOrNull(correlations.exponentialRate)},
        {"power_exponent", numberOrNull(correlations.powerExponent)}, {"fitted_lags", double(correlations.fitted)},
        {"spectral_rate", spectrum.size() > 1 && std::abs(spectrum[1]) > 0 ? json::Value(-std::log(std::abs(spectrum[1]))) : json::Value()}};

    // Return times to [a, b): Kac's lemma and the exponential law.
    const auto returns = c::returnTimes(orbit, a, b, setMeasure);
    out["returns"] = json::Value::Object{
        {"set", json::Value(json::Value::Array{a, b})}, {"measure", numberOrNull(setMeasure)},
        {"measure_source", facts.density ? "exact density" : "Ulam density"}, {"visit_fraction", returns.visitFraction},
        {"mean_return", returns.meanReturn}, {"kac_prediction", setMeasure && *setMeasure > 0 ? json::Value(1 / *setMeasure) : json::Value()},
        {"returns", double(returns.returns)}, {"histogram_edges", numberArray(returns.histogramEdges)},
        {"histogram", numberArray(returns.histogram)}, {"exponential_distance", returns.exponentialDistance}};
    out["references"] = json::Value(json::Value::Array{
        "Ulam 1960, A Collection of Mathematical Problems", "Li 1976, J. Approx. Theory 17:177",
        "Dellnitz, Froyland & Sertl 2000, Nonlinearity 13:1171", "Pesin 1977, Russ. Math. Surveys 32:55",
        "Ledrappier 1981, Ergod. Th. Dynam. Sys. 1:77", "Ruelle 1978, Bol. Soc. Bras. Mat. 9:83",
        "Kac 1947, Bull. Amer. Math. Soc. 53:1002", "Hirata 1993, Ergod. Th. Dynam. Sys. 13:533",
        "Young 1998, Ann. of Math. 147:585", "Kolmogorov 1958, Dokl. Akad. Nauk SSSR 119:861"});
    return json::Value(std::move(out));
}

}  // namespace dynsyslab::workflow
