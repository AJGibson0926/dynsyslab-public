// Tests of the one-dimensional maps and the ergodic-theory tools (core/IntervalMaps.hpp, core/IntervalErgodicTheory.hpp)
// against exact results: invariant densities, Lyapunov exponents, entropies, correlations, Kac's lemma, recurrence and
// rotation numbers, and the trap at the repelling fixed point -1 of 1 - 2|x|^4.
#include <dynsyslab/core/IntervalErgodicTheory.hpp>
#include <dynsyslab/core/IntervalMaps.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace dynsyslab::core;
constexpr double kPi = 3.141592653589793238462643383279502884;
const double kLn2 = std::log(2.0), kLn3 = std::log(3.0);

void require(bool ok, const std::string& message) { if (!ok) throw std::runtime_error(message); }
void near(double value, double expected, double tolerance, const std::string& what) {
    require(std::abs(value - expected) <= tolerance,
            what + ": " + std::to_string(value) + " instead of " + std::to_string(expected));
}

void catalogue() {
    for (const auto& d : intervalMapCatalogue()) {
        IntervalMap map(d.identifier, {});
        const auto cuts = map.cuts();
        for (std::size_t i = 0; i < cuts.size(); ++i)
            require(cuts[i] > map.lower() && cuts[i] < map.upper() && (i == 0 || cuts[i] > cuts[i - 1]), d.identifier + ": cuts in order");
        std::uint64_t jitter = 1;
        for (int k = 1; k < 1000; ++k) {
            const double x = map.lower() + (map.upper() - map.lower()) * k / 1000.0;
            const auto y = map.step(map.point(x), jitter).x;
            require(y >= map.lower() && y <= map.upper() && (!map.circle() || y < map.upper()), d.identifier + " maps its domain into itself");
            if (!map.jittered() && d.identifier != "gauss_map")
                near(y, map.apply(x), 1e-9, d.identifier + ": step agrees with apply");
        }
    }
}

void trapAtMinusOne() {
    IntervalMap map("unimodal_map", {{"a", 2}, {"z", 4}});
    // Near the critical point 2|x|^4 is below the rounding of 1: plain floating point lands on 1, then on the repelling
    // fixed point -1, and stays. Carrying 1 - |x| keeps the true distance, which grows by 8 per step.
    double x = 1e-5;
    for (int n = 0; n < 1000; ++n) x = map.apply(x);
    require(x == -1.0, "plain iteration of 1 - 2|x|^4 from 1e-5 sticks at -1");
    const auto escape = intervalMapPoints(map, 1e-5, 0, 1000);
    double farthest = 0;
    for (const auto& p : escape) farthest = std::max(farthest, p.x + 1);
    require(escape[2].x == -1.0 && escape[2].gap > 0 && farthest > 0.5, "with the gap carried, the orbit leaves -1");
    const auto orbit = intervalMapPoints(map, 0.3, 100, 400000);
    const auto lambda = lyapunovExponent(map, orbit);
    require(lambda.mean > 0.4 && lambda.mean < kLn2, "z = 4: 0 < lambda < ln 2 (Pesin), got " + std::to_string(lambda.mean));
    const auto quadratic = lyapunovExponent(IntervalMap("unimodal_map", {{"z", 2}}),
                                            intervalMapPoints(IntervalMap("unimodal_map", {{"z", 2}}), 0.3, 100, 400000));
    near(quadratic.mean, kLn2, 0.01, "z = 2 Lyapunov exponent");
}

void logisticFullChaos() {
    IntervalMap map("logistic_map", {{"r", 4}});
    const auto facts = map.facts();
    const auto ulam = ulamOperator(map, 400, 64);
    const auto density = ulamDensity(ulam);
    const double arcsineError = densityL1Error(ulam, density.density, facts.density);
    // Ulam's method converges slowly at a critical point: L1 0.079, 0.063, 0.050 at 200, 400, 800 bins (about N^-1/3;
    // the same numbers from an independent NumPy computation).
    require(arcsineError < 0.065, "Ulam density near the arcsine law, L1 " + std::to_string(arcsineError));
    near(densityLyapunov(ulam, density), kLn2, 0.02, "Lyapunov exponent of the Ulam density");
    const auto points = intervalMapPoints(map, 0.2, 100, 1000000);
    near(lyapunovExponent(map, points).mean, kLn2, 0.01, "orbit Lyapunov exponent");
    near(kneading(map).entropy, kLn2, 1e-6, "kneading entropy");
    near(lapCounts(map, 20).entropy, kLn2, 1e-9, "lap-counting entropy");
    std::vector<double> orbit;
    for (const auto& p : points) orbit.push_back(p.x);
    const auto blocks = blockEntropy(map, orbit, 14);
    near(blocks.entropy, kLn2, 0.02, "metric entropy of the lap itinerary (Pesin: = lambda)");
    const auto mean = birkhoffAverage(orbit);
    near(mean.mean, 0.5, 0.005, "Birkhoff average of x");
    require(mean.converged, "a million iterates converge");
    require(!birkhoffAverage(std::vector<double>(orbit.begin(), orbit.begin() + 50)).converged, "fifty iterates do not");
    const auto correlations = correlationDecay(orbit, 20);
    require(std::abs(correlations.values[1]) < 0.01, "x and f(x) are uncorrelated at r = 4");
    // Kac's lemma on A = [0.4, 0.5): mean return time 1/mu(A), mu from the arcsine law.
    const double mu = 2 / kPi * (std::asin(std::sqrt(0.5)) - std::asin(std::sqrt(0.4)));
    const auto returns = returnTimes(orbit, 0.4, 0.5, mu);
    near(returns.meanReturn * mu, 1.0, 0.02, "Kac's lemma");
    near(returns.visitFraction, mu, 0.002, "visit fraction");
    const auto spectrum = ulamSpectrum(ulamOperator(map, 200, 32), 4);
    near(std::abs(spectrum[0]), 1.0, 1e-9, "leading Ulam eigenvalue");
}

void tentAndShifts() {
    IntervalMap tent("tent_map", {{"s", 1.5}});
    near(kneading(tent).entropy, std::log(1.5), 1e-4, "tent kneading entropy");
    near(lapCounts(tent, 30).entropy, std::log(1.5), 0.02, "tent lap-counting entropy");
    near(lyapunovExponent(tent, intervalMapPoints(tent, 0.3, 100, 10000)).mean, std::log(1.5), 1e-12, "tent Lyapunov");
    IntervalMap doubling("doubling_map", {});
    const auto orbit = intervalMapOrbit(doubling, 0.3, 100, 400000);
    require(orbit.back() != 0.0, "the jitter keeps 2x mod 1 off 0");
    near(birkhoffAverage(orbit).mean, 0.5, 0.005, "doubling map mean");
    const auto correlations = correlationDecay(orbit, 12);
    near(*correlations.exponentialRate, kLn2, 0.1, "doubling map correlations decay as 2^-k");
    IntervalMap beta("beta_transformation", {});
    const auto ulam = ulamOperator(beta, 300, 64);
    require(densityL1Error(ulam, ulamDensity(ulam).density, beta.facts().density) < 0.03, "Parry density");
    near(lapCounts(beta, 30).entropy, std::log(beta.parameter("beta")), 0.01, "beta-transformation entropy");
    IntervalMap gauss("gauss_map", {});
    const auto gaussUlam = ulamOperator(gauss, 300, 64);
    require(densityL1Error(gaussUlam, ulamDensity(gaussUlam).density, gauss.facts().density) < 0.03, "Gauss density");
    near(lyapunovExponent(gauss, intervalMapPoints(gauss, 0.3, 100, 1000000)).mean, kPi * kPi / (6 * kLn2), 0.03, "Gauss Lyapunov (Levy)");
}

void polynomialFamilies() {
    for (const auto& [name, parameters] : {std::pair<std::string, std::map<std::string, double>>{"chebyshev_map", {{"n", 3}}},
                                           {"cubic_map", {{"a", 4}}}}) {
        IntervalMap map(name, parameters);
        near(lyapunovExponent(map, intervalMapPoints(map, 0.3, 100, 400000)).mean, kLn3, 0.015, name + " Lyapunov ln 3");
        near(lapCounts(map, 18).entropy, kLn3, 1e-6, name + " entropy ln 3");
    }
    IntervalMap sine("sine_map", {});
    near(kneading(sine).entropy, kLn2, 1e-4, "sine map at a = 1 is full");
    IntervalMap lorenz("lorenz_map", {});
    near(lapCounts(lorenz, 30).entropy, kLn2, 1e-6, "Lorenz-like map entropy");
    require(lyapunovExponent(lorenz, intervalMapPoints(lorenz, 0.3, 100, 100000)).mean > 0.3, "Lorenz-like map is expanding");
    IntervalMap periodic("logistic_map", {{"r", 3.5}});
    require(lyapunovExponent(periodic, intervalMapPoints(periodic, 0.3, 1000, 10000)).mean < 0, "period 4 at r = 3.5");
    near(kneading(periodic).entropy, 0.0, 1e-12, "no entropy before the Feigenbaum point");
    require(lapCounts(periodic, 40).entropy < 0.1, "laps grow slowly at r = 3.5");
}

void intermittencyAndCircles() {
    IntervalMap mp("manneville_pomeau", {{"alpha", 0.5}});
    const auto orbit = intervalMapOrbit(mp, 0.3, 1000, 2000000);
    const auto correlations = correlationDecay(orbit, 200);
    require(correlations.powerExponent && *correlations.powerExponent > 0.4 && *correlations.powerExponent < 2.5,
            "Manneville-Pomeau correlations decay polynomially");
    IntervalMap rotation("circle_map", {{"omega", 0.3}, {"k", 0}});
    near(rotationNumber(rotation, 0.1, 0, 100000), 0.3, 1e-9, "rotation by 0.3");
    double previous = -1;
    for (int i = 0; i <= 40; ++i) {   // the devil's staircase is nondecreasing
        IntervalMap critical("circle_map", {{"omega", i / 40.0}, {"k", 1}});
        const double rho = rotationNumber(critical, 0.1, 2000, 20000);
        require(rho >= previous - 1e-3, "devil's staircase is monotone");
        previous = rho;
    }
    IntervalMap locked("circle_map", {{"omega", 0.0}, {"k", 1}});
    near(rotationNumber(locked, 0.1, 1000, 10000), 0.0, 1e-4, "locked at 0");
}

void recurrence() {
    const auto periodic = intervalMapOrbit(IntervalMap("logistic_map", {{"r", 3.2}}), 0.3, 2000, 1000);
    const auto chaotic = intervalMapOrbit(IntervalMap("logistic_map", {{"r", 4}}), 0.3, 2000, 1000);
    const auto p = recurrencePlot(periodic, 1000, 0.01);
    const auto c = recurrencePlot(chaotic, 1000, 0.01);
    near(p.recurrenceRate, 0.5, 0.01, "period 2 recurs every other step");
    require(p.determinism > 0.99 && c.determinism < p.determinism, "determinism orders periodic above chaotic");
    require(p.image.size() == p.cells * p.cells, "recurrence image");
}
}  // namespace

int main() {
    try {
        catalogue();
        trapAtMinusOne();
        logisticFullChaos();
        tentAndShifts();
        polynomialFamilies();
        intermittencyAndCircles();
        recurrence();
    } catch (const std::exception& error) {
        std::cerr << "interval ergodic theory tests failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "interval ergodic theory tests passed\n";
    return 0;
}
