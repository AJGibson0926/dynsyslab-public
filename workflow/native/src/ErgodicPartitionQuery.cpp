// Analytic query operation "ergodic_partition": ergodic quotient coordinates, components and a diffusion-map embedding
// of a set of orbits (core/ErgodicPartition.hpp, core/ErgodicQuotientEmbedding.hpp; docs/architecture/ERGODIC_PARTITION.md).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"ergodic_partition",
//  "map":{"name":"standard","k":0.9}                                (Chirikov standard map on [0, 2 pi)^2)
//  or "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//                     (sampled once per drive period T = 1/f; an autonomous flow uses amplitude 0 and f as the clock)
//  "starts":[[...], ...] or "grid":{"x":[lo, hi, n], "y":[lo, hi, n]},  (planar: cell midpoints)
//  "transient":100, "samples":2000, "angle_components":[0], "steps_per_period":128,
//  "box":{"lower":[...], "upper":[...]},   (default: angles [-pi, pi), the map's torus, else the samples' range + 5 %)
//  "max_wave":0, "tolerance":0.05, "min_samples":16, "join_floor":0.02, "join_factor":3,
//  "diffusion":{"coordinates":4, "neighbours":8, "bandwidth":0}, "threads":1}
// Returns dynsyslab.ergodic-partition/v1: per orbit its start, convergence error, converged flag, component (-1 when not
// converged) and diffusion coordinates (converged orbits only); the component sizes; the dictionary and settings used.
// Averages that have not settled within `samples` are flagged and never labelled.
#include <dynsyslab/core/ErgodicPartition.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/core/ErgodicQuotientEmbedding.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>
#include <thread>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr const char* kName = "ergodic_partition: ";

std::vector<double> numbers(const json::Value& v, const char* name) {
    std::vector<double> out;
    for (const auto& x : v.array()) {
        if (!std::isfinite(x.number(NAN))) throw std::invalid_argument(std::string(kName) + name + " must be finite");
        out.push_back(x.number());
    }
    return out;
}

json::Value array(const std::vector<double>& values) {
    json::Value::Array out;
    for (const double x : values) out.emplace_back(x);
    return json::Value(std::move(out));
}

double wrapTwoPi(double x) { return x - 2 * kPi * std::floor(x / (2 * kPi)); }

// Samples (count x dimension) of each start after the transient, computed by `threads` workers.
using Orbit = std::vector<double>;
template <class Step>
std::vector<Orbit> sampleOrbits(const std::vector<std::vector<double>>& starts, std::size_t transient, std::size_t count,
                                std::size_t threads, const Step& makeStep) {
    std::vector<Orbit> orbits(starts.size());
    std::vector<std::string> errors(threads);
    std::vector<std::thread> workers;
    for (std::size_t t = 0; t < threads; ++t)
        workers.emplace_back([&, t] {
            try {
                auto step = makeStep();
                for (std::size_t i = t; i < starts.size(); i += threads) {
                    auto x = starts[i];
                    for (std::size_t n = 0; n < transient; ++n) x = step(x);
                    auto& samples = orbits[i];
                    for (std::size_t n = 0; n < count; ++n) {
                        samples.insert(samples.end(), x.begin(), x.end());
                        if (n + 1 < count) x = step(x);
                    }
                }
            } catch (const std::exception& error) { errors[t] = error.what(); }
        });
    for (auto& worker : workers) worker.join();
    for (const auto& error : errors) if (!error.empty()) throw std::runtime_error(std::string(kName) + error);
    return orbits;
}
}  // namespace

json::Value evaluateErgodicPartitionQuery(const json::Value& request) {
    const auto threads = std::size_t(request.at("threads").number(1));
    if (threads < 1 || threads > 64) throw std::invalid_argument(std::string(kName) + "threads must lie in 1..64");
    const auto transient = std::size_t(request.at("transient").number(jobDefault("ergodic-partition.transient")));
    const auto count = std::size_t(request.at("samples").number(jobDefault("ergodic-partition.samples")));
    if (count < 2 || count > 10000000 || transient > 10000000) throw std::invalid_argument(std::string(kName) + "samples in 2..1e7, transient <= 1e7");
    std::vector<std::size_t> angles;
    if (!request.at("angle_components").isNull())
        for (const auto& a : request.at("angle_components").array()) angles.push_back(std::size_t(a.number()));

    std::vector<std::vector<double>> starts;
    if (!request.at("grid").isNull()) {
        const auto gx = numbers(request.at("grid").at("x"), "grid"), gy = numbers(request.at("grid").at("y"), "grid");
        if (gx.size() != 3 || gy.size() != 3) throw std::invalid_argument(std::string(kName) + "grid axes are [lo, hi, n]");
        const auto nx = std::size_t(gx[2]), ny = std::size_t(gy[2]);
        if (nx < 1 || ny < 1 || nx * ny > 20000) throw std::invalid_argument(std::string(kName) + "grid: 1..20000 starts");
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i)
                starts.push_back({gx[0] + (gx[1] - gx[0]) * (double(i) + 0.5) / double(nx), gy[0] + (gy[1] - gy[0]) * (double(j) + 0.5) / double(ny)});
    } else {
        if (!request.at("starts").isNull())
            for (const auto& s : request.at("starts").array()) starts.push_back(numbers(s, "starts"));
    }
    if (starts.empty() || starts.size() > 20000) throw std::invalid_argument(std::string(kName) + "1..20000 starts are needed");

    std::size_t dimension = 0;
    std::vector<Orbit> orbits;
    c::ErgodicBox box;
    json::Value source;
    if (!request.at("map").isNull()) {
        const auto& map = request.at("map");
        if (map.at("name").string() != "standard") throw std::invalid_argument(std::string(kName) + "the only built-in map is \"standard\"");
        const double k = map.at("k").number(NAN);
        if (!std::isfinite(k)) throw std::invalid_argument(std::string(kName) + "map.k must be finite");
        dimension = 2;
        for (const auto& s : starts) if (s.size() != 2) throw std::invalid_argument(std::string(kName) + "standard-map starts are (theta, p)");
        // Chirikov standard map p' = p + k sin(theta), theta' = theta + p' on the torus (Chirikov, Phys. Rep. 52:263, 1979).
        orbits = sampleOrbits(starts, transient, count, threads, [k] {
            return [k](const std::vector<double>& x) {
                const double p = wrapTwoPi(x[1] + k * std::sin(x[0]));
                return std::vector<double>{wrapTwoPi(x[0] + p), p};
            };
        });
        box = {{0, 0}, {2 * kPi, 2 * kPi}};
        source = json::Value::Object{{"map", "standard"}, {"k", k}};
    } else {
        const auto& spec = request.at("system");
        c::SystemConfiguration config;
        config.identifier = spec.at("name").string(spec.at("identifier").string());
        config.preset = spec.at("preset").string();
        for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
        const auto& driver = spec.at("driver");
        config.driver = {driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number(0)};
        if (!(config.driver.frequencyHz > 0)) throw std::invalid_argument(std::string(kName) + "driver.frequency_hz (the sampling clock) must be positive");
        c::StroboscopicSettings settings;
        settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("ergodic-partition.steps_per_period")));
        settings.angles = angles;
        dimension = c::createSystem(config)->descriptor().stateDimension;
        for (const auto& s : starts) if (s.size() != dimension) throw std::invalid_argument(std::string(kName) + "each start needs the state dimension");
        orbits = sampleOrbits(starts, transient, count, threads, [&config, settings] {
            auto system = std::shared_ptr<c::ODESystem>(c::createSystem(config));
            return [system, settings, driver = config.driver](const std::vector<double>& x) {
                auto next = c::stroboscopicMap(*system, driver, settings, x);
                for (const double v : next) if (!std::isfinite(v)) throw std::runtime_error("a trajectory stopped being finite");
                return next;
            };
        });
        source = json::Value::Object{{"system", config.identifier}, {"sampling_period", 1.0 / config.driver.frequencyHz}};
        // Default box: angles [-pi, pi), other components the samples' range widened by 5 % on each side.
        box.lower.assign(dimension, INFINITY);
        box.upper.assign(dimension, -INFINITY);
        for (const auto& orbit : orbits)
            for (std::size_t n = 0; n < count; ++n)
                for (std::size_t j = 0; j < dimension; ++j) {
                    box.lower[j] = std::min(box.lower[j], orbit[n * dimension + j]);
                    box.upper[j] = std::max(box.upper[j], orbit[n * dimension + j]);
                }
        for (std::size_t j = 0; j < dimension; ++j) {
            const double margin = 0.05 * std::max(box.upper[j] - box.lower[j], 1e-9);
            box.lower[j] -= margin; box.upper[j] += margin;
        }
        for (const auto a : angles) if (a < dimension) { box.lower[a] = -kPi; box.upper[a] = kPi; }
    }
    if (!request.at("box").isNull()) {
        box = {numbers(request.at("box").at("lower"), "box.lower"), numbers(request.at("box").at("upper"), "box.upper")};
        if (box.lower.size() != dimension || box.upper.size() != dimension) throw std::invalid_argument(std::string(kName) + "box needs one bound per component");
    }

    c::ErgodicSettings settings;
    settings.maxWave = std::size_t(request.at("max_wave").number(0));
    settings.tolerance = request.at("tolerance").number(settings.tolerance);
    settings.minSamples = std::size_t(request.at("min_samples").number(double(settings.minSamples)));
    settings.joinFloor = request.at("join_floor").number(settings.joinFloor);
    settings.joinFactor = request.at("join_factor").number(settings.joinFactor);
    const auto dictionary = c::ergodicDictionary(dimension, settings.maxWave);
    std::vector<c::ErgodicAverages> averages(orbits.size());
    for (std::size_t i = 0; i < orbits.size(); ++i) averages[i] = c::ergodicAverages(orbits[i].data(), count, box, dictionary);
    std::vector<const c::ErgodicAverages*> pointers;
    for (const auto& a : averages) pointers.push_back(&a);
    const auto components = c::ergodicComponents(pointers, dictionary, settings);

    // Diffusion map of the converged orbits.
    std::vector<std::size_t> embedded;
    for (std::size_t i = 0; i < averages.size(); ++i) if (components.component[i] >= 0) embedded.push_back(i);
    c::DiffusionMapSettings embedding;
    const auto& diffusion = request.at("diffusion");
    embedding.coordinates = std::size_t(diffusion.at("coordinates").number(jobDefault("ergodic-partition.coordinates")));
    embedding.neighbours = std::size_t(diffusion.at("neighbours").number(jobDefault("ergodic-partition.neighbours")));
    embedding.bandwidth = diffusion.at("bandwidth").number(0);
    if (embedded.size() > 4000) throw std::invalid_argument(std::string(kName) + "at most 4000 converged orbits can be embedded");
    std::optional<c::DiffusionMap> map;
    if (embedded.size() >= 3) {
        const std::size_t n = embedded.size();
        std::vector<double> distances(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j)
                distances[i * n + j] = distances[j * n + i] = c::ergodicDistance(averages[embedded[i]], averages[embedded[j]], dictionary);
        map = c::diffusionMap(distances, n, embedding);
    }

    json::Value::Array items;
    std::size_t converged = 0, next = 0;
    for (std::size_t i = 0; i < averages.size(); ++i) {
        json::Value::Object item{{"start", array(starts[i])}, {"error", averages[i].error},
                                 {"converged", averages[i].converged(settings)},
                                 {"component", double(components.component[i])}};
        if (components.component[i] >= 0) {
            ++converged;
            if (map) item["diffusion"] = array(map->coordinates[next]);
            ++next;
        }
        items.emplace_back(std::move(item));
    }
    json::Value::Array sizes;
    for (const auto s : components.size) sizes.emplace_back(double(s));
    json::Value::Object result{{"schema", "dynsyslab.ergodic-partition/v1"}, {"source", source},
        {"dimension", double(dimension)}, {"samples", double(count)}, {"transient", double(transient)},
        {"box", json::Value::Object{{"lower", array(box.lower)}, {"upper", array(box.upper)}}},
        {"max_wave", double(dictionary.maxWave)}, {"wave_vectors", double(dictionary.waves.size())},
        {"sobolev_index", 0.5 * double(dimension + 1)},
        {"settings", json::Value::Object{{"tolerance", settings.tolerance}, {"min_samples", double(settings.minSamples)},
                                         {"join_floor", settings.joinFloor}, {"join_factor", settings.joinFactor}}},
        {"converged", double(converged)}, {"not_converged", double(averages.size() - converged)},
        {"components", json::Value(std::move(sizes))}, {"orbits", json::Value(std::move(items))},
        {"references", json::Value::Array{json::Value("Mezic & Wiggins, Chaos 9:213 (1999)"),
            json::Value("Mezic, Nonlinear Dyn. 41:309 (2005)"), json::Value("Levnajic & Mezic, Chaos 20:033114 (2010)"),
            json::Value("Budisic & Mezic, Physica D 241:1255 (2012)"), json::Value("Budisic, Mohr & Mezic, Chaos 22:047510 (2012)"),
            json::Value("Coifman & Lafon, Appl. Comput. Harmon. Anal. 21:5 (2006)")}}};
    if (map) result["diffusion"] = json::Value::Object{{"bandwidth", map->bandwidth}, {"eigenvalues", array(map->eigenvalues)}};
    return json::Value(std::move(result));
}

}  // namespace dynsyslab::workflow
