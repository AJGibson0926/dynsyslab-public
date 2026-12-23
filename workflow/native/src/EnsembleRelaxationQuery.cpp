// Analytic query operation "ensemble_relaxation": transport of a weighted ensemble (a quadrature of a smooth initial
// density) by the stroboscopic map of a driven system, optionally with additive noise (core/StroboscopicEnsemble.hpp).
//
// {"schema":"dynsyslab.analytic-query/v1","operation":"ensemble_relaxation",
//  "system":{"name":..., "parameters":{...}, "driver":{"amplitude":A, "frequency_hz":f, "phase_radians":phi}},
//  "centre":[...], "angle_components":[0], "steps_per_period":64, "periods":400,
//  "grid":{"x":[lo, hi, n], "y":[lo, hi, n]}, "density_gradient":[g0, g1],      (planar: midpoints of n x n cells)
//  or "starts":[[...], ...], "weights":[...],                                  (any dimension)
//  "observables":[{"powers":[1,0]}, {"powers":[2,0]}, {"powers":[], "sign":[l0,l1]}],
//  "noise":[0, sigma], "seed":1, "threads":1}
// With a grid the weight of a cell midpoint x is max(0, 1 + g.(x - centre)), a linear density. Observables are monomials
// of d = x - centre (angles wrapped), optionally times sign(l.d). Returns dynsyslab.ensemble-relaxation/v1 with, per
// observable, the weighted means m_g(t) = <g, L^t rho_0> for t = 0..periods: correlations of the transfer operator L of
// the period map, whose exponential rates are its Ruelle-Pollicott resonances (Gaspard 1998, ch. 5).
#include <dynsyslab/core/StroboscopicEnsemble.hpp>
#include "JobDefaults.hpp"
#include <dynsyslab/workflow/AnalyticQuery.hpp>

#include <algorithm>
#include <cmath>

#include <memory>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace c = dynsyslab::core;

namespace {
std::vector<double> numbers(const json::Value& v, const char* name) {
    std::vector<double> out;
    for (const auto& x : v.array()) {
        if (!std::isfinite(x.number())) throw std::invalid_argument(std::string("ensemble_relaxation: ") + name + " must be finite");
        out.push_back(x.number());
    }
    return out;
}
}  // namespace

json::Value evaluateEnsembleRelaxationQuery(const json::Value& request) {
    const auto& spec = request.at("system");
    c::SystemConfiguration config;
    config.identifier = spec.at("name").string(spec.at("identifier").string());
    config.preset = spec.at("preset").string();
    for (const auto& p : spec.at("parameters").object()) config.parameters[p.first] = p.second.number();
    const auto& driver = spec.at("driver");
    config.driver = {driver.at("amplitude").number(), driver.at("frequency_hz").number(), driver.at("phase_radians").number(0)};

    const auto threads = std::size_t(request.at("threads").number(1));
    if (threads < 1 || threads > 64) throw std::invalid_argument("ensemble_relaxation: threads must lie in 1..64");
    std::vector<std::unique_ptr<c::ODESystem>> systems;
    std::vector<const c::ODESystem*> workers;
    for (std::size_t i = 0; i < threads; ++i) { systems.push_back(c::createSystem(config)); workers.push_back(systems.back().get()); }
    const std::size_t n = systems.front()->descriptor().stateDimension;

    c::EnsembleSettings settings;
    settings.stepsPerPeriod = std::size_t(request.at("steps_per_period").number(jobDefault("ensemble-relaxation.steps_per_period")));
    for (const auto& a : request.at("angle_components").array()) settings.angles.push_back(std::size_t(a.number()));
    if (!request.at("noise").isNull()) settings.noise = numbers(request.at("noise"), "noise");
    settings.seed = std::uint64_t(request.at("seed").number(1));
    const auto centre = numbers(request.at("centre"), "centre");
    const auto periods = std::size_t(request.at("periods").number(jobDefault("ensemble-relaxation.periods")));
    if (periods > 1000000) throw std::invalid_argument("ensemble_relaxation: at most 1e6 periods");

    std::vector<std::vector<double>> starts;
    std::vector<double> weights;
    if (!request.at("grid").isNull()) {
        if (n != 2 || centre.size() != 2) throw std::invalid_argument("ensemble_relaxation: grid starts need a planar system");
        const auto gx = numbers(request.at("grid").at("x"), "grid"), gy = numbers(request.at("grid").at("y"), "grid");
        if (gx.size() != 3 || gy.size() != 3) throw std::invalid_argument("ensemble_relaxation: grid axes are [lo, hi, n]");
        const auto nx = std::size_t(gx[2]), ny = std::size_t(gy[2]);
        if (nx < 1 || ny < 1 || nx * ny > 4000000) throw std::invalid_argument("ensemble_relaxation: grid size");
        std::vector<double> g{0, 0};
        if (!request.at("density_gradient").isNull()) g = numbers(request.at("density_gradient"), "density_gradient");
        if (g.size() != 2) throw std::invalid_argument("ensemble_relaxation: density_gradient has two entries");
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i) {
                const double x = gx[0] + (gx[1] - gx[0]) * (double(i) + 0.5) / double(nx);
                const double y = gy[0] + (gy[1] - gy[0]) * (double(j) + 0.5) / double(ny);
                starts.push_back({x, y});
                weights.push_back(std::max(0.0, 1 + g[0] * (x - centre[0]) + g[1] * (y - centre[1])));
            }
    } else {
        for (const auto& s : request.at("starts").array()) starts.push_back(numbers(s, "starts"));
        weights = numbers(request.at("weights"), "weights");
        if (starts.size() > 4000000) throw std::invalid_argument("ensemble_relaxation: at most 4e6 starts");
    }

    std::vector<c::EnsembleObservable> observables;
    json::Value::Array echo;
    for (const auto& o : request.at("observables").array()) {
        c::EnsembleObservable g;
        for (const auto& p : o.at("powers").array()) {
            if (!(p.number() >= 0 && p.number() <= 16)) throw std::invalid_argument("ensemble_relaxation: powers lie in 0..16");
            g.powers.push_back(std::size_t(p.number()));
        }
        if (!o.at("sign").isNull()) g.signVector = numbers(o.at("sign"), "sign");
        observables.push_back(g);
        echo.push_back(o);
    }
    if (observables.empty()) throw std::invalid_argument("ensemble_relaxation: no observables");

    const auto result = c::stroboscopicEnsemble(workers, config.driver, settings, starts, weights, centre, observables, periods);
    json::Value::Array means;
    for (std::size_t g = 0; g < observables.size(); ++g) {
        json::Value::Array series;
        for (const auto& row : result.means) series.emplace_back(row[g]);
        means.push_back(series);
    }
    json::Value::Array noise;
    for (const double s : settings.noise) noise.emplace_back(s);
    return json::Value::Object{{"schema", "dynsyslab.ensemble-relaxation/v1"},
                               {"system", systems.front()->descriptor().identifier},
                               {"amplitude", config.driver.amplitude},
                               {"periods", double(periods)},
                               {"steps_per_period", double(settings.stepsPerPeriod)},
                               {"starts", double(starts.size())},
                               {"total_weight", result.totalWeight},
                               {"noise", noise},
                               {"seed", double(settings.seed)},
                               {"observables", echo},
                               {"means", means},
                               {"note", "means of observables over the transported ensemble, t = 0..periods"}};
}

}  // namespace dynsyslab::workflow
