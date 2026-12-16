// Teaching figures of a predicted bifurcation diagram (core/BifurcationPrediction.hpp): the prediction from a few flips
// alone, and the same prediction laid over the computed stroboscopic diagram of the system.
//
// {"generator":"bifurcation_prediction",
//  "flips":[{"amplitude":a_k, "cycle":[[...], ...]}, ...]   computed flips k = 1, 2, ... (analytic query flip_cascade)
//  "range":[a0, a1], "component":0, "y_label":..., "x_label":...,
//  "compare":{"system":"rpe", "parameters":{...}, "frequency_hz":f, "phase_radians":0, "initial_state":[...],
//             "steps_per_period":128, "columns":600, "transient":300, "samples":64}}   optional computed diagram
#include "GalleryCommon.hpp"

#include <dynsyslab/core/BifurcationPrediction.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>

#include <algorithm>
#include <atomic>
#include <stdexcept>
#include <thread>

namespace dynsyslab::core::gallery {
namespace {

struct Cloud { Numbers x, y; };

Cloud predicted(const BifurcationPrediction& p, std::size_t component) {
    Cloud out;
    for (std::size_t i = 0; i < p.parameters.size(); ++i)
        for (const double y : p.orbit[component][i]) { out.x.push_back(p.parameters[i]); out.y.push_back(y); }
    return out;
}

// The stroboscopic diagram: at every amplitude the orbit from the same start state, one point per forcing period.
Cloud computed(const Spec& spec, double first, double last, std::size_t component) {
    SystemConfiguration config;
    config.identifier = spec.text("system");
    for (const auto& item : spec.at("parameters").object()) config.parameters[item.first] = item.second.number();
    StroboscopicSettings settings;
    settings.stepsPerPeriod = std::size_t(spec.bounded("steps_per_period", 128, 32, 2048));
    const int columns = spec.bounded("columns", 600, 2, 4000), transient = spec.bounded("transient", 300, 0, 20000),
              samples = spec.bounded("samples", 64, 1, 1024);
    const double frequency = spec.number("frequency_hz", 1), phase = spec.number("phase_radians", 0);
    const auto start = spec.list("initial_state", {1, 0});
    std::vector<Numbers> found(columns);
    std::atomic<int> next{0};
    const auto work = [&] {
        const auto system = createSystem(config);
        for (int i = next++; i < columns; i = next++) {
            const SinusoidalDriver drive{first + (last - first) * i / (columns - 1), frequency, phase};
            auto state = start;
            try {
                for (int k = 0; k < transient + samples; ++k) {
                    state = stroboscopicMap(*system, drive, settings, state);
                    if (k >= transient) found[i].push_back(state.at(component));
                }
            } catch (const std::exception&) {}   // a collapse the fixed step cannot follow leaves the column short
        }
    };
    const unsigned count = std::max(1u, std::thread::hardware_concurrency() / 2);
    std::vector<std::thread> threads;
    for (unsigned t = 0; t < count; ++t) threads.emplace_back(work);
    for (auto& t : threads) t.join();
    Cloud out;
    for (int i = 0; i < columns; ++i)
        for (const double y : found[i]) if (std::isfinite(y)) { out.x.push_back(first + (last - first) * i / (columns - 1)); out.y.push_back(y); }
    return out;
}

void marks(Plot& plot, const BifurcationPrediction& p, const std::vector<double>& supplied, double first, double last,
           double low, double high) {
    const auto group = [&](const std::string& label, const Numbers& at, const char* color, const char* style) {
        bool named = false;
        for (const double a : at) {
            if (a < first || a > last) continue;
            Line line(named ? "" : label, {a, a}, {low, high}, color);
            named = true;
            plot.add(line.style(style).width(1.1).opacity(0.75));
        }
    };
    Numbers flips, merges, windows;
    for (const auto& m : p.flips) flips.push_back(m.parameter);
    for (const auto& m : p.merges) merges.push_back(m.parameter);
    for (const auto& m : p.windows) windows.push_back(m.parameter);
    group("computed flips (input)", supplied, kInk, "solid");
    group("predicted: flips", {p.flips.empty() ? first : p.flips.front().parameter}, kBlue, "dash");
    group("predicted: accumulation", {p.accumulation}, kRed, "solid");
    group("predicted: band merges", merges, kGold, "dash");
    group("predicted: windows of period 6, 7, 5, 3", windows, kGreen, "dot");
}

Figures bifurcationPrediction(const Spec& s) {
    std::vector<PredictionFlip> flips;
    std::vector<double> supplied;
    for (const auto& item : s.at("flips").array()) {
        PredictionFlip flip;
        flip.amplitude = item.at("amplitude").number();
        for (const auto& point : item.at("cycle").array()) {
            std::vector<double> x;
            for (const auto& value : point.array()) x.push_back(value.number());
            flip.cycle.push_back(std::move(x));
        }
        supplied.push_back(flip.amplitude);
        flips.push_back(std::move(flip));
    }
    const auto [first, last] = s.pair("range", 0, 1);
    PredictionOptions options;
    options.first = first;
    options.last = last;
    options.columns = std::size_t(s.bounded("columns", 900, 2, 8192));
    const auto component = std::size_t(s.bounded("component", 0, 0, 7));
    const auto p = predictBifurcation(flips, options);
    if (component >= p.orbit.size()) throw std::invalid_argument("bifurcation_prediction: component out of range");

    const auto cloud = predicted(p, component);
    if (cloud.y.empty()) throw std::invalid_argument("bifurcation_prediction: the range lies outside the template");
    double low = *std::min_element(cloud.y.begin(), cloud.y.end()), high = *std::max_element(cloud.y.begin(), cloud.y.end());
    const double margin = 0.04 * (high - low);
    low -= margin;
    high += margin;
    const auto xLabel = s.text("x_label", "drive amplitude"), yLabel = s.text("y_label", "state at each forcing period");

    Figures figures;
    Plot alone(s.text("title", "Predicted from the first flips"), xLabel, yLabel);
    Line dots("predicted attractor", cloud.x, cloud.y, kInk);
    alone.add(dots.points("dot"));
    marks(alone, p, supplied, first, last, low, high);
    alone.range(first, last, low, high);
    alone.note("accumulation: $a = " + num(p.accumulation) + "$");
    for (const auto* list : {&p.merges, &p.windows})
        for (const auto& m : *list) alone.note(m.name + ": $a = " + num(m.parameter, 4) + "$");
    figures.push_back(alone);

    Plot curves("Predicted envelope: the Q curves and the saddle", xLabel, yLabel);
    for (std::size_t k = 0; k < p.critical[component].size(); ++k)
        curves.add(Line("$Q_{" + std::to_string(k + 1) + "}$", p.parameters, p.critical[component][k], cycleColor(k)));
    curves.add(Line("$P_1$ (unstable)", p.parameters, p.saddle[component], kInk).style("dash"));
    curves.range(first, last, low, high);
    figures.push_back(curves);

    if (s.has("compare")) {
        const auto truth = computed(Spec(s.at("compare")), first, last, component);
        Plot over("Computed diagram with the predicted marks and Q curves", xLabel, yLabel);
        Line orbit("computed attractor", truth.x, truth.y, kInk);
        over.add(orbit.points("dot"));
        for (std::size_t k = 0; k < std::min<std::size_t>(4, p.critical[component].size()); ++k)
            over.add(Line("predicted $Q_{" + std::to_string(k + 1) + "}$", p.parameters, p.critical[component][k],
                          cycleColor(k)).width(1.0).opacity(0.8));
        double bottom = low, top = high;   // the computed orbit may leave the predicted range
        for (const double y : truth.y) { bottom = std::min(bottom, y); top = std::max(top, y); }
        marks(over, p, supplied, first, last, bottom, top);
        over.range(first, last, bottom, top);
        figures.push_back(over);
    }
    return figures;
}

}  // namespace

void registerPredictionGenerators(Registry& r) { r["bifurcation_prediction"] = bifurcationPrediction; }

}  // namespace dynsyslab::core::gallery
