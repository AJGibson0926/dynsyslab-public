#include "KromReadoutStates.hpp"
#include "JobDefaults.hpp"

#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/System.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {
using J = core::json::Value;

std::vector<double> row(const J& value, std::size_t width, const char* what) {
    std::vector<double> out;
    for (const auto& item : value.array()) out.push_back(item.number(NAN));
    if (out.size() != width || !std::all_of(out.begin(), out.end(), [](double v) { return std::isfinite(v); }))
        throw std::invalid_argument(std::string("krom_readout fit: ") + what + " needs " + std::to_string(width) + " finite values");
    return out;
}

// Ten periods of the slowest oscillation, else ten time constants of the slowest decay, else 10.
double naturalDuration(const core::KoopmanModel& model) {
    double slowest = 0, decay = 0;
    for (const auto& rate : model.continuousEigenvalues()) {
        if (std::abs(rate.imag()) > 1e-12 && (slowest == 0 || std::abs(rate.imag()) < slowest)) slowest = std::abs(rate.imag());
        if (rate.real() < -1e-12 && (decay == 0 || -rate.real() < decay)) decay = -rate.real();
    }
    if (slowest > 0) return 10 * 2 * 3.14159265358979323846 / slowest;
    return decay > 0 ? 10 / decay : 10.0;
}
}  // namespace

ReadoutStates readoutStates(const J& spec, const core::KoopmanModel& model) {
    if (!model.hasPhysicalSystem()) throw std::invalid_argument("krom_readout fit needs a K-ROM with a physical system");
    const auto system = core::createSystem(model.systemConfiguration());
    const std::size_t n = system->descriptor().stateDimension;
    ReadoutStates out;
    if (const auto* list = std::get_if<J::Array>(&spec.storage())) {
        for (const auto& item : *list) { const auto x = row(item, n, "a state"); out.values.insert(out.values.end(), x.begin(), x.end()); }
        out.samples = list->size();
        out.evidence = J(J::Object{{"kind", J("states")}, {"count", J(double(out.samples))}});
        if (!out.samples) throw std::invalid_argument("krom_readout fit: no states");
        return out;
    }
    const auto& runs = spec.at("runs");
    std::vector<std::vector<double>> from;
    for (const auto& item : runs.at("from").array()) from.push_back(row(item, n, "a run's initial state"));
    if (from.empty()) {
        const auto rest = system->controlledInitialState();
        const double size = std::abs(rest.at(0)) > 0 ? std::abs(rest.at(0)) : 1.0;
        for (const double shift : {-0.1, -0.05, 0.05, 0.1}) { auto x = rest; x[0] += shift * size; from.push_back(std::move(x)); }
    }
    const double duration = runs.at("duration").number(naturalDuration(model));
    const auto points = static_cast<std::size_t>(runs.at("points").number(jobDefault("krom-readout-states.points")));
    if (!(duration > 0) || points < 2) throw std::invalid_argument("krom_readout fit: runs need a positive duration and two points");
    core::IntegrationOptions options;
    options.finalTime = duration;
    options.outputStep = duration / double(points - 1);
    options.relativeTolerance = options.absoluteTolerance = 1e-9;
    std::vector<double> initial;
    for (const auto& x : from) initial.insert(initial.end(), x.begin(), x.end());
    const auto solution = core::integrate(*system, initial, from.size(), options);
    for (std::size_t t = 0; t < solution.trajectoryCount; ++t) {
        const auto done = t < solution.completedSamples.size() ? solution.completedSamples[t] : solution.sampleCount;
        for (std::size_t k = 0; k < done; ++k) {
            const double* x = solution.state(t, k);
            if (!std::all_of(x, x + n, [](double v) { return std::isfinite(v); })) break;
            out.values.insert(out.values.end(), x, x + n);
            ++out.samples;
        }
    }
    if (out.samples < 2) throw std::invalid_argument("krom_readout fit: the free runs gave no states");
    J::Array starts;
    for (const auto& x : from) starts.emplace_back(J::Array(x.begin(), x.end()));
    out.evidence = J(J::Object{{"kind", J("free_runs")}, {"from", J(std::move(starts))}, {"duration", J(duration)},
                               {"samples", J(double(out.samples))}});
    return out;
}

}  // namespace dynsyslab::workflow
