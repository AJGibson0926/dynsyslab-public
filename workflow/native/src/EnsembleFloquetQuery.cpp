#include <dynsyslab/core/Archive.hpp>
#include <dynsyslab/core/ArchiveSelection.hpp>
#include <dynsyslab/core/EnsembleFloquet.hpp>
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/workflow/PeriodicQuery.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace dynsyslab::workflow {
namespace {

using J = core::json::Value;
using Array = J::Array;
using Object = J::Object;
constexpr double tau = 6.28318530717958647693;

std::size_t count(const J& value, std::size_t fallback, std::size_t low, std::size_t high) {
    const double n = value.number(value.isNull() ? double(fallback) : -1.0);
    if (!(n >= low && n <= high) || n != std::floor(n)) throw std::invalid_argument("Invalid Ensemble Floquet count");
    return static_cast<std::size_t>(n);
}

J number(double value) { return std::isfinite(value) ? J(value) : J{}; }
J complexValue(std::complex<double> value) { return Array{number(value.real()), number(value.imag())}; }

J fitJson(const core::EnsembleFloquetResult& result, double sampleInterval, std::size_t periods) {
    Array modes;
    const auto rank = result.fit.rank;
    for (std::size_t mode = 0; mode < rank; ++mode) {
        const auto eigenvalue = result.fit.spectrum.eigenvalue(mode);
        Array aligned;
        for (std::size_t phase = 0; phase < result.phases; ++phase) {
            Array channels;
            for (std::size_t channel = 0; channel < result.channels; ++channel)
                channels.push_back(complexValue(result.phaseModes[(phase * result.channels + channel) * rank + mode]));
            aligned.push_back(std::move(channels));
        }
        modes.emplace_back(Object{{"multiplier", complexValue(eigenvalue.discrete)},
            {"principal_exponent", complexValue(eigenvalue.continuous)},
            {"carrier_angular_frequency", number(result.carrierAngularFrequencies[mode])},
            {"phase_aligned_mode", std::move(aligned)}});
    }
    return Object{{"schema", "dynsyslab.ensemble-floquet/v1"}, {"sample_interval", sampleInterval},
        {"period", result.fit.deltaTime}, {"phases", double(result.phases)}, {"channels", double(result.channels)},
        {"periods", double(periods)}, {"rank", double(rank)}, {"modes", std::move(modes)}};
}

std::vector<double> values(const J& array) {
    std::vector<double> out;
    for (const auto& entry : array.array()) out.push_back(entry.number(std::numeric_limits<double>::quiet_NaN()));
    return out;
}

double validationError(const core::EnsembleFloquetResult& result, const std::vector<double>& heldOut) {
    const auto features = result.fit.featureDimension, rank = result.fit.rank;
    double error = 0.0, energy = 0.0;
    for (std::size_t period = 0; (period + 2) * features <= heldOut.size(); ++period) {
        std::vector<std::complex<double>> coordinates(rank);
        for (std::size_t k = 0; k < rank; ++k) {
            for (std::size_t i = 0; i < features; ++i)
                coordinates[k] += result.fit.eigenfunctionCoefficients[k * features + i] * heldOut[period * features + i];
            coordinates[k] *= result.fit.spectrum.eigenvalue(k).discrete;
        }
        for (std::size_t i = 0; i < features; ++i) {
            std::complex<double> predicted{};
            for (std::size_t k = 0; k < rank; ++k) predicted += result.fit.projectedModes[i * rank + k] * coordinates[k];
            const double actual = heldOut[(period + 1) * features + i];
            error += std::norm(predicted - actual);
            energy += actual * actual;
        }
    }
    return energy > 0.0 ? std::sqrt(error / energy) : std::numeric_limits<double>::quiet_NaN();
}

J benchmark(const J& request) {
    const auto& spec = request.at("system");
    if (spec.at("name").string() != "nonlinear_pendulum") throw std::invalid_argument("The EFD benchmark needs a driven pendulum");
    core::SystemConfiguration config;
    config.identifier = "nonlinear_pendulum";
    for (const auto& [key, value] : spec.at("parameters").object()) config.parameters[key] = value.number();
    const auto system = core::createSystem(config);
    const auto& forcing = spec.at("driver");
    const core::SinusoidalDriver driver{forcing.at("amplitude").number(), forcing.at("frequency_hz").number(),
        forcing.at("phase_radians").number(forcing.at("phase_rad").number())};
    if (!std::isfinite(driver.amplitude) || !std::isfinite(driver.phaseRadians)
        || !(driver.frequencyHz > 0 && std::isfinite(driver.frequencyHz)))
        throw std::invalid_argument("The benchmark needs finite sinusoidal forcing with positive frequency");
    const auto phases = count(request.at("samples_per_period"), 32, 2, 256);
    core::StroboscopicSettings settings{count(request.at("steps_per_period"), 512, 8, 16384), {0}};
    const auto trainingPeriods = count(request.at("training_periods"), 10, 3, 128);
    const auto validationPeriods = count(request.at("validation_periods"), 5, 2, 128);
    if (settings.stepsPerPeriod % phases) throw std::invalid_argument("The phase count must divide the integration steps");
    auto seed = values(request.at("orbit_seed"));
    if (seed.size() != 2 || !std::isfinite(seed[0]) || !std::isfinite(seed[1]))
        throw std::invalid_argument("Supply a finite two-component seed for the period-one orbit");
    const auto orbit = core::forcedPeriodicOrbit(*system, driver, settings, std::move(seed), 1, 1e-13);
    std::vector<double> base;
    (void)core::sampleStroboscopicPeriod(*system, driver, settings, orbit.points.front(), phases, base);
    const double dt = 1.0 / (driver.frequencyHz * phases);
    auto perturbations = values(request.at("perturbations"));
    if (perturbations.empty()) perturbations = {1e-3, 1e-4, 1e-5};
    if (perturbations.size() > 16) throw std::invalid_argument("At most 16 benchmark perturbation amplitudes are supported");
    const auto measure = [&](double position, double velocity, std::size_t periods) {
        auto state = orbit.points.front();
        state[0] += position;
        state[1] += velocity;
        std::vector<double> block, measurements;
        for (std::size_t i = 0; i < periods; ++i) {
            state = core::sampleStroboscopicPeriod(*system, driver, settings, state, phases, block);
            for (std::size_t phase = 0; phase < phases; ++phase)
                measurements.push_back(std::remainder(block[phase * 2] - base[phase * 2], tau));
        }
        return measurements;
    };
    Array runs;
    for (const double epsilon : perturbations) {
        if (!(epsilon > 0.0 && std::isfinite(epsilon))) throw std::invalid_argument("Benchmark perturbations must be finite and positive");
        const auto training = measure(epsilon, 0.37 * epsilon, trainingPeriods);
        const auto fit = core::fitEnsembleFloquet(training, 1, phases, dt, core::DMDOptions{2});
        if (fit.fit.rank != 2) throw std::runtime_error("The measured perturbation does not resolve both pendulum modes");
        auto estimated = fit.fit.spectrum.values();
        const auto distance = [&](std::size_t a, std::size_t b) {
            return std::abs(estimated[a] - orbit.multipliers[0]) + std::abs(estimated[b] - orbit.multipliers[1]);
        };
        if (distance(1, 0) < distance(0, 1)) std::swap(estimated[0], estimated[1]);
        const auto heldOut = measure(-0.53 * epsilon, 0.85 * epsilon, validationPeriods);
        Array rows;
        for (std::size_t i = 0; i < 2; ++i)
            rows.emplace_back(Object{{"direct", complexValue(orbit.multipliers[i])}, {"estimated", complexValue(estimated[i])},
                {"absolute_error", std::abs(estimated[i] - orbit.multipliers[i])}});
        runs.emplace_back(Object{{"perturbation", epsilon}, {"multipliers", std::move(rows)},
            {"held_out_relative_rms", number(validationError(fit, heldOut))}});
    }
    Array monodromy;
    for (const auto entry : orbit.monodromy) monodromy.emplace_back(entry);
    return Object{{"schema", "dynsyslab.ensemble-floquet-benchmark/v1"}, {"system", spec},
        {"period", 1.0 / driver.frequencyHz}, {"phases", double(phases)}, {"sample_interval", dt},
        {"training_periods", double(trainingPeriods)}, {"validation_periods", double(validationPeriods)},
        {"orbit_residual", orbit.residual}, {"observation", "angle perturbation at each phase"},
        {"monodromy", std::move(monodromy)}, {"runs", std::move(runs)}};
}

}  // namespace

core::json::Value evaluateEnsembleFloquetQuery(const core::json::Value& request) {
    if (request.at("operation").string() == "ensemble_floquet_benchmark") return benchmark(request);
    const auto phases = count(request.at("samples_per_period"), 0, 1, 512);
    const double dt = request.at("sample_interval").number();
    std::vector<double> measurements;
    std::size_t channels{};
    if (const auto path = request.at("archive").string(); !path.empty()) {
        if (!request.at("measurements").isNull()) throw std::invalid_argument("Provide an archive or inline measurements");
        const auto key = request.at("array").string("values");
        const auto arrays = core::readNpzSelectedStored(std::filesystem::u8path(path), {key});
        const auto& array = arrays.at(key);
        if (array.shape.size() != 2 || array.shape[1] == 0)
            throw std::invalid_argument("The measurement archive array must have shape [samples, channels]");
        channels = array.shape[1];
        if (array.shape[0] > 2000000 / channels) throw std::invalid_argument("Ensemble Floquet request exceeds the measurement limit");
        measurements = array.doubles();
    } else {
        for (const auto& item : request.at("measurements").array()) {
            const auto row = values(item);
            if (!channels) channels = row.size();
            if (!channels || row.size() != channels || row.size() > 2000000 - measurements.size())
                throw std::invalid_argument("Ensemble Floquet needs bounded, rectangular measurement rows");
            measurements.insert(measurements.end(), row.begin(), row.end());
        }
    }
    if (!channels || channels > 16384 / phases) throw std::invalid_argument("Ensemble Floquet feature count is outside the allowed range");
    const auto rank = count(request.at("rank"), 0, 0, 512);
    const auto fit = core::fitEnsembleFloquet(measurements, channels, phases, dt, core::DMDOptions{rank});
    return fitJson(fit, dt, measurements.size() / (channels * phases));
}

}  // namespace dynsyslab::workflow
