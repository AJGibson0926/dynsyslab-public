#include <dynsyslab/core/EnsembleFloquet.hpp>
#include <dynsyslab/core/DiscreteFourier.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace dynsyslab::core {

EnsembleFloquetResult fitEnsembleFloquet(const std::vector<double>& measurements, std::size_t channels,
    std::size_t phases, double sampleInterval, DMDOptions options) {
    if (!channels || !phases || channels > std::numeric_limits<std::size_t>::max() / phases
        || !(sampleInterval > 0.0) || !std::isfinite(sampleInterval * phases))
        throw std::invalid_argument("Ensemble Floquet decomposition needs a finite sample clock and nonzero shape");
    const auto features = channels * phases;
    const double period = sampleInterval * phases;
    if (measurements.size() % features || measurements.size() / features < 2
        || !std::all_of(measurements.begin(), measurements.end(), [](double x) { return std::isfinite(x); }))
        throw std::invalid_argument("Ensemble Floquet measurements must contain at least two complete finite periods");
    options.exactModes = false;  // the phase blocks are those of the projected modes U W
    EnsembleFloquetResult result;
    result.phases = phases;
    result.channels = channels;
    result.fit = dynamicModeDecomposition(measurements, measurements.size() / features, features, period, options);
    const auto rank = result.fit.rank;
    const auto unavailable = std::numeric_limits<double>::quiet_NaN();
    result.phaseModes.assign(features * rank, {unavailable, unavailable});
    result.carrierAngularFrequencies.assign(rank, unavailable);
    constexpr double tau = 6.28318530717958647693;
    for (std::size_t mode = 0; mode < rank; ++mode) {
        const auto rate = result.fit.spectrum.eigenvalue(mode).continuous;
        if (!std::isfinite(rate.real()) || !std::isfinite(rate.imag())) continue;
        std::vector<double> harmonicPower(phases);
        for (std::size_t channel = 0; channel < channels; ++channel) {
            std::vector<std::complex<double>> aligned(phases);
            for (std::size_t phase = 0; phase < phases; ++phase) {
                const auto cell = (phase * channels + channel) * rank + mode;
                aligned[phase] = result.fit.projectedModes[cell] * std::exp(-rate * (phase * sampleInterval));
                result.phaseModes[cell] = aligned[phase];
            }
            if (phases > 1) {
                const auto harmonics = discreteFourierTransform(aligned);
                for (std::size_t j = 0; j < phases; ++j) harmonicPower[j] += std::norm(harmonics[j]);
            }
        }
        const auto strongest = std::distance(harmonicPower.begin(), std::max_element(harmonicPower.begin(), harmonicPower.end()));
        result.carrierAngularFrequencies[mode] = std::remainder(rate.imag() + tau * strongest / period, tau / sampleInterval);
    }
    return result;
}

}  // namespace dynsyslab::core
