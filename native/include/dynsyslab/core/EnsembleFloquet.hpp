#pragma once

#include <dynsyslab/core/Spectral.hpp>

namespace dynsyslab::core {

struct EnsembleFloquetResult {
    DMDResult fit;
    std::size_t phases{}, channels{};
    // Phase-major rows, then channel, with the mode index varying fastest.
    std::vector<std::complex<double>> phaseModes;
    std::vector<double> carrierAngularFrequencies;
};

// Each row contains the measured channels at one uniformly spaced time. The
// record starts at a fixed phase and contains complete forcing periods. Stack
// the phase rows and fit the map between consecutive periods as in Quinlan (2026).
[[nodiscard]] EnsembleFloquetResult fitEnsembleFloquet(const std::vector<double>& measurements,
    std::size_t channels, std::size_t phases, double sampleInterval, DMDOptions options = {});

}  // namespace dynsyslab::core
