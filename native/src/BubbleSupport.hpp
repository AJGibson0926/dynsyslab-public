#pragma once

#include "SystemSupport.hpp"

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core::detail {

struct BubbleMedium {
    double density{};
    double viscosity{};
    double surfaceTension{};
    double vaporPressure{};
    double kappa{};
};

// The gas and liquid: a preset that names a medium of resources/settings/bubble-media.json takes its values.
inline BubbleMedium bubbleMedium(SystemConfiguration& configuration) {
    BubbleMedium medium;
    medium.density = resolvedParameter(configuration, "rho_kg_m3");
    medium.viscosity = resolvedParameter(configuration, "mu_pa_s");
    medium.surfaceTension = resolvedParameter(configuration, "sigma_n_m");
    medium.vaporPressure = resolvedParameter(configuration, "vapor_pressure_pa");
    medium.kappa = resolvedParameter(configuration, "kappa");
    return medium;
}

struct BubbleScaling {
    double radius{};
    double ambientPressure{};
    double gasPressure{};
    double naturalFrequency{};
    double timeScale{};
    double pressureScale{};
};

inline BubbleScaling bubbleScaling(const BubbleMedium& medium, double radius,
                                   double ambientPressure, double frequencyFactor = 1.0) {
    const double gasPressure = ambientPressure - medium.vaporPressure
        + 2.0 * medium.surfaceTension / radius;
    const double stiffness = 3.0 * medium.kappa * gasPressure
        - 2.0 * medium.surfaceTension / radius;
    if (!(radius > 0.0) || !(ambientPressure > 0.0) || !(stiffness > 0.0))
        throw std::invalid_argument("bubble scaling requires positive radius, pressure, and stiffness");
    constexpr double twoPi = 6.283185307179586476925286766559;
    const double frequency = frequencyFactor * std::sqrt(stiffness)
        / (twoPi * radius * std::sqrt(medium.density));
    const double timeScale = 1.0 / frequency;
    return {radius, ambientPressure, gasPressure, frequency, timeScale,
            medium.density * std::pow(radius / timeScale, 2.0)};
}

std::unique_ptr<ODESystem> makeRPE(SystemConfiguration configuration);
std::unique_ptr<ODESystem> makeRPEDimensionalBaseline(const SystemConfiguration& configuration);
std::unique_ptr<ODESystem> makeMarmottant(const SystemConfiguration& configuration);
std::unique_ptr<ODESystem> makeReddySzeri(const SystemConfiguration& configuration);
std::unique_ptr<ODESystem> makeLiu(const SystemConfiguration& configuration);

}  // namespace dynsyslab::core::detail
