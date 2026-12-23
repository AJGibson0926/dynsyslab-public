// Band counter and tower check on fitted Koopman spectra (KoopmanBandCount.hpp; Mezic 2005;
// Budisic, Mohr and Mezic 2012; Colbrook and Townsend 2024).
#include <dynsyslab/core/KoopmanBandCount.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

UnimodularCount countUnimodularEigenvalues(const std::vector<std::complex<double>>& multipliers,
                                           const std::vector<double>& residuals, double modulusTolerance,
                                           double residualTolerance, double rootTolerance) {
    UnimodularCount out;
    for (std::size_t j = 0; j < multipliers.size(); ++j) {
        const double residual = j < residuals.size() && std::isfinite(residuals[j])
            ? residuals[j] : std::numeric_limits<double>::infinity();
        if (std::abs(std::abs(multipliers[j]) - 1.0) < modulusTolerance && residual < residualTolerance)
            out.modes.push_back(j);
    }
    out.count = out.modes.size();
    if (out.count == 0) return out;
    for (const auto j : out.modes)
        out.rootDefect = std::max(out.rootDefect, std::abs(std::pow(multipliers[j], double(out.count)) - 1.0));
    out.rootsOfUnity = out.rootDefect < rootTolerance;
    return out;
}

TowerComparison compareKoopmanTower(const std::vector<std::complex<double>>& eigenvaluesOfP,
                                    const std::vector<std::complex<double>>& eigenvaluesOfPower, std::size_t power,
                                    double minimumModulus) {
    if (power < 1) throw std::invalid_argument("Koopman tower check needs a power of at least 1");
    if (eigenvaluesOfPower.empty()) throw std::invalid_argument("Koopman tower check needs eigenvalues of P^p");
    TowerComparison out;
    for (std::size_t j = 0; j < eigenvaluesOfP.size(); ++j) {
        if (std::abs(eigenvaluesOfP[j]) < minimumModulus) continue;
        const auto target = std::pow(eigenvaluesOfP[j], double(power));
        double best = std::numeric_limits<double>::infinity();
        for (const auto& nu : eigenvaluesOfPower) best = std::min(best, std::abs(nu - target));
        out.modes.push_back(j);
        out.distances.push_back(best);
        out.maximumDistance = std::max(out.maximumDistance, best);
    }
    return out;
}

}  // namespace dynsyslab::core
