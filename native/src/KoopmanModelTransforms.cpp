// Changes of a K-ROM's eigenfunctions that its other parts must follow. An eigenfunction is defined up to a
// factor: with psi' = c psi the same plant has Koopman modes C / c and input maps c B (Mauroy, Mezic &
// Moehlis, Physica D 261:19, 2013, for the modes; the maps by the chain rule).
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/ScientificCompatibility.hpp>

#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {

void KoopmanModel::scaleModes(const std::vector<std::complex<double>>& factors) {
    const std::size_t m = liftedDimension();
    if (factors.size() != m) throw std::invalid_argument("scaling a K-ROM needs one factor per mode");
    for (const auto factor : factors)
        if (!(std::abs(factor) > 0) || !std::isfinite(std::abs(factor)))
            throw std::invalid_argument("K-ROM mode factors must be finite and nonzero");
    auto samples = spectrum_->samples();
    for (std::size_t k = 0; k < samples.values.size(); ++k) samples.values[k] *= factors[k % m];
    for (const auto& name : representationNames()) {
        const auto& function = *representation(name).function;
        if (const auto* fx = dynamic_cast<const FunctionExpansion*>(&function)) {
            auto coefficients = fx->coefficients();  // modes x terms
            const std::size_t terms = coefficients.size() / m;
            for (std::size_t k = 0; k < coefficients.size(); ++k) coefficients[k] *= factors[k / terms];
            replaceRepresentation(std::make_shared<const FunctionExpansion>(fx->dictionaryHandle(), std::move(coefficients),
                                                                            fx->coordinates(), fx->outputNames()));
        } else if (const auto* fi = dynamic_cast<const FunctionInterpolation*>(&function)) {
            auto data = fi->data();  // samples x modes
            for (std::size_t k = 0; k < data.trainingValues.size(); ++k) data.trainingValues[k] *= factors[k % m];
            auto domain = fi->coordinates();
            replaceRepresentation(std::make_shared<const FunctionInterpolation>(std::move(data), std::move(domain)));
        } else {
            throw std::invalid_argument("the " + name + " representation cannot be scaled");
        }
    }
    if (samples.samples()) spectrum_->setSamples(std::move(samples));
    const auto readouts = reconstructions();
    for (const auto& [name, readout] : readouts) {
        auto scaled = readout;
        for (std::size_t k = 0; k < scaled.matrix.size(); ++k) scaled.matrix[k] /= factors[k % m];  // output x mode
        setReconstruction(name, std::move(scaled));
    }
    const auto rows = [&](std::vector<std::complex<double>>& matrix, std::size_t inputs) {
        for (std::size_t k = 0; k < matrix.size(); ++k) matrix[k] *= factors[k / inputs];  // mode x input
    };
    const auto identity = koopmanModelIdentity(*this);
    for (auto& entry : controlMaps_) {
        if (auto* constant = std::get_if<ConstantControlMap>(&entry.second)) {
            rows(constant->matrix, constant->inputs);
            rows(constant->discreteMatrix, constant->inputs);
        } else {
            auto& map = std::get<BilinearControlMap>(entry.second);
            rows(map.offsets, map.inputs);
            for (std::size_t input = 0; input < map.inputs; ++input)
                for (std::size_t row = 0; row < m; ++row)
                    for (std::size_t column = 0; column < m; ++column) {
                        const std::size_t k = (input * m + row) * m + column;
                        map.operators[k] *= factors[row] / factors[column];
                        if (!map.conjugateOperators.empty()) map.conjugateOperators[k] *= factors[row] / std::conj(factors[column]);
                    }
        }
        std::visit([&](auto& map) { map.modelIdentity = identity; }, entry.second);
        inherited_.controlMaps.erase(entry.first);
    }
    for (auto& entry : discreteInputMaps_) {
        rows(entry.second.matrix, entry.second.inputDimension);
        entry.second.modelIdentity = identity;
        inherited_.discreteMaps.erase(entry.first);
    }
    // Relative residuals do not change; the absolute generator residual of older archives scales with psi.
    for (std::size_t j = 0; j < m; ++j)
        if (auto residual = spectrum_->residual(j); residual && residual->definition == residual_definition::generator) {
            residual->value *= std::abs(factors[j]);
            setResidual(j, std::move(residual));
        }
}

std::vector<std::string> KoopmanModel::dropInputMaps() {
    std::vector<std::string> dropped;
    for (const auto& entry : controlMaps_) dropped.push_back(entry.first);
    for (const auto& entry : discreteInputMaps_) dropped.push_back(entry.first);
    const bool inherited = !inherited_.controlMaps.empty() || !inherited_.discreteMaps.empty();
    controlMaps_.clear();
    discreteInputMaps_.clear();
    if (inherited) clearParent();  // a child cannot remove what its parent holds
    return dropped;
}

}  // namespace dynsyslab::core
