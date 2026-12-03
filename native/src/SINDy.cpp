#include <dynsyslab/core/SINDy.hpp>
#include "PolynomialEvaluation.hpp"
#include "SindyLibrary.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
using namespace sindy_detail;


namespace {

// Trajectory lengths covering the rows (one trajectory when none are given).
std::vector<std::size_t> segmentLengths(const KoopmanSINDyOptions& options, std::size_t samples) {
    if (options.segments.empty()) return {samples};
    std::size_t total = 0;
    for (const auto length : options.segments) {
        if (!length) throw std::invalid_argument("SINDy trajectory segments must not be empty");
        total += length;
    }
    if (total != samples) throw std::invalid_argument("SINDy trajectory segments do not cover the samples");
    return options.segments;
}

}  // namespace

EigenfunctionFitResult fitKoopmanEigenfunctions(
    const std::vector<double>& stateValues, std::size_t samples, std::size_t stateDimension,
    const std::vector<double>& time, const std::vector<std::complex<double>>& eigenvalues,
    const std::vector<double>& velocityValues, const KoopmanSINDyOptions& options) {
    if (samples < 3 || !stateDimension || stateValues.size() != samples * stateDimension
        || time.size() != samples || eigenvalues.empty() || (!options.polynomialDegree && !options.dictionary)
        || !options.maximumIterations || options.threshold < 0.0)
        throw std::invalid_argument("invalid Koopman-with-SINDy inputs");
    if (options.sparsification != "iterative-relative" && options.sparsification != "single-absolute")
        throw std::invalid_argument("SINDy sparsification must be iterative-relative or single-absolute");
    const auto segments = segmentLengths(options, samples);
    // Time increases within each trajectory; the sampling step is the common one when every step agrees.
    double dt = 0.0;
    bool uniform = true;
    for (std::size_t start = 0, s = 0; s < segments.size(); start += segments[s++])
        for (std::size_t k = start + 1; k < start + segments[s]; ++k) {
            const double step = time[k] - time[k-1];
            if (!(step > 0)) throw std::invalid_argument("SINDy time must increase");
            if (dt == 0.0) dt = step;
            else if (std::abs(step - dt) > 1e-7 * dt) uniform = false;
        }
    const Library library(stateValues, samples, stateDimension, options);
    const auto theta = library.theta(stateValues, samples);
    std::vector<double> velocities;
    if (velocityValues.empty()) {
        velocities.resize(stateValues.size());
        for (std::size_t start = 0, s = 0; s < segments.size(); start += segments[s++]) {
            if (segments[s] < 3) throw std::invalid_argument("SINDy finite differences need three samples per trajectory");
            const auto first = stateValues.begin() + std::ptrdiff_t(start * stateDimension);
            const std::vector<double> part(first, first + std::ptrdiff_t(segments[s] * stateDimension));
            const std::vector<double> clock(time.begin() + std::ptrdiff_t(start), time.begin() + std::ptrdiff_t(start + segments[s]));
            const auto rates = finiteDifference(part, segments[s], stateDimension, clock);
            std::copy(rates.begin(), rates.end(), velocities.begin() + std::ptrdiff_t(start * stateDimension));
        }
    } else {
        if (velocityValues.size() != stateValues.size()) throw std::invalid_argument("SINDy velocity shape mismatch");
        velocities = velocityValues;
    }
    const auto gamma = library.gamma(stateValues, velocities, samples, options);
    const auto& exponents = library.exponents;
    const auto& center = library.center;
    const auto& scale = library.scale;
    struct {
        std::size_t featureCount{}, directFits{};
        std::vector<std::complex<double>> coefficients;  // eigenvalue x feature
        std::vector<double> residualRms, residualMaximum;
    } result;
    result.featureCount = library.features;
    result.coefficients.resize(eigenvalues.size() * result.featureCount);
    result.residualRms.resize(eigenvalues.size()); result.residualMaximum.resize(eigenvalues.size());
    std::vector<bool> assigned(eigenvalues.size(), false);
    const bool anchored = options.anchorStates && options.anchorValues;
    if (options.sparsification == "single-absolute" && anchored)
        throw std::invalid_argument("single-absolute sparsification has no anchored form");
    const auto reduced = reducePair(theta, gamma, samples, result.featureCount);
    // Anchored fit: Theta at the anchor states, its Gram matrix, and the reference values (see SINDy.hpp).
    const std::size_t F = result.featureCount;
    std::vector<double> anchorTheta, anchorGram;
    std::size_t anchors = 0;
    if (anchored) {
        anchors = options.anchorStates->size() / stateDimension;
        if (!anchors || options.anchorStates->size() != anchors * stateDimension
            || options.anchorValues->size() != anchors * eigenvalues.size())
            throw std::invalid_argument("anchored SINDy: anchor states and values do not match the eigenvalues");
        anchorTheta = library.theta(*options.anchorStates, anchors);
        anchorGram.assign(F * F, 0.0);
        for (std::size_t k = 0; k < anchors; ++k)
            for (std::size_t i = 0; i < F; ++i)
                for (std::size_t j = 0; j < F; ++j) anchorGram[i*F+j] += anchorTheta[k*F+i] * anchorTheta[k*F+j];
    }
    for (std::size_t mode = 0; mode < eigenvalues.size(); ++mode) {
        if (assigned[mode]) continue;
        std::vector<std::complex<double>> coefficient;
        if (anchored) {  // each mode against its own reference values; no conjugate reuse
            std::vector<std::complex<double>> rhs(F);
            for (std::size_t k = 0; k < anchors; ++k)
                for (std::size_t i = 0; i < F; ++i)
                    rhs[i] += anchorTheta[k*F+i] * (*options.anchorValues)[k * eigenvalues.size() + mode];
            coefficient = anchoredVector(anchorGram, gramBlocks(reduced.theta, reduced.gamma, reduced.rows, F),
                                         eigenvalues[mode], rhs, options.anchorWeight, options.threshold,
                                         options.maximumIterations);
        } else {
            coefficient = nullVector(reduced, eigenvalues[mode], options);
        }
        std::copy(coefficient.begin(), coefficient.end(),
                  result.coefficients.begin() + static_cast<std::ptrdiff_t>(mode * result.featureCount));
        assigned[mode] = true; ++result.directFits;
        if (!anchored && options.reuseConjugateFits && std::abs(eigenvalues[mode].imag()) > 1e-12)
            for (std::size_t partner = mode + 1; partner < eigenvalues.size(); ++partner)
                if (!assigned[partner] && conjugatePartner(eigenvalues[mode], eigenvalues[partner])) {
                    for (std::size_t feature = 0; feature < result.featureCount; ++feature)
                        result.coefficients[partner * result.featureCount + feature]
                            = std::conj(coefficient[feature]);
                    assigned[partner] = true; break;
                }
    }
    for (std::size_t mode = 0; mode < eigenvalues.size(); ++mode) {
        double residualSquared = 0.0, functionSquared = 0.0;
        for (std::size_t sample = 0; sample < samples; ++sample) {
            std::complex<double> value{}, rate{};
            for (std::size_t f = 0; f < F; ++f) {
                value += theta[sample*F+f] * result.coefficients[mode*F+f];
                rate += gamma[sample*F+f] * result.coefficients[mode*F+f];
            }
            const double magnitude = std::abs(rate - eigenvalues[mode] * value);
            residualSquared += magnitude * magnitude;
            functionSquared += std::norm(value);
            result.residualMaximum[mode] = std::max(result.residualMaximum[mode], magnitude);
        }
        if (!(functionSquared > 0.0)) throw std::runtime_error("a SINDy eigenfunction vanishes on its training rows");
        result.residualRms[mode] = std::sqrt(residualSquared / functionSquared);
        result.residualMaximum[mode] /= std::sqrt(functionSquared / double(samples));
    }
    // Each pair's generator residual ||Dpsi qdot - lambda psi|| / ||psi|| over the rows (Kaiser, Kutz & Brunton
    // 2021), relative so that it does not depend on the function's free scale; the largest pointwise
    // |Dpsi qdot - lambda psi| over the RMS of psi stays with the fit.
    EigenfunctionFitDiagnostics diagnostics{"sindy-generator", samples, result.directFits, std::move(result.residualMaximum)};
    auto functions = library.dictionary
        ? FunctionExpansion(library.dictionary, std::move(result.coefficients), FunctionDomain::physicalState(stateDimension))
        : FunctionExpansion({stateDimension, exponents, center, scale}, std::move(result.coefficients),
                            FunctionDomain::physicalState(stateDimension));
    auto spectrum = Spectrum::fromContinuousRates(eigenvalues, uniform ? dt : 0.0);
    spectrum.setResiduals(result.residualRms, residual_definition::generatorRelative, residual_scope::empiricalTraining);
    return {std::move(functions), std::move(spectrum), std::move(diagnostics)};
}

EigenfunctionFitResult fitKoopmanEigenfunctionsInCoordinates(
    const std::vector<double>& dynamicalStates, std::size_t samples,
    std::size_t dynamicalStateDimension, const std::vector<double>& time,
    const std::vector<std::complex<double>>& eigenvalues,
    const Observable& coordinates, const std::vector<double>& dynamicalVelocities,
    const KoopmanSINDyOptions& options) {
    if (coordinates.stateDimension()!=dynamicalStateDimension)
        throw std::invalid_argument("SINDy coordinate observable is not state aligned");
    auto values=coordinates.evaluateRealBatch(dynamicalStates,samples);
    const auto velocities=dynamicalVelocities.empty()?std::vector<double>{}
        :coordinates.pushForwardRealBatch(dynamicalStates,dynamicalVelocities,samples);
    auto mapped=options;  // anchor states are dynamical states: map them into the fit's coordinates
    std::vector<double> anchorCoordinates;
    if (options.anchorStates) {
        anchorCoordinates=coordinates.evaluateRealBatch(*options.anchorStates,
            options.anchorStates->size()/dynamicalStateDimension);
        mapped.anchorStates=&anchorCoordinates;
    }
    auto result=fitKoopmanEigenfunctions(values,samples,coordinates.outputDimension(),time,
                                         eigenvalues,velocities,mapped);
    // The domain is y = h(x): the observable itself when it has closed forms, else its catalog names.
    result.functions=result.functions.withCoordinates(FunctionDomain::ofObservable(coordinates));
    return result;
}


}  // namespace dynsyslab::core
