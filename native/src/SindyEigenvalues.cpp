// Koopman eigenvalues from data in the SINDy polynomial library: Kaiser, Kutz & Brunton,
// "Data-driven discovery of Koopman eigenfunctions for control", Mach. Learn.: Sci. Technol. 2:035023
// (2021), Sec. 5.1, Algorithm 1. Initial guesses are the eigenvalues of the library generator
// K = Theta^+ Gamma (generator EDMD: Klus, Nüske, Peitz, Niemann, Clementi & Schütte, Physica D
// 406:132416, 2020). See SINDy.hpp for the steps and the adaptations.
#include <dynsyslab/core/SINDy.hpp>
#include "SindyLibrary.hpp"
#include <dynsyslab/numerics/Eigensystem.hpp>
#include <dynsyslab/numerics/LeastSquares.hpp>

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace dynsyslab::core {
using namespace sindy_detail;
namespace {

using Complex = std::complex<double>;

// K = Theta^+ Gamma: Theta K ~ Gamma, with collinear directions of the library dropped.
std::vector<double> libraryGenerator(const ReducedPair& pair) {
    numerics::LeastSquaresOptions options;
    options.method = numerics::LeastSquaresMethod::divideAndConquerSvd;
    options.singularValueTolerance = 1e-10;
    return numerics::solveLeastSquares(pair.theta, pair.rows, pair.n, pair.gamma, pair.n, options);
}

// <Theta xi, Gamma xi> / <Theta xi, Theta xi>: the eigenvalue with the smallest residual for this function.
Complex rayleigh(const ReducedPair& pair, const std::vector<Complex>& xi) {
    Complex numerator{}; double denominator = 0.0;
    for (std::size_t row = 0; row < pair.rows; ++row) {
        Complex value{}, rate{};
        for (std::size_t j = 0; j < pair.n; ++j) {
            value += pair.theta[row * pair.n + j] * xi[j];
            rate += pair.gamma[row * pair.n + j] * xi[j];
        }
        numerator += std::conj(value) * rate;
        denominator += std::norm(value);
    }
    return numerator / denominator;
}

// ||phi(t_k) - c e^{lambda (t_k - t_0)}|| / ||phi||, c by least squares.
double validationError(const std::vector<double>& theta, std::size_t samples, std::size_t features,
                       const std::vector<Complex>& xi, Complex lambda, const std::vector<double>& time) {
    std::vector<Complex> phi(samples), model(samples);
    Complex cross{}; double modelNorm = 0.0, phiNorm = 0.0;
    for (std::size_t k = 0; k < samples; ++k) {
        for (std::size_t f = 0; f < features; ++f) phi[k] += theta[k * features + f] * xi[f];
        model[k] = std::exp(lambda * (time[k] - time.front()));
        cross += std::conj(model[k]) * phi[k];
        modelNorm += std::norm(model[k]);
        phiNorm += std::norm(phi[k]);
    }
    if (!(phiNorm > 0) || !(modelNorm > 0) || !std::isfinite(modelNorm)) return INFINITY;
    const Complex c = cross / modelNorm;
    double error = 0.0;
    for (std::size_t k = 0; k < samples; ++k) error += std::norm(phi[k] - c * model[k]);
    return std::sqrt(error / phiNorm);
}

}  // namespace

KoopmanSINDyEigenvalueEstimate estimateKoopmanEigenvaluesInCoordinates(
    const std::vector<double>& dynamicalStates, std::size_t samples, std::size_t dynamicalStateDimension,
    const std::vector<double>& time, const Observable& coordinates, const std::vector<double>& dynamicalVelocities,
    const KoopmanSINDyOptions& options, const KoopmanSINDyEigenvalueOptions& estimate) {
    if (coordinates.stateDimension() != dynamicalStateDimension || samples < 3 || time.size() != samples)
        throw std::invalid_argument("SINDy eigenvalue estimate: inputs do not match");
    const auto values = coordinates.evaluateRealBatch(dynamicalStates, samples);
    const std::size_t dimension = coordinates.outputDimension();
    const auto velocities = dynamicalVelocities.empty() ? finiteDifference(values, samples, dimension, time)
        : coordinates.pushForwardRealBatch(dynamicalStates, dynamicalVelocities, samples);
    const Library library(values, samples, dimension, options);
    const std::size_t features = library.features;
    const auto theta = library.theta(values, samples);
    const auto gamma = library.gamma(values, velocities, samples, options);
    const auto pair = reducePair(theta, gamma, samples, features);
    const auto K = libraryGenerator(pair);
    const auto guesses = numerics::eigensystem(K, features, false).eigenvalues;

    KoopmanSINDyEigenvalueEstimate out;
    out.candidates = guesses.size();
    double radius = 1.0;
    for (const auto value : guesses) radius = std::max(radius, std::abs(value));
    for (const auto guess : guesses) {
        Complex lambda = guess;
        std::vector<Complex> xi;
        std::size_t steps = 0;
        for (; steps < estimate.refinementIterations; ++steps) {
            xi = nullVector(pair, lambda, options);
            const Complex next = rayleigh(pair, xi);
            const bool settled = std::abs(next - lambda) <= estimate.refinementTolerance * std::max(1.0, std::abs(lambda));
            lambda = next;
            if (settled) { ++steps; break; }
        }
        const bool trivial = std::abs(lambda) <= 1e-8 * radius;
        const bool duplicate = std::any_of(out.eigenvalues.begin(), out.eigenvalues.end(), [&](Complex kept) {
            return std::abs(kept - lambda) <= 1e-6 * std::max(1.0, std::abs(lambda));
        });
        const double error = validationError(theta, samples, features, xi, lambda, time);
        if ((trivial && !estimate.keepTrivial) || duplicate || !(error <= estimate.validationTolerance)) {
            ++out.rejected;
            continue;
        }
        out.eigenvalues.push_back(lambda);
        out.initial.push_back(guess);
        out.validationError.push_back(error);
        out.iterations.push_back(steps);
    }
    return out;
}

}  // namespace dynsyslab::core
