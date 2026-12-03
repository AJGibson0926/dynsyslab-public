#pragma once
// Koopman eigenfunctions from values on a non-recurrent boundary set, carried by exp(lambda t) (Korda & Mezic,
// IEEE Trans. Autom. Control 65, 2020).

#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/KoopmanTraining.hpp>
#include <dynsyslab/core/Reconstruction.hpp>
#include <dynsyslab/core/FunctionInterpolation.hpp>

#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct BoundaryEigenfunctionOptions {
    std::vector<std::vector<std::size_t>> modeGroups;
    std::size_t interpolationNeighbors{8};
    double gradientRelativeStep{1.0e-6};
    double singularValueTolerance{1.0e-12};
    // The initial states must not lie on one another's orbits (non-recurrence of the boundary set). Where one
    // does, the two fits give two values of psi at one state; a difference above this share of the observable's
    // RMS is refused.
    double recurrenceTolerance{0.1};
};

struct BoundaryEigenfunctionResult {
    InterpolationData eigenfunctions;                        // the interpolation representation
    std::vector<std::complex<double>> continuousEigenvalues;  // their eigenvalues (the supplied ones)
    KoopmanModes observableReconstruction;
    std::vector<double> relativeResidualByOutput;
    std::vector<std::vector<std::size_t>> modeGroups;
    std::size_t recurrences{};        // initial states found on a sampled orbit
    double recurrenceMismatch{};      // largest difference of the two values of psi there, over the observable's RMS
};

// Regresses trajectory-specific boundary amplitudes for immutable supplied
// eigenvalues, then materializes their exact temporal powers as scattered
// state-space eigenfunctions. Eigenvalue extraction is deliberately separate.
[[nodiscard]] BoundaryEigenfunctionResult fitBoundaryEigenfunctions(
    const std::vector<std::complex<double>>& continuousEigenvalues,
    double deltaTime,
    const KoopmanTrajectoryEnsemble& ensemble,
    const Observable& observable,
    const BoundaryEigenfunctionOptions& options = {});

}  // namespace dynsyslab::core
