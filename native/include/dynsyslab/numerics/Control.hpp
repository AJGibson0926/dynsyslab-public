#pragma once
// Continuous LQR from the stable invariant subspace of the Hamiltonian matrix (A. J. Laub, IEEE Trans.
// Autom. Control 24, 1979, 913-921), refined by Newton's method (D. L. Kleinman, ibid. 13, 1968,
// 114-115); finite-horizon LQR by the Riccati differential equation (Anderson & Moore, Optimal Control:
// Linear Quadratic Methods, 1990).

#include <complex>
#include <cstddef>
#include <vector>

namespace dynsyslab::numerics {

struct ContinuousLqrResult {
    std::vector<double> riccati; // state x state, row major
    std::vector<double> gain;    // input x state, row major
    std::vector<std::complex<double>> closedLoopPoles;
    double relativeResidual{};
};

struct FiniteHorizonLqrResult {
    std::vector<double> gain; // input x state, row major
    std::vector<double> cost; // state x state, row major
};

// Runtime-sized, row-major matrix values cross this boundary. The compiled
// backend owns the template-heavy factorization and eigensolver details.
// `nearby`: the Riccati matrix of a problem close to this one (the last state of a gain scheduled along a trajectory).
// Newton's method from there reaches the same stabilizing solution, to rounding, without an eigensolve; anything that does
// not is solved from the Hamiltonian as usual.
[[nodiscard]] ContinuousLqrResult solveContinuousLqr(
    const std::vector<double>& generator, const std::vector<double>& input,
    const std::vector<double>& statePenalty,
    const std::vector<double>& inputPenalty,
    std::size_t states, std::size_t inputs, const std::vector<double>* nearby = nullptr);

[[nodiscard]] FiniteHorizonLqrResult solveFiniteHorizonLqr(
    const std::vector<double>& generator, const std::vector<double>& input,
    const std::vector<double>& statePenalty,
    const std::vector<double>& inputPenalty,
    std::size_t states, std::size_t inputs, std::size_t horizon,
    double sampleTime);

}  // namespace dynsyslab::numerics
