#pragma once
// Koopman modes: the coefficients of an observable on the eigenfunctions (Mezic, Nonlinear Dynamics 41, 2005; Rowley
// et al., J. Fluid Mech. 641, 2009), fitted by least squares.

#include <complex>
#include <cstddef>
#include <vector>
#include <string>

namespace dynsyslab::core {

class KoopmanModel;
class Observable;

// An observable's Koopman modes: g ~ offset + C psi, the coefficients c_j of each output on every
// eigenfunction (outputs x pairs), with the residual of that expansion on the data it was fitted to.
// Stored in an archive as reconstruction__<observable> (the key predates the name).
struct KoopmanModes {
    std::vector<std::complex<double>> matrix; // output x mode (C)
    std::size_t outputs{};
    std::size_t modes{};
    double residualRms{};
    double residualMaximum{};
    double relativeResidual{};
    // Optional real intercept (one per output): h = offset + C Psi. Empty means zero.
    // An intercept lets a KROM drop a nearly-constant mode (e.g. the equilibrium
    // offset) that a measurement such as the echo cannot observe.
    std::vector<double> offset;
};

// Solve G ~= Psi C^T over samples, or G ~= offset + Psi C^T with `intercept` (a real offset per output, fitted on
// the centred samples; relativeResidual is then relative to the centred values). Both matrices are row major.
[[nodiscard]] KoopmanModes fitObservableReconstruction(
    const std::vector<std::complex<double>>& eigenfunctionValues,
    std::size_t samples, std::size_t modes,
    const std::vector<std::complex<double>>& observableValues,
    std::size_t outputs, double ridge = 0.0, bool intercept = false, const std::vector<std::size_t>& unpaired = {});

// `unpaired` above: the nonreal eigenfunctions whose conjugate is not among the columns. A real observable needs both,
// h = a psi + b conj(psi); for a real h the column's coefficient becomes c = a + conj(b), so that h = Re(c psi), which
// is how every readout is used. Without this such a mode carries half of the observable. Ignored for complex data.
[[nodiscard]] std::vector<std::size_t> modesWithoutConjugate(const KoopmanModel& model);

[[nodiscard]] KoopmanModes fitObservableReconstruction(
    const KoopmanModel& model, const std::vector<double>& dynamicalStates,
    std::size_t samples, const Observable& observable, double ridge = 0.0, bool intercept = false);

// The same fit through a point: h(x) ~= h(x0) + C psi(x), for eigenfunctions that vanish at x0 (such as exact ones
// centred at the rest state). A free intercept would decode psi = 0 as the mean of h over the states, which for an
// asymmetric oscillation (a bubble's radius) is not h(x0); this keeps the readout exact where the estimate settles.
// relativeResidual is relative to h - h(x0).
[[nodiscard]] KoopmanModes fitObservableReconstructionThrough(
    const KoopmanModel& model, const std::vector<double>& dynamicalStates, std::size_t samples,
    const Observable& observable, const std::vector<double>& anchor, double ridge = 0.0);

// Fit aligned measured outputs against supplied Koopman coordinates and attach
// the named map to this KROM. No equations of motion or state evaluator needed.
[[nodiscard]] KoopmanModes fitAndSetObservableReconstruction(
    KoopmanModel& model, const std::string& name,
    const std::vector<std::complex<double>>& eigenfunctionValues,
    std::size_t samples, const std::vector<std::complex<double>>& observableValues,
    std::size_t outputs, double ridge = 0.0, bool intercept = false);

[[nodiscard]] KoopmanModes fitAndSetObservableReconstruction(
    KoopmanModel& model, const std::string& name,
    const std::vector<double>& dynamicalStates, std::size_t samples,
    const Observable& observable, double ridge = 0.0, bool intercept = false);

[[nodiscard]] std::vector<std::complex<double>> reconstructObservable(
    const KoopmanModes& reconstruction,
    const std::vector<std::complex<double>>& eigenfunctionValues,
    std::size_t samples);

}  // namespace dynsyslab::core
