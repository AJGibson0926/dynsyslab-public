#pragma once
// One Koopman eigenpair: an eigenvalue, its eigenfunction, and optionally the residual of the pair.
//
// The residual is a property of the pair, not of the eigenvalue or the eigenfunction alone: it measures
// how well this function and this value satisfy the eigen-equation together. A method stores it under
// its own definition and scope; definitions are never mixed or converted.
//   "one-step"   ||psi(y) - mu psi(x)|| / ||psi(x)|| over snapshot pairs (x, y = F(x)), as a weighted
//                quadrature over the data: ResDMD (Colbrook & Townsend, Comm. Pure Appl. Math. 77,
//                2024), in the EDMD dictionary of Williams, Kevrekidis & Rowley (J. Nonlinear Sci. 25,
//                2015). The fits that lift states or windows (DMD, H-DMD, EDMD and the spectral
//                family) compute it on their own training pairs (OneStepResidual.hpp).
//   "one-step-mean"  ||mean_r psi(y_r) - mu psi(x)|| / ||psi(x)||, the mean over replicated successors
//                y_r of one source: the residual of the stochastic Koopman operator, without the
//                innovation variance the pathwise residual contains (Colbrook, Li, Raut & Townsend,
//                Nonlinear Dyn. 112, 2024).
//   "one-step-with-input"  ||psi(y) - mu psi(x) - b u|| / ||psi(x)|| over pairs with inputs u: the fits
//                with inputs (DMDc, EDMDc).
//   "generator"  the same idea in continuous time, RMS_k |grad psi(x_k) . f(x_k) - lambda psi(x_k)|
//                over the training rows (absolute, in the units of psi): the generator equation SINDy
//                solves for eigenfunctions (Kaiser, Kutz & Brunton, Mach. Learn.: Sci. Technol. 2,
//                035023, 2021).
//   "generator-relative"  ||grad psi . f - lambda psi|| / ||psi|| over the training rows: the generator
//                residual without the function's free scale, what the fits store now ("generator" remains
//                in older archives).
//   "one-step-successor-mean"  the one-step residual normalized by ||psi(y)|| and averaged over
//                training runs: the pooled history EDMD's mode score (HistoryKoopman.hpp).
// Methods that compute none (hand-given expansions, ...) leave it empty.
#include <dynsyslab/core/Eigenfunction.hpp>
#include <dynsyslab/core/Eigenvalue.hpp>

#include <complex>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace dynsyslab::core {

namespace residual_definition {
inline constexpr const char* oneStep = "one-step";
inline constexpr const char* oneStepMean = "one-step-mean";
inline constexpr const char* oneStepWithInput = "one-step-with-input";
inline constexpr const char* generator = "generator";
inline constexpr const char* generatorRelative = "generator-relative";
inline constexpr const char* oneStepSuccessorMean = "one-step-successor-mean";
}  // namespace residual_definition

// Where a residual was evaluated: the training data of the fit, or data held out from it.
namespace residual_scope {
inline constexpr const char* empiricalTraining = "empirical-training";
inline constexpr const char* empiricalHeldOut = "empirical-held-out";
}  // namespace residual_scope

struct EigenpairResidual {
    double value{};
    std::string definition;  // residual_definition
    std::string scope;       // residual_scope
};

// One output of an observable projected onto this pair: its Koopman mode c, the coefficient of the
// eigenfunction in g ~ offset + sum_j c_j psi_j.
struct KoopmanMode {
    std::string observable;
    std::size_t output{};
    std::complex<double> value;
};

// An eigenvalue with its eigenfunction (when the spectrum has representations), its residual (when the
// method computed one) and the Koopman modes of the observables decomposed over the spectrum. A view:
// Spectrum::pair(j) assembles it, the eigenfunction sharing the spectrum's representations.
struct Eigenpair {
    Eigenvalue eigenvalue;
    std::optional<Eigenfunction> eigenfunction;
    std::optional<EigenpairResidual> residual;
    std::vector<KoopmanMode> modes;
};

}  // namespace dynsyslab::core
