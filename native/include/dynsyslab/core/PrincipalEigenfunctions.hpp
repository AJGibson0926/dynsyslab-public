#pragma once
// Principal Koopman eigenfunctions on the basin of an attracting equilibrium, approximated by one
// expansion per mode.
//
// Values. Near the equilibrium psi is its power series (EquilibriumSeries.hpp). At any other sample of a
// free trajectory psi(x_k) = exp(lambda (t_k - t)) psi(x(t)), t the first time at which the series can be
// trusted there (extension of the linearization along the flow: Lan and Mezic 2013, Physica D 242:42-53).
// A trajectory that ends before that is continued by the integrator.
//
// Expansion. psi(x) is fitted by exp(h(E)) sum c_ij... T_i(q_1/s_1) T_j(q_2/s_2) ..., total degree <= degree,
// in coordinates q(x) with q(x*) = 0, with psi and its gradient exact at x*. The factor exp(h) is the
// "twist", for a planar oscillation (one complex pair, two coordinates): E = q_1^2 + q_2^2, and h(E), h(0) = 0,
// is the even part of ln(psi / linear part) along the q_1 axis. It carries how the phase and
// the size of psi wind with amplitude when the frequency and the damping depend on it (the averaged
// equations: Sanders, Verhulst and Murdock, Averaging Methods in Nonlinear Dynamical Systems, Springer
// 2007), which a polynomial represents badly. It works best when E is (near) the energy above the equilibrium.
#include <dynsyslab/core/EquilibriumSeries.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/System.hpp>

namespace dynsyslab::core {

struct FreeRecord {
    std::vector<double> time;    // increasing
    std::vector<double> states;  // sample x state
};

struct PrincipalFitOptions {
    std::size_t seriesOrder{16};
    double seriesTolerance{1e-11};  // the series is used where its tail (seriesTail) is below this
    double maximumTime{0};          // of a continuation; 0: 400 / |slowest decay rate|, at least 10
    std::size_t degree{12};
    bool twist{true};               // only used where it applies (see above)
    std::size_t twistDegree{6};     // of h in E
    std::size_t sampleStride{1};    // every how many samples enter the fit
    std::size_t maximumSamples{20000};
};

struct PrincipalFit {
    std::vector<double> equilibrium;
    LinearModes modes;                          // all of them, the expansion's outputs
    FunctionExpansion series;                   // the power series (local)
    FunctionExpansion functions;                // the fit
    bool twist{};
    std::size_t recordCount{}, continued{};     // records used, records the integrator continued
    std::vector<std::size_t> samplesOf;         // samples of each record (rows of `values`)
    std::vector<std::complex<double>> values;   // sample x mode, every sample of every record in order
    std::size_t fitSamples{}, heldOutSamples{};
    std::vector<double> heldOutError;           // per mode: rms |fit - psi| / rms |psi| on samples not fitted
    std::vector<double> heldOutWorst;           // per mode: largest |fit - psi| / |psi| there
    std::vector<double> scale;                  // of the coordinates
};

// `coordinates`: q(x) as expressions of the state (shifted to vanish at the equilibrium); absent: the real and
// imaginary parts of w . (x - x*) for a planar complex pair, else x - x*. Every record must be a free
// trajectory that approaches the equilibrium. Throws when the equilibrium does not attract, a mode is
// resonant, or a record does not reach it.
[[nodiscard]] PrincipalFit fitPrincipalEigenfunctions(ODESystem& system, const std::vector<double>& equilibrium,
                                                      const std::vector<FreeRecord>& records,
                                                      const std::vector<AnalyticExpression>& coordinates = {},
                                                      const PrincipalFitOptions& options = {});

}  // namespace dynsyslab::core
