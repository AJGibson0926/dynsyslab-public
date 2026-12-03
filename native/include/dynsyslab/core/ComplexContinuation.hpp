#pragma once
// A principal Koopman eigenfunction at complex states: its holomorphic extension, continued along the complexified flow.
//
// A real-analytic eigenfunction psi of an analytic vector field f extends to a holomorphic function of the complexified
// state z in C^n, and the extension still satisfies grad(psi) . f = lambda psi. Near the equilibrium it is its power series
// (EquilibriumSeries.hpp), which converges only up to the nearest complex singularity. Elsewhere it is continued by the
// flow, as on the real basin (Lan and Mezic 2013, Physica D 242:42-53): integrate dz/dt = f(z) in real time t, with the
// field's holomorphic extension (AnalyticExpression::complexified), until the series can be trusted at z(t), and take
//     psi(z0) = exp(-lambda t) psi_series(z(t)).
// Real time is one path of continuation. Where the run instead reaches a singularity of f (|z| or the step blows up) or
// does not approach the equilibrium in `maximumTime`, psi is not defined by this path: those states are left out, and
// the edges of where it is defined are where the singularities and cuts of this branch of psi lie. A field with a
// noninteger power takes its principal branch; a rational field (RPE with kappa = 4/3) has none. A repelling equilibrium
// (Re lambda > 0, Van der Pol's focus) is continued along the backward flow, psi(z) = exp(lambda t) psi(phi_{-t}(z)), over
// its backward basin. Real states are complex states with zero imaginary part: this is also psi on the real basin.
//
// Ilyashenko and Yakovenko, Lectures on Analytic Differential Equations (AMS 2008), ch. 1 (holomorphic flows and
// linearization in C^n); Mezic 2020, J. Nonlinear Sci. 30:2091-2145 (principal eigenfunctions).
#include <dynsyslab/core/AnalyticExpression.hpp>
#include <dynsyslab/core/FunctionExpansion.hpp>

#include <complex>
#include <cstdint>
#include <vector>

namespace dynsyslab::core {

struct ComplexContinuationOptions {
    double seriesTolerance{1e-10};    // the series is used where its tail (evaluateSeries) is below this
    double maximumTime{0};            // of a run; 0: 60 / |Re lambda|
    double relativeTolerance{1e-10};  // of the Dormand-Prince steps
    double absoluteTolerance{1e-12};
    double escape{1e6};               // |z_i| beyond this, or a step below 1e-13 (1 + t): a singularity of f
    std::size_t threads{0};           // 0: the hardware's
};

enum class ComplexPathEnd : std::uint8_t { series, flowed, singular, unattracted };

struct ComplexContinuation {
    std::vector<std::complex<double>> values;  // per point; NaN unless the path ends in series or flowed
    std::vector<ComplexPathEnd> ends;
    std::vector<double> times;                 // the run's length t
};

// `points`: point x state, complex. `series` is on the physical state (principalSeries), one of its outputs `output`
// with eigenvalue `rate`. `field` is the vector field as expressions of the state.
[[nodiscard]] ComplexContinuation continueComplexified(const std::vector<AnalyticExpression>& field,
                                                       const FunctionExpansion& series, std::size_t output,
                                                       std::complex<double> rate,
                                                       const std::vector<std::complex<double>>& points,
                                                       const ComplexContinuationOptions& options = {});

// A power series of monomials at a complex state, with how far it can be trusted there: the size of its last eight degree
// parts relative to its value (seriesTail uses two; at RPE's r = 0.6 those two are small where the series has not converged).
[[nodiscard]] std::complex<double> evaluateSeries(const FunctionExpansion& series, std::size_t output,
                                                  const std::complex<double>* z, double* tail = nullptr);

}  // namespace dynsyslab::core
