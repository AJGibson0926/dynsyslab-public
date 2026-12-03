#pragma once
// Laplace averages: an eigenfunction at any point from a trajectory through it, without a fit or an expansion.
//     psi(x) = lim 1/T integral_0^T (g(phi_t(x)) - c) e^{-lambda t} dt
// is the eigenfunction at lambda inside the measurement g when lambda is the slowest rate g contains (Mauroy, Mezic and
// Moehlis 2013, Physica D 261:19-30, eq. 12; Mohr and Mezic 2014, arXiv:1409.6559). c is g at the attracting equilibrium (the
// rate 0 part, removed first). On a limit cycle lambda = i omega and the average is the Fourier average, whose phase is the
// asymptotic phase (Mauroy and Mezic 2012, Chaos 22:033112). Level sets of arg psi are isochrons, of |psi| isostables.
// The equilibrium may be one where the field is not smooth, so that no power series exists.
//
// The average is weighted by a smooth bump, which converges faster than any power of 1/T on quasiperiodic remainders
// (Das, Saiki, Sander and Yorke 2017, Nonlinearity 30:4111-4140).
#include <dynsyslab/core/DomainGrid.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/System.hpp>

#include <complex>

namespace dynsyslab::core {

struct LaplaceAverageOptions {
    std::complex<double> rate;
    double offset{};            // c, the constant part of g
    double start{};             // the average runs over [start, start + duration]: skip faster decaying parts
    double duration{20};
    double step{0.01};
    double relativeTolerance{1e-10}, absoluteTolerance{1e-13};
};

// psi at one state; NaN when the trajectory leaves the system's valid region. `g` is a scalar observable.
[[nodiscard]] std::complex<double> laplaceAverage(ODESystem& system, const Observable& g, const LaplaceAverageOptions& options,
                                                  const double* state);

// psi on a grid of states, the points shared between the machine's threads.
[[nodiscard]] GridField laplaceAverageField(const SystemConfiguration& system, const std::string& observable,
                                            const LaplaceAverageOptions& options, DomainGrid grid);

}  // namespace dynsyslab::core
