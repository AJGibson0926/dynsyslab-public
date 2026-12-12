#pragma once
// The half-period map of a periodically driven system with a spatio-temporal symmetry.
//
// Let x' = f(x) + B(x) u(t) with u(t) = A cos(2 pi t / T + phi), so u(t + T/2) = -u(t), and let S be a linear involution
// (here diagonal signs, by default S = -I) with S f(x) = f(S x) and S B(x) = -B(S x). Then x(t) -> S x(t + T/2) maps
// solutions to solutions (Swift & Wiesenfeld 1984, Phys. Rev. Lett. 52:705, for the driven pendulum and Duffing oscillator,
// S (theta, theta') = (-theta, -theta')). The half-period map
//     Q(x) = S phi_{0 -> T/2}(x)
// satisfies Q o Q = P, the stroboscopic map (ForcedPeriodicOrbits.hpp), and Q commutes with P. So Q permutes the
// attractors of P: an attractor A is symmetric when Q(A) = A, and otherwise has a mirror twin Q(A) with the same dynamics.
// On a twin pair Q swaps the two sets, and by the tower lemma (period 2) the Koopman eigenvalues of Q there are the square
// roots of those of P on one twin; the twin index is the Q-eigenfunction of eigenvalue -1. A symmetry-increasing crisis
// (Chossat & Golubitsky 1988, Physica D 32:423) fuses the twins, and this eigenvalue moves inside the unit circle.
//
// The flow is integrated by the same fixed-step DOP853 scheme as stroboscopicMap (Hairer, Norsett & Wanner 1993, sec. II.5),
// over half a period, with the variational equation when the Jacobian DQ is asked for. The symmetry is not checked
// symbolically; halfPeriodDefect measures |Q(Q(x)) - P(x)|, which vanishes (to integration error) exactly when it holds.
#include <dynsyslab/core/ForcedPeriodicOrbits.hpp>
#include <dynsyslab/core/System.hpp>

#include <cstddef>
#include <vector>

namespace dynsyslab::core {

struct HalfPeriodSettings {
    std::size_t stepsPerPeriod{256};      // fixed DOP853 steps per full forcing period (half of them per half period)
    std::vector<std::size_t> angles;      // components compared and reported modulo 2 pi
    std::vector<double> reflection;       // the diagonal of S (entries +1 or -1); empty means S = -I
};

// Q(x) = S phi_{0 -> T/2}(x); fills the row-major Jacobian DQ = S D phi when asked.
[[nodiscard]] std::vector<double> halfPeriodMap(const ODESystem& system, const SinusoidalDriver& driver,
                                                const HalfPeriodSettings& settings, const std::vector<double>& state,
                                                std::vector<double>* jacobian = nullptr);

// max |Q(Q(x)) - P(x)| over components (angles wrapped), with P from stroboscopicMap at the same step.
[[nodiscard]] double halfPeriodDefect(const ODESystem& system, const SinusoidalDriver& driver,
                                      const HalfPeriodSettings& settings, const std::vector<double>& state);

// Newton's method on Q^p(x) = x (p in half periods); the result's points are x, Q(x), ..., Q^{p-1}(x) and its monodromy
// and multipliers are those of D Q^p. An odd p is a symmetric orbit of P (Q maps it to itself); throws on failure.
[[nodiscard]] ForcedOrbit halfPeriodOrbit(const ODESystem& system, const SinusoidalDriver& driver,
                                          const HalfPeriodSettings& settings, std::vector<double> guess, std::size_t halfPeriods,
                                          double tolerance = 1e-11, std::size_t maxIterations = 40);

// The orbit x_{n+1} = Q(x_n) after `settle` steps: `count` states (angles wrapped into (-pi, pi]).
[[nodiscard]] std::vector<std::vector<double>> halfPeriodIterates(const ODESystem& system, const SinusoidalDriver& driver,
                                                                  const HalfPeriodSettings& settings, std::vector<double> start,
                                                                  std::size_t settle, std::size_t count);

}  // namespace dynsyslab::core
