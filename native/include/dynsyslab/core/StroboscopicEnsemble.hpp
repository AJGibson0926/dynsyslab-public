#pragma once
// Transport of an ensemble of states by the stroboscopic (period) map P of a periodically driven system
// x' = f(t, x) + B(x) u(t), u(t) = A cos(2 pi f t + phi), optionally with additive white noise:
//     dx_j = [f_j(t, x) + B_j(x) u(t)] dt + sigma_j dW_j.
// The weighted ensemble is a quadrature of an initial density rho_0, so the recorded means
//     m_g(t) = sum_i w_i g(x_i(t T)) / sum_i w_i
// are the correlations <g, L^t rho_0> of the transfer (Perron-Frobenius) operator L of P, or of its noisy (Markov)
// counterpart (Lasota & Mackey, Chaos, Fractals, and Noise, 2nd ed., Springer 1994, ch. 3 and 10). Their decay rates are
// the Ruelle-Pollicott resonances of P (Ruelle 1986, Phys. Rev. Lett. 56:405; Gaspard, Chaos, Scattering and Statistical
// Mechanics, Cambridge 1998, ch. 5), which a sum-of-exponentials fit of m_g(t) recovers.
//
// Integration: the deterministic flow by fixed-step DOP853 (Hairer, Norsett & Wanner, Solving ODEs I, 2nd ed., 1993,
// sec. II.10), the same discretisation as stroboscopicMap (ForcedPeriodicOrbits.hpp). With noise, each step is the
// Lie-Trotter splitting x <- Phi_h(x) + sigma sqrt(h) xi, xi ~ N(0, I): for additive noise its weak error is O(h) with a
// constant proportional to sigma^2, so it reduces to the deterministic DOP853 map as sigma -> 0 (Milstein & Tretyakov,
// Stochastic Numerics for Mathematical Physics, Springer 2004, ch. 2-3). Each trajectory draws from its own
// seeded generator, so results do not depend on the number of threads.
#include <dynsyslab/core/System.hpp>

#include <cstddef>
#include <cstdint>
#include <vector>

namespace dynsyslab::core {

// One recorded observable, evaluated on the deviation d = x - centre (angle components wrapped to (-pi, pi]):
//   g(d) = prod_j d_j^{powers_j}            (an empty powers list is the constant 1)
// times sign(signVector . d) when signVector is not empty. The sign factor gives, for example, the side of a stable
// manifold whose tangent has normal signVector.
struct EnsembleObservable {
    std::vector<std::size_t> powers;
    std::vector<double> signVector;
};

struct EnsembleSettings {
    std::size_t stepsPerPeriod{128};   // fixed steps per forcing period
    std::vector<std::size_t> angles;   // components compared modulo 2 pi when forming d = x - centre
    std::vector<double> noise;         // sigma_j per component (empty: deterministic)
    std::uint64_t seed{1};
};

struct EnsembleRelaxation {
    std::vector<std::vector<double>> means;   // [t = 0..periods][observable]
    double totalWeight{};
};

// Pushes the weighted starts through `periods` forcing periods. `workers` holds one system instance per thread (all built
// from the same configuration; one entry runs serially), so systems with runtime state are never shared between threads.
// Throws when a trajectory stops being finite.
[[nodiscard]] EnsembleRelaxation stroboscopicEnsemble(const std::vector<const ODESystem*>& workers,
                                                      const SinusoidalDriver& driver, const EnsembleSettings& settings,
                                                      const std::vector<std::vector<double>>& starts,
                                                      const std::vector<double>& weights, const std::vector<double>& centre,
                                                      const std::vector<EnsembleObservable>& observables,
                                                      std::size_t periods);

}  // namespace dynsyslab::core
