#pragma once
// Labels of one attractor orbit of a periodically driven system, computed from its stored stroboscopic
// samples (a sweep chunk's orbit, or a solution archive sampled once per drive period). They colour
// the sweep bifurcation diagram (docs/architecture/SWEEP_COLOURING.md); nothing is re-swept.
//
//  - Cyclic structure (orbitCycles). A period-p orbit has x_{n+p} = x_n. A chaotic attractor with p
//    cyclically permuted bands X_0, ..., X_{p-1} (f(X_i) = X_{i+1}, indices mod p) has samples n = j
//    (mod p) in X_j: the residue classes are pairwise separated. The index n mod p is then the
//    Koopman eigenfunction phase: phi(x) = omega^j on X_j is an eigenfunction for every p-th root of
//    unity omega (research THEORY.md, Theorem A and Corollary A3; for periodic orbits the classical
//    cyclic decomposition, e.g. Collet & Eckmann, Iterated Maps on the Interval, 1980, sec. II.5).
//  - Slowest resonance (orbitDynamics). A periodic orbit's leading Floquet multiplier z of D P^p,
//    from one variational integration over p drive periods (Guckenheimer & Holmes, 1983, sec. 1.5):
//    the slowest decay z^n of correlations near it (Gaspard, Chaos, Scattering and Statistical
//    Mechanics, 1998, ch. 5). A chaotic orbit has no isolated leading multiplier; its largest Lyapunov
//    exponent per drive period is estimated instead, by tangent-vector renormalization (Benettin,
//    Galgani, Giorgilli & Strelcyn, Meccanica 15, 1980).
//  - Mirror and rotation data for attractor identity: the time average and span of the angle and its
//    winding per drive period. Systems with the symmetry (x, t) -> (-x, t + T/2) (the driven pendulum
//    and Duffing oscillator; Swift & Wiesenfeld, PRL 52, 1984) map each attractor to a mirror twin,
//    with time-averaged angle of opposite sign; a symmetric attractor is its own twin.
//
// Integration is classical fourth-order Runge-Kutta with a fixed step (Hairer, Norsett & Wanner,
// Solving ODEs I, 2nd ed., 1993, sec. II.1): labels, not certificates.
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct OrbitCycleOptions {
    std::vector<std::size_t> angles;   // state components compared modulo 2 pi
    std::size_t maxPeriod{256};
    std::size_t maxBands{256};
    std::size_t minPerBand{3};          // samples a chaotic band needs to count
    double tolerance{1e-6};             // periodicity, relative to 1 + the orbit's diameter
};

struct OrbitCycles {
    std::size_t period{};              // smallest p with x_{n+p} = x_n; 0 when not periodic
    std::size_t bands{1};              // p for a periodic orbit, else the separated residue classes
    std::vector<double> centroids;     // bands x dimension: mean of the samples n = j (mod bands)
    double diameter{};                 // largest component range (angles wrapped)
};

// Samples are row-major (count x dimension), in time order.
[[nodiscard]] OrbitCycles orbitCycles(const double* states, std::size_t count, std::size_t dimension,
                                      const OrbitCycleOptions& options);

struct OrbitDynamicsOptions {
    std::size_t stepsPerPeriod{256};
    std::size_t lyapunovPeriods{256};
    std::size_t angle{0};              // the angle component (time average, span, winding)
};

struct OrbitDynamics {
    std::string kind;                         // "floquet" (period > 0) or "lyapunov"
    std::complex<double> multiplier{};        // floquet: leading multiplier of D P^p
    double exponent{};                        // lyapunov: largest exponent per drive period
    double meanAngle{};                       // time average of the angle, wrapped to (-pi, pi]
    double angleSpan{};                       // max - min of the unwrapped angle over the window
    double winding{};                         // net turns of the angle per drive period
    double mirrorDistance{-1};                // lyapunov: set distance to the mirror image (below)
    std::size_t periods{};
};

// From `state` at time `time` (a stroboscopic sample), over `period` drive periods (period > 0) or
// lyapunovPeriods (period == 0). The system applies its configured driver; T = 1 / driverFrequency.
// For a chaotic orbit, mirrorDistance compares the stroboscopic samples S with the half-period images
// S' = {-x(t_n + T/2)} (the twin's samples): the median nearest-neighbour distance from S' to S over
// the median nearest-neighbour distance within S. About 1 for a symmetric attractor, large for one
// with a separate twin.
[[nodiscard]] OrbitDynamics orbitDynamics(const ODESystem& system, double driverFrequency, double time,
                                          const std::vector<double>& state, std::size_t period,
                                          const OrbitDynamicsOptions& options);

}  // namespace dynsyslab::core
