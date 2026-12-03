#pragma once
// The limit cycle of the Van der Pol oscillator x'' - mu (1 - x^2) x' + x = 0 (mu > 0): its period, frequency, amplitude and
// Floquet exponent, which have no closed form (VanDerPolCycle.cpp). They set the cycle's Koopman spectrum: on its basin the
// smooth eigenvalues are the lattice i n omega + m kappa (n integer, m >= 0), the isochron e^{i theta} (i omega) and the
// isostable (kappa) and their products (Mauroy, Mezic and Moehlis 2013, Physica D 261:19-30; Mezic 2020, J. Nonlinear Sci.
// 30:2091-2145). The catalogue names them as the special functions vdp_cycle_period(mu), vdp_cycle_frequency(mu) and
// vdp_cycle_floquet(mu).
//
// Checks: mu -> 0, omega = 1 - mu^2/16 + 17 mu^4/3072 + O(mu^6), amplitude 2 + O(mu^2) and kappa = -mu + O(mu^3) (averaging and
// Poincare-Lindstedt; Strogatz, Nonlinear Dynamics and Chaos, 2015, sec. 7.6); mu = 1, T = 6.6632868593...; mu -> infinity,
// T = (3 - 2 ln 2) mu + 3 alpha mu^(-1/3) + O(ln mu / mu), alpha = 2.338107 (Dorodnitsyn 1947, Prikl. Mat. Mekh. 11:313-328).
namespace dynsyslab::core {

struct VanDerPolCycle {
    double period{}, frequency{};  // T and omega = 2 pi / T
    double amplitude{};            // the largest x on the cycle
    double floquetExponent{};      // kappa = (1/T) integral over one period of mu (1 - x^2), the trace of the Jacobian
};

// Solved to about 1e-12 relative; cached per mu. Throws for mu <= 0 or mu > 1000.
[[nodiscard]] VanDerPolCycle vanDerPolCycle(double mu);

}  // namespace dynsyslab::core
