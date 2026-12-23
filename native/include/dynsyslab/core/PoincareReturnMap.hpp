#pragma once
// The Poincare return map of an autonomous flow x' = f(x) on a hyperplane section S = {x : n.x = c}, with its Jacobian,
// its determinant and the return time (library dynsyslab_poincare; docs/architecture/POINCARE_CASCADES.md).
//
// Integration. The state, its variational equation Phi' = Df Phi, the divergence integral l' = tr Df (so det Phi = e^l by
// Liouville's formula) and the time are integrated by fixed-step DOP853 (Hairer, Norsett & Wanner 1993, sec. II.10). When
// the section function s = n.x - c changes sign in the chosen direction during a step, the last step is redone with s as
// the independent variable, dz/ds = (dz/dt)/(n.f), from the value of s before the crossing to s = 0 (Henon 1982, Physica D
// 5:412). The return lands on the section to the integrator's order with no root finding, and the time and the
// variational matrices are carried along to the same accuracy.
//
// Section coordinates. y = E^T (x - x_c), with E an orthonormal basis of the plane n.x = 0 (the other unit axes when n is
// a coordinate axis) and x_c = c n / |n|^2. The return map's Jacobian in y is
//     DP = E^T (I - f(x_1) n^T / (n.f(x_1))) Phi E,
// and the return time's gradient is dT/dy = -n^T Phi E / (n.f(x_1)). Its determinant obeys
//     ln |det DP| = l + ln |n.f(x_0)| - ln |n.f(x_1)|,
// so along a periodic orbit the sum of ln |det DP| is the divergence integral over the orbit's period: the area shrink of
// the return map is a flow invariant, as for a stroboscopic map.
//
// Rossler (1976), Phys. Lett. A 57:397; Lorenz (1963), J. Atmos. Sci. 20:130; Matsumoto (1984), IEEE Trans. Circuits Syst.
// 31:1055, are the flows the cascade search is tested on. Numerical, not a certificate.
#include <dynsyslab/core/System.hpp>

#include <complex>
#include <cstddef>
#include <memory>
#include <vector>

namespace dynsyslab::core {

struct PoincareSection {
    std::vector<double> normal;  // n (any length; the section is n.x = offset)
    double offset{};
    int direction{-1};           // +1: n.f > 0 at the crossing; -1: n.f < 0; 0: either
};

struct PoincareSettings {
    double step{0.01};           // fixed DOP853 time step
    double maxReturnTime{1000};  // a return later than this throws
    std::size_t henonSubsteps{1};
    // Planes where the field is continuous but not smooth (the kinks of a piecewise-linear field such as Chua's). A step
    // that crosses one is redone by Henon's step onto it, so no step straddles the kink: a fixed-step method integrates
    // a jump in Df only to first order in the step. The field must be continuous across them (no saltation is applied).
    std::vector<PoincareSection> switchingPlanes;
};

struct PoincareReturn {
    std::vector<double> state;         // x_1 on the section
    std::vector<double> point;         // y_1, section coordinates (dimension n - 1)
    std::vector<double> jacobian;      // DP, row-major (n-1)^2; empty without variational
    std::vector<double> timeGradient;  // dT/dy (n - 1); empty without variational
    double time{};                     // return time T
    double divergence{};               // l = integral of div f over the return (variational only)
    double logDet{};                   // ln |det DP| (variational only)
};

class PoincareReturnMap {
public:
    PoincareReturnMap(std::shared_ptr<const ODESystem> system, PoincareSection section, PoincareSettings settings);
    [[nodiscard]] std::size_t stateDimension() const { return n_; }
    [[nodiscard]] std::size_t dimension() const { return n_ - 1; }
    [[nodiscard]] const PoincareSection& section() const { return section_; }
    [[nodiscard]] const ODESystem& system() const { return *system_; }
    [[nodiscard]] std::vector<double> lift(const std::vector<double>& point) const;      // y -> x on the section
    [[nodiscard]] std::vector<double> project(const std::vector<double>& state) const;   // x -> y
    // The first return of the point y of the section.
    [[nodiscard]] PoincareReturn operator()(const std::vector<double>& point, bool variational) const;
    // The first crossing of the section by the orbit of an arbitrary state (no variational data).
    [[nodiscard]] PoincareReturn firstCrossing(const std::vector<double>& state) const;

private:
    [[nodiscard]] PoincareReturn integrate(const std::vector<double>& x0, bool variational, bool fromSection) const;
    std::shared_ptr<const ODESystem> system_;
    PoincareSection section_;
    PoincareSettings settings_;
    std::size_t n_{};
    std::vector<double> basis_;   // E, row-major n x (n - 1)
    std::vector<double> origin_;  // x_c
};

// A periodic orbit of the return map: P^p(y_0) = y_0.
struct PoincareOrbit {
    std::size_t period{};
    std::vector<std::vector<double>> points;          // y_0 .. y_{p-1}
    std::vector<double> image;                        // P^p(y_0)
    std::vector<double> monodromy;                    // DP^p at y_0, row-major
    std::vector<std::complex<double>> multipliers;
    std::vector<double> returnTimes;                  // T(y_i)
    double flowPeriod{};                              // sum of the return times: the flow period
    double logDet{};                                  // sum of ln |det DP(y_i)|
    double divergence{};                              // integral of div f over the flow period
    double residual{};
    std::size_t iterations{};
};

// Newton's method on P^p(y) = y, every step shortened to at most `cap` in norm (0: plain) and halved while the residual
// grows. Throws std::runtime_error when the residual does not reach `tolerance`.
[[nodiscard]] PoincareOrbit poincarePeriodicOrbit(const PoincareReturnMap& map, std::vector<double> guess, std::size_t period,
                                                  double tolerance = 1e-11, std::size_t maxIterations = 40, double cap = 0.1);

// The orbit's data at a given point list without Newton (one variational return per point).
[[nodiscard]] PoincareOrbit poincareOrbitAt(const PoincareReturnMap& map, const std::vector<double>& start, std::size_t period);

}  // namespace dynsyslab::core
