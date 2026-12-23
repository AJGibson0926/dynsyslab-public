#pragma once
// Double-precision Taylor-series period map of a sinusoidally driven, input-affine catalogue system
//     x' = f(x) + u(t) b(x),   u(t) = A cos(2 pi f t + phi),
// whose drift f and input field b are elementary expressions (ODESystem::driftExpressions / inputExpressions: constants, the
// state, + - * /, powers, exp, log, sin, cos, tanh). The expressions are compiled once into a tape (value numbering, as in
// AnalyticExpression::compiled) and evaluated in Taylor arithmetic: the time-Taylor coefficients of every tape node follow from
// the recurrences of automatic differentiation (Moore, Interval Analysis, 1966, ch. 11; Jorba & Zou 2005, Exp. Math. 14:99,
// "A software package for the numerical integration of ODEs by means of high-order Taylor methods"), the sin/cos pair by
// s' = c a', c' = -s a'. The forcing's coefficients are the derivatives of the cosine. Each of `stepsPerPeriod` equal steps sums
// the series of order `order` by Horner's rule, so one period starts and ends at exact multiples of the step.
//
// The variational equation Phi' = (Df + u Db) Phi is carried in the same series (the tape also holds the expressions' exact
// derivatives, AnalyticExpression::derivative), and so is Liouville's formula (ln det Phi)' = tr(Df + u Db): the log-determinant
// of the period map is integrated directly, with no cancellation in a product of multipliers.
//
// For the forced pendulum this is the research driver pend.c (numerics-2026-12-19) and for the Duffing family duff.c
// (crossover-2026-12-19), with the system taken from the catalogue instead of hand-coded recurrences. Numerical, not validated:
// the rigorous counterpart is ValidatedOscillator.hpp / OscillatorJets.hpp.
#include <dynsyslab/core/System.hpp>

#include <cstddef>
#include <memory>
#include <vector>

namespace dynsyslab::core {

struct TaylorSettings {
    std::size_t order{16};             // degree of the time-Taylor polynomial per step (2..60)
    std::size_t stepsPerPeriod{40};    // equal steps per forcing period
    std::vector<std::size_t> angles;   // components wrapped into [-pi, pi] after every period (advance only)
};

class TaylorPeriodMap {
public:
    // Throws std::invalid_argument when the system has no expressions, uses an operation outside the list above, or its
    // expressions disagree with its right-hand side. The driver's amplitude is only a default (each call may override it).
    TaylorPeriodMap(const ODESystem& system, const SinusoidalDriver& driver, TaylorSettings settings);
    ~TaylorPeriodMap();
    TaylorPeriodMap(TaylorPeriodMap&&) noexcept;
    TaylorPeriodMap& operator=(TaylorPeriodMap&&) noexcept;

    [[nodiscard]] std::size_t dimension() const noexcept;
    [[nodiscard]] const TaylorSettings& settings() const noexcept;
    [[nodiscard]] double period() const noexcept;   // T = 1 / frequency
    [[nodiscard]] double amplitude() const noexcept;
    void setAmplitude(double amplitude) noexcept;

    // `periods` periods in place, angles wrapped after each. `tangents` (row-major n x m, may be null when m = 0) are carried by
    // the variational equation; `logDet` (may be null) receives ln |det DP^periods| added to its value. Thread-safe (each call
    // uses its thread's workspace). Throws std::runtime_error when the state stops being finite.
    void advance(double* state, std::size_t periods, double* tangents = nullptr, std::size_t tangentCount = 0,
                 double* logDet = nullptr) const;
    // One integration from t = 0 over `periods` periods with no wrapping (the raw flow), optionally with the row-major monodromy.
    [[nodiscard]] std::vector<double> flow(const std::vector<double>& state, std::size_t periods,
                                           std::vector<double>* monodromy = nullptr, double* logDet = nullptr) const;
    // flow with the monodromy and the derivative of the final state in the drive's amplitude, all from one integration (the
    // variational equation with the source b(x) cos(omega t + phi)); zero when the system has no input.
    [[nodiscard]] std::vector<double> flowInAmplitude(const std::vector<double>& state, std::size_t periods,
                                                      std::vector<double>& monodromy, std::vector<double>& derivative) const;
    // The same map with another degree and number of steps: a coarse one screens trial states at a fraction of the cost.
    [[nodiscard]] TaylorPeriodMap resampled(std::size_t order, std::size_t stepsPerPeriod) const;
    // The raw flow from t = 0 over `steps` Taylor steps (steps / stepsPerPeriod periods): with an even stepsPerPeriod and
    // steps = k stepsPerPeriod / 2, the flow over k half periods, from which the half-period map S phi_{0 -> T/2} and its
    // powers G^k = S^k phi_{0 -> kT/2} follow (HalfPeriodMap.hpp).
    [[nodiscard]] std::vector<double> flowSteps(const std::vector<double>& state, std::size_t steps,
                                                std::vector<double>* monodromy = nullptr, double* logDet = nullptr) const;

    struct Impl;
private:
    explicit TaylorPeriodMap(std::unique_ptr<Impl> impl) noexcept;
    std::unique_ptr<Impl> impl_;
};

// True when TaylorPeriodMap accepts the system (expressions present and elementary).
[[nodiscard]] bool supportsTaylorPeriodMap(const ODESystem& system);

// The map for this system and driver frequency/phase, built once per thread and reused while the system's configuration and the
// settings stay the same (stroboscopicMap's "taylor" integrator calls it per period). The amplitude is set from `driver`.
[[nodiscard]] const TaylorPeriodMap& cachedTaylorPeriodMap(const ODESystem& system, const SinusoidalDriver& driver,
                                                           const TaylorSettings& settings);

}  // namespace dynsyslab::core
