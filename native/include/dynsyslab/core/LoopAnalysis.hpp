#pragma once
// Classical analysis of one SISO-input feedback loop with a given controller (nothing is designed here):
//
//   y = P(s) u,   u = -e^{-s T} ( C(s) + sum_k K_k e^{-s tau_k} ) y,
//
// P has one input and p outputs, C(s) is rational (it may have no states: a static gain), the taps K_k are a
// delay-line (history) controller and T is a pure input delay. The loop is broken at the plant input:
// L(s) = (controller)(s) P(s), negative feedback.
//
// Open and closed loop, Nyquist criterion: Nyquist, Bell Syst. Tech. J. 11, 1932. Root locus: Evans, Trans.
// AIEE 67, 1948 and 69, 1950. Margins, the four sensitivity functions ("gang of four") and the delay margin:
// Astrom & Murray, Feedback Systems, 2008, ch. 10-12; Skogestad & Postlethwaite, Multivariable Feedback
// Control, 2nd ed., 2005, ch. 2.
#include <dynsyslab/core/LoopMargins.hpp>

#include <complex>
#include <cstddef>
#include <string>
#include <vector>

namespace dynsyslab::core {

struct DelayTap {
    double delay{};            // >= 0, model time units
    std::vector<double> gain;  // one entry per plant output
};

struct FeedbackController {
    StateSpaceModel rational;    // p inputs, 1 output; states == 0 and D = K for a static gain; empty D = zero
    std::vector<DelayTap> taps;  // added to the rational part
    double inputDelay{};         // delay on the whole controller output
};

struct FeedbackAnalysis {
    LoopRobustness loop;  // margins, delay margin, frequencies and L(jw)
    std::size_t outputs{};
    std::vector<std::complex<double>> sensitivity, complementarySensitivity;  // 1/(1+L), L/(1+L)
    std::vector<std::complex<double>> plant;       // frequency x outputs: P(jw)
    std::vector<std::complex<double>> controller;  // frequency x outputs: C(jw), delays included
    std::vector<std::complex<double>> loadSensitivity;     // frequency x outputs: P/(1+L), input disturbance to y
    std::vector<std::complex<double>> controlSensitivity;  // frequency x outputs: C/(1+L), output noise to -u
    std::size_t openLoopUnstablePoles{};    // P
    std::size_t closedLoopUnstablePoles{};  // Z; Z - P clockwise encirclements of -1
    bool rational{};  // no delays: the pole lists below are filled
    // An input delay alone fills them too: closedLoopPoles are then the roots of det(sI - A + B C e^{-sT}) reached from the
    // delay-free poles as the delay grows to T (the further roots, which come from -infinity, are not listed).
    std::vector<std::complex<double>> openLoopPoles, openLoopZeros, closedLoopPoles, controllerPoles;
    StateSpaceModel loopModel;  // rational loops only
};

[[nodiscard]] FeedbackController staticController(const std::vector<double>& gain);

// Controllable canonical realization of numerator(s) / denominator(s), descending powers, proper.
[[nodiscard]] StateSpaceModel transferFunctionModel(const std::vector<double>& numerator,
                                                    const std::vector<double>& denominator);

// Parallel-form PID, kp + ki / s + kd s / (tf s + 1) (Astrom & Hagglund, Advanced PID Control, 2006); a
// derivative term needs tf > 0.
[[nodiscard]] StateSpaceModel pidModel(double kp, double ki, double kd, double filterTime);

// gain * prod(s - z) / prod(s - p), proper; complex roots in conjugate pairs. Lead, lag, lead-lag, notch.
[[nodiscard]] StateSpaceModel zeroPoleGainModel(const std::vector<std::complex<double>>& zeros,
                                                const std::vector<std::complex<double>>& poles, double gain);

// Classical ultimate-cycle tuning (Ziegler & Nichols, Trans. ASME 64, 1942) from the ultimate gain and period:
// type "p", "pi" or "pid"; returns {kp, ki, kd}.
[[nodiscard]] std::vector<double> zieglerNichols(const std::string& type, double ultimateGain, double ultimatePeriod);

// The closed loop u = C(s)(w r - y) + d for a delay-free rational controller and D = 0 plant: inputs (r, d),
// outputs (y_0 .. y_{p-1}, u). `reference` holds w, one entry per plant output.
[[nodiscard]] StateSpaceModel referenceLoop(const StateSpaceModel& plant, const FeedbackController& controller,
                                            const std::vector<double>& reference);

// Continuous time. The plant has one input. Delayed loops need a strictly proper loop and no open-loop pole on
// the imaginary axis other than at zero (indented); their closed-loop stability comes from the argument principle on 1 + L(jw).
[[nodiscard]] FeedbackAnalysis analyzeFeedback(const StateSpaceModel& plant, const FeedbackController& controller,
                                               std::size_t gridPoints = 2000);

struct RootLocus {
    std::vector<double> gains;  // ascending multipliers k of the loop
    std::size_t order{};
    std::vector<std::complex<double>> poles;  // gains x order, each column one continuously matched branch
    std::vector<std::pair<double, double>> stableGains;  // intervals of k (within the swept range) that are stable
};

// Closed-loop poles of 1 + k L(s) = 0 over the gains (empty: 0 and 400 logarithmic points on 1e-3 .. 1e3).
[[nodiscard]] RootLocus rootLocus(const StateSpaceModel& loop, std::vector<double> gains = {});

}  // namespace dynsyslab::core
