#pragma once
// First-order analysis of causal-history Koopman control (a law of xi = U^T [y_{k-L+1} ... y_k] / sigma, the frozen
// projection of the measured window) along a state target. research/rpe-klqr-fair-gain-2026-12-03/REPORT.md.
//
//   equivalent law  u(t, x) = law(xi_ref(t) + xi(x) - xi(x_d(t))), where xi(x) is the window the unforced plant would have
//                   left behind x (integrated backward over the window). On the target it is the deployed law's input; its
//                   state derivative is the law's first-order feedback when the error is slow next to the window. It is
//                   memoryless, so tracking_prediction's first order, damping D and slow rate apply to it
//                   (TRACKING_PREDICTION.md, statements 1-5).
//   frozen loop     the window's delay, which the equivalent law leaves out: at each sampled target time the plant is
//                   linearised at x_d, held over the clock T, and closed with the law's weights on each sample of the window;
//                   the state is [x_k, y_{k-1} ... y_{k-L+1}]. Spectral radius > 1: the frozen sampled loop is unstable
//                   there (exact for frozen coefficients; Jury 1964; Floquet when the target is periodic).
//   input map       beta = (grad psi . g) / b of a one-pair constant map: 1 when b is this psi's true input effect; its
//                   angle is the input memory's rotation (statement 2 with a fitted map: D = Re[(p - im) beta]).
#include <dynsyslab/core/HistoryObservation.hpp>
#include <dynsyslab/core/Integrator.hpp>
#include <dynsyslab/core/KoopmanModel.hpp>
#include <dynsyslab/core/LQR.hpp>
#include <dynsyslab/core/Observable.hpp>
#include <dynsyslab/core/System.hpp>

#include <memory>
#include <string>
#include <vector>

namespace dynsyslab::workflow::detail {

struct HistoryLawPieces {
    core::ScalarControlLaw coordinateLaw;          // (stream, time, xi)
    core::StateTargetFunction stateTarget, coordinateTarget;
    std::shared_ptr<const core::FrozenHistoryTransform> transform;
    std::shared_ptr<const core::Observable> measurement;
    std::shared_ptr<const core::KoopmanModel> model;
    std::string representation;
    // history_exact: the law and its map read the state too; when set they replace coordinateLaw and the stored map.
    std::function<double(double, const double*, const double*)> stateLaw;
    std::function<std::complex<double>(const double*, const double*)> inputMapAt;
    double lawAt(double time, const double* xi, const double* x) const { return stateLaw ? stateLaw(time, xi, x) : coordinateLaw(0, time, xi); }
};

struct HistoryLoop {
    std::vector<double> time, radius, poleReal, poleImag;   // per sampled target time: spectral radius, dominant pole log(mu)/T
    std::vector<double> betaMagnitude, betaAngle;           // empty unless one pair with a constant map
    double unstableFraction{};                               // of the sampled times with radius > 1
};

// One sampled step of the frozen loop at a target time: state [x_k, y_{k-1} ... y_{k-L+1}], F the one-sample matrix with the
// law's weights on the window, g the plant's input direction, target the state the plant is linearised at.
// exp([A B; 0 0] interval) ((n+1)^2, row-major) of the plant linearised at (x, u) at `time`; `input` receives B = df/du.
[[nodiscard]] std::vector<double> zeroOrderHoldStep(const core::ODESystem& plant, double time, const std::vector<double>& x, double u, double interval, std::vector<double>& input);

struct HistoryStep { std::vector<double> F, g; std::size_t size{}; std::vector<double> target; };
[[nodiscard]] HistoryStep historyStepMatrix(const core::ODESystem& plant, const HistoryLawPieces& law, const core::ControlPolicy& equivalent, double time);

// The window xi(x) the unforced plant leaves behind the state x.
[[nodiscard]] std::vector<double> unforcedHistoryCoordinates(const core::ODESystem& plant, const HistoryLawPieces& law,
                                                             double time, const double* state);

// d(output)/d(state) of the measured observable, and the law's weight du/dy_j on each sample of the window (oldest first).
[[nodiscard]] std::vector<double> measurementGradient(const HistoryLawPieces& law, const std::vector<double>& state);
[[nodiscard]] std::vector<double> historyWindowWeights(const HistoryLawPieces& law, double time, const std::vector<double>& state);

[[nodiscard]] core::ControlPolicy historyEquivalentPolicy(std::shared_ptr<const core::ODESystem> plant, HistoryLawPieces law,
                                                          core::ControlEvaluationMode evaluation, double sampleTime);

[[nodiscard]] HistoryLoop frozenHistoryLoop(const core::ODESystem& plant, const HistoryLawPieces& law,
                                            const core::ControlPolicy& equivalent, double start, double stop, double stride);

}  // namespace dynsyslab::workflow::detail
